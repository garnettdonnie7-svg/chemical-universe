import type { AtomDef, BondDef, Keyframe, LpMode, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { tet3, vadd, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, addH, relax } from '../helpers.ts';

type Pos = Record<string, Vec3>;
type Path = 'kinetic' | 'thermo';
const D2R = Math.PI / 180;
/*
 * 2-Methylcyclohexanone, chair in the xy plane (z up), C1=O on +x, C2 (60°) carries an equatorial methyl, C6 at 300°.
 * The axial H on C2 / C6 points to −z; it is the one removed (its C–H σ lies parallel to the C=O π system).
 * Kinetic: LDA (drawn as Me2N−) removes the more accessible C6–H at −78 °C → less substituted enolate (irreversible).
 * Thermodynamic: a weak base (Et3N, drawn as Me3N) under equilibrating conditions; the more substituted C2 enolate
 * (more stable C=C) accumulates and is trapped by Me3SiCl.
 */
const rot = (v: Vec3): Vec3 => [v[0], v[2], -v[1]];
const RING = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'];
const chair: Pos = {};
RING.forEach((k, i) => {
  const a = i * 60 * D2R;
  chair[k] = [1.45 * Math.cos(a), 1.45 * Math.sin(a), i % 2 ? -0.25 : 0.25];
});
chair.O = vfrom(chair.C1, [1, 0, 0], 1.22);
const rad2 = vnorm([chair.C2[0], chair.C2[1], 0]);
chair.Cm = vfrom(chair.C2, vnorm(vadd(vmul(rad2, 0.94), [0, 0, 0.33])), 1.53);
const CC: DistC[] = [['C3', 'C4', 1.53], ['C4', 'C5', 1.53], ['C2', 'Cm', 1.53]];
const B_K: DistC[] = [...CC, ['C1', 'C2', 1.51], ['C2', 'C3', 1.53], ['C5', 'C6', 1.53], ['C6', 'C1', 1.51], ['C1', 'O', 1.22]];
const bEnol = (path: Path): DistC[] =>
  path === 'kinetic'
    ? [...CC, ['C1', 'C2', 1.51], ['C2', 'C3', 1.53], ['C5', 'C6', 1.51], ['C6', 'C1', 1.36], ['C1', 'O', 1.29]]
    : [...CC, ['C1', 'C2', 1.36], ['C2', 'C3', 1.51], ['C5', 'C6', 1.53], ['C6', 'C1', 1.51], ['C1', 'O', 1.29]];
const pairs = (b: DistC[]) => b.map(([a, c]) => [a, c] as [string, string]);

function build(path: Path) {
  const site = path === 'kinetic' ? 'C6' : 'C2';
  const memo: Record<string, Vec3> = { [site === 'C6' ? 'H6a' : 'H2']: [0, 0, -1] };
  const K = relax(chair, B_K, { iters: 800 });
  const E = relax(K, bEnol(path), { iters: 800, ang: { C1: 120, [site]: 120 } });
  const hsK: Record<string, string[]> = { C2: ['H2'], C3: ['H3a', 'H3b'], C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'], C6: ['H6a', 'H6b'], Cm: ['Hm1', 'Hm2', 'Hm3'] };
  const hsE: Record<string, string[]> = { ...hsK, ...(site === 'C6' ? { C6: ['H6b'] } : { C2: [] }) };
  if (site === 'C2') delete hsE.C2;
  const k0 = addH(K, pairs(B_K), hsK, memo);
  /* which H on the site is axial (points −z)? that one leaves */
  const leaving = site === 'C6' ? (k0.H6a[2] < k0.H6b[2] ? 'H6a' : 'H6b') : 'H2';
  const staying = site === 'C6' ? (leaving === 'H6a' ? 'H6b' : 'H6a') : '';
  const e0 = addH(E, pairs(bEnol(path)), site === 'C6' ? { ...hsE, C6: [staying] } : hsE, memo);
  const ax = vnorm(vsub(k0[leaving], k0[site]));
  /* base */
  const base = (N: Vec3, Hb: Vec3 | null, hDist: number): Pos => {
    const d = vnorm(vsub(N, k0[site]));
    const t = tet3(d, [1, 0, 0], 20);
    const o: Pos = { N };
    if (path === 'kinetic') {
      o.Cn1 = vfrom(N, t[0], 1.46);
      o.Cn2 = vfrom(N, t[1], 1.46);
    } else {
      o.Cn1 = vfrom(N, t[0], 1.48);
      o.Cn2 = vfrom(N, t[1], 1.48);
      o.Cn3 = vfrom(N, t[2], 1.48);
    }
    o.Hb = Hb ?? vfrom(N, vmul(d, -1), hDist);
    return o;
  };
  const Hpos = (p: Pos, d: number) => vfrom(p[site], ax, d);
  const F: Pos[] = [];
  const N0 = vfrom(k0[site], ax, 1.09 + 2.7);
  F[0] = { ...k0, ...base(N0, Hpos(k0, 1.09), 0) };
  F[2] = { ...e0, ...base(vfrom(e0[site], ax, 1.09 + 2.6 + 0.4), null, 1.03) };
  F[2].Hb = vfrom(F[2].N, vmul(ax, -1), 1.03);
  const mid = Object.fromEntries(Object.keys(F[0]).map((k) => [k, vlerp(F[0][k], F[2][k] ?? F[0][k], 0.5)])) as Pos;
  mid.Hb = vfrom(mid[site], ax, 1.4);
  mid.N = vfrom(mid[site], ax, 1.4 + 1.3);
  Object.assign(mid, base(mid.N, mid.Hb, 0));
  F[1] = mid;
  /* methyl hydrogens on the base */
  for (const f of F) {
    const nb: [string, string][] = path === 'kinetic' ? [['N', 'Cn1'], ['N', 'Cn2']] : [['N', 'Cn1'], ['N', 'Cn2'], ['N', 'Cn3']];
    const hs: Record<string, string[]> = path === 'kinetic' ? { Cn1: ['Hn1', 'Hn2', 'Hn3'], Cn2: ['Hn4', 'Hn5', 'Hn6'] } : { Cn1: ['Hn1', 'Hn2', 'Hn3'], Cn2: ['Hn4', 'Hn5', 'Hn6'], Cn3: ['Hn7', 'Hn8', 'Hn9'] };
    Object.assign(f, addH(f, nb, hs, memo));
  }
  /* rotate so the ring's mean plane is horizontal (y up): (x, y, z) -> (x, z, -y) */
  for (const f of F) for (const k of Object.keys(f)) f[k] = rot(f[k]);
  return { F, leaving, staying, site };
}

function body(path: Path): Partial<ReactionBody> {
  const { F, leaving, site } = build(path);
  const kin = path === 'kinetic';
  const nMe = kin ? 2 : 3;
  const atoms: AtomDef[] = [
    ...RING.map((id) => ({ id, el: 'C' })), { id: 'O', el: 'O' }, { id: 'Cm', el: 'C' },
    ...['H2', 'H3a', 'H3b', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b', 'Hm1', 'Hm2', 'Hm3'].map((id) => ({ id, el: 'H' })),
    { id: 'N', el: 'N' }, ...Array.from({ length: nMe }, (_, i) => ({ id: 'Cn' + (i + 1), el: 'C' })), ...Array.from({ length: 3 * nMe }, (_, i) => ({ id: 'Hn' + (i + 1), el: 'H' })),
  ];
  const hb = (C: string, ids: string[]): BondDef[] => ids.map((h) => ({ a: C, b: h, o: 1 }));
  const bonds: BondDef[] = [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
    { a: 'C1', b: 'O', o: 2, ref: 'C4' }, { a: 'C2', b: 'Cm', o: 1 },
    ...hb('C2', ['H2']).filter((b) => b.b !== leaving), ...hb('C3', ['H3a', 'H3b']), ...hb('C4', ['H4a', 'H4b']), ...hb('C5', ['H5a', 'H5b']), ...hb('C6', ['H6a', 'H6b']).filter((b) => b.b !== leaving), ...hb('Cm', ['Hm1', 'Hm2', 'Hm3']),
    { a: site, b: leaving, o: 1 }, { a: 'N', b: leaving, o: 0 },
    ...Array.from({ length: nMe }, (_, i) => ({ a: 'N', b: 'Cn' + (i + 1), o: 1 })),
    ...Array.from({ length: nMe }, (_, i) => hb('Cn' + (i + 1), ['Hn' + (3 * i + 1), 'Hn' + (3 * i + 2), 'Hn' + (3 * i + 3)])).flat(),
  ];
  /* the leaving H is called Hb in the frames; map it to its atom id */
  for (const f of F) {
    f[leaving] = f.Hb;
    delete f.Hb;
  }
  const dbl = kin ? 'C1-C6' : 'C1-C2';
  const lps = [
    { id: 'o1', atom: 'O', away: 'C1', ang: 60, az: 0, ref: 'C2' }, { id: 'o2', atom: 'O', away: 'C1', ang: 60, az: 180, ref: 'C2' }, { id: 'o3', atom: 'O', away: 'C1', ang: 0, on: 0 },
    ...(kin ? [{ id: 'n1', atom: 'N', toward: leaving }, { id: 'n2', atom: 'N', opp: ['Cn1', 'Cn2', leaving] as string[] }] : [{ id: 'n1', atom: 'N', toward: leaving }]),
  ];
  const LP_E: Record<string, LpMode> = { o1: { away: 'C1', ang: 70.5, az: 0, ref: site }, o2: { away: 'C1', ang: 70.5, az: 120, ref: site }, o3: { away: 'C1', ang: 70.5, az: 240, ref: site } };
  const q0: Record<string, string> = kin ? { N: '−' } : {};
  const qE: Record<string, string> = kin ? { O: '−' } : { O: '−', N: '+' };
  const keyframes: Keyframe[] = [
    {
      title: kin ? '2-甲基环己酮 + LDA（−78 °C）' : '2-甲基环己酮 + Et₃N（平衡条件）', pos: F[0], q: q0, arrows: ['d1', 'd2', 'd3'], orbs: ['ch'], ep: 0,
      text: kin
        ? '大位阻的强碱 LDA 在 −78 °C 下快速、不可逆地夺取位阻较小、数目较多的 C6–H（α′-H）。被夺取的是与羰基 π 体系平行的直立 H。'
        : '弱碱、加热（可逆）：两种烯醇负离子 / 烯醇之间达到平衡，取代较多、更稳定的 C2 烯醇式占优，再用 Me₃SiCl 把它捕获成硅基烯醇醚。',
      orb: '被夺取的 C–H σ 必须与 C=O 的 π* 平行（直立方向，定性示意）：这样生成的碳负离子轨道才能立即与羰基共轭，得到烯醇负离子。',
    },
    {
      title: `过渡态（TS‡，${kin ? 'C6' : 'C2'} 去质子）`, ts: true, pos: F[1], bonds: { [`${site}-${leaving}`]: 0.5, [`N-${leaving}`]: 0.5, [dbl]: 1.5, 'C1-O': 1.5 }, lp: { n1: 0.5, o3: 0.5 }, q: kin ? { N: 'δ−', O: 'δ−' } : { N: 'δ+', O: 'δ−' }, arrows: ['d1', 'd2', 'd3'], orbs: ['ch'], ep: 0.4,
      text: kin ? '空间可及性决定速率：C6 上有两个 H，且离甲基远。' : 'C2–H 只有一个且位阻较大，夺取较慢，但产物更稳定。',
    },
    {
      title: kin ? '动力学烯醇负离子（取代较少）' : '热力学烯醇负离子（取代较多）', pos: F[2], bonds: { [`${site}-${leaving}`]: 0, [`N-${leaving}`]: 1, [dbl]: 2, 'C1-O': 1 }, lp: { n1: 0, o3: 1 }, lpSpec: LP_E, q: qE, ep: 1,
      text: kin
        ? '在 −78 °C、碱过量、无质子源的条件下不发生质子交换，烯醇负离子的比例由去质子速率决定：主要是 Δ¹,⁶ 烯醇负离子。'
        : '四取代的 C1=C2 双键更稳定；平衡条件下它占优，与 Me₃SiCl 反应生成热力学硅基烯醇醚。',
    },
  ];
  return {
    equation: kin ? '2-甲基环己酮 + LDA（THF，−78 °C）→ 动力学（取代较少的）烯醇锂（图中 LDA 画成 Me₂N⁻，Li⁺ 未画出）' : '2-甲基环己酮 + Et₃N / Me₃SiCl，加热 → 热力学（取代较多的）硅基烯醇醚（图中 Et₃N 画成 Me₃N，只画去质子一步）',
    netCharge: kin ? -1 : 0,
    atoms, bonds, lps, keyframes,
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.55, type: 'R', label: '酮 + 碱' },
        { id: 'TS1', x: 0.4, E: kin ? 0.72 : 0.9, type: 'TS', label: kin ? 'TS‡（较低）' : 'TS‡（较高）' },
        { id: 'P', x: 1, E: kin ? 0.32 : 0.7, type: 'P', label: kin ? '动力学烯醇负离子（不可逆）' : '热力学烯醇负离子（可逆，被 Me₃SiCl 捕获）' },
      ],
    },
  };
}
const KIN = body('kinetic');
const rx: Reaction = {
  id: 'enolate-control',
  module: 'carbonyl',
  ...(KIN as ReactionBody),
  view: { target: [0.6, -0.8, 0.4], dir: [0.35, 0.72, 0.6], dist: 16 },
  orbitals: [
    {
      /* the axial C–H σ (being broken) lined up with the C=O π* */
      id: 'ch',
      lobes: [{ between: ['C6', 'H6a'], w: 0.42, ph: 1 }, { at: 'C1', dir: [0, -1, 0], len: 0.85, w: 0.5, ph: 1 }, { at: 'C1', dir: [0, 1, 0], len: 0.7, w: 0.44, ph: -1 }, { at: 'O', dir: [0, -1, 0], len: 0.6, w: 0.4, ph: -1 }, { at: 'O', dir: [0, 1, 0], len: 0.6, w: 0.4, ph: 1 }],
      nodes: [{ between: ['C1', 'O'], f: 0.45, r: 0.42 }],
    },
  ],
  arrows: [],
  caveats: ['LDA 画成 Me₂N⁻、Et₃N 画成 Me₃N；Li⁺ 和 THF 未画出。', '热力学分支只画去质子一步，平衡与 Me₃SiCl 捕获在说明中描述。'],
  factors: [
    {
      id: 'cond', label: '条件（Conditions）', def: 0,
      options: [
        { label: 'LDA，THF，−78 °C（动力学控制）', variant: '', text: '快速、不可逆：取代较少的烯醇负离子（来自 C6）。' },
        { label: 'Et₃N / Me₃SiCl，加热（热力学控制）', variant: 'thermo', text: '可逆、平衡：Et₃N 碱性远弱于 LDA，去质子吸能，但两种烯醇负离子之间可以互变；取代较多、更稳定的烯醇（来自 C2）占优，再被 Me₃SiCl 不可逆地捕获。两条路径用的碱不同，能量图的绝对高度不可直接比较。' },
      ],
    },
    {
      id: 'use', label: '后续用途（Use）', def: 0,
      options: [
        { label: '烷基化 / 硅基化', text: '烯醇负离子与 MeI 发生 C-烷基化，与 Me₃SiCl 发生 O-硅基化。', jump: 'enolate-c-o-alkylation' },
        { label: '羟醛反应', text: '烯醇负离子作为亲核试剂进攻羰基。', jump: 'aldol' },
      ],
    },
  ],
  variantFactor: 'cond',
  variants: { thermo: body('thermo') },
};
/* arrows depend on the leaving H (H6a/H6b for kinetic, H2 for thermo): built per variant */
function arrowsFor(path: Path, leaving: string, site: string) {
  const dbl: [string, string] = path === 'kinetic' ? ['C1', 'C6'] : ['C1', 'C2'];
  return [
    { id: 'd1', from: { lp: 'n1' }, to: { atom: leaving }, side: [0, -1, 0] as Vec3 },
    { id: 'd2', from: { bond: [site, leaving] as [string, string] }, to: { bond: dbl }, side: [0, -1, 0] as Vec3, bend: 0.45 },
    { id: 'd3', from: { bond: ['C1', 'O'] as [string, string] }, to: { atom: 'O' }, side: [0, -1, 0] as Vec3, bend: 0.45 },
  ];
}
{
  const k = build('kinetic');
  rx.arrows = arrowsFor('kinetic', k.leaving, k.site);
  const t = build('thermo');
  (rx.variants!.thermo as Partial<ReactionBody>).arrows = arrowsFor('thermo', t.leaving, t.site);
  (rx.variants!.thermo as Partial<ReactionBody>).orbitals = [
    {
      id: 'ch',
      lobes: [{ between: ['C2', 'H2'], w: 0.42, ph: 1 }, { at: 'C1', dir: [0, -1, 0], len: 0.85, w: 0.5, ph: 1 }, { at: 'C1', dir: [0, 1, 0], len: 0.7, w: 0.44, ph: -1 }, { at: 'O', dir: [0, -1, 0], len: 0.6, w: 0.4, ph: -1 }, { at: 'O', dir: [0, 1, 0], len: 0.6, w: 0.4, ph: 1 }],
      nodes: [{ between: ['C1', 'O'], f: 0.45, r: 0.42 }],
    },
  ];
  if (k.leaving !== 'H6a') rx.orbitals[0].lobes[0] = { between: ['C6', k.leaving], w: 0.42, ph: 1 };
}
export default rx;
