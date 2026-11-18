import type { AtomDef, BondDef, Keyframe, LpMode, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { bent, tet3, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, addH, lerpPos, relax } from '../helpers.ts';

type Pos = Record<string, Vec3>;
type Path = 'axial' | 'equatorial';
const D2R = Math.PI / 180;

/*
 * 4-tert-Butylcyclohexanone, chair in the xy plane (z up), C1 = C=O on +x (its axial direction is +z),
 * t-Bu equatorial on C4 (locks the chair). Small BH4− attacks from the axial face (+z side) → H axial, O
 * equatorial → trans-4-t-Bu-cyclohexanol. Bulky L-Selectride (drawn as HBMe3−, sec-Bu → Me) attacks from the
 * equatorial face (−z side) → H equatorial, O axial → cis alcohol. MeOH then protonates the alkoxide. Li+/Na+ omitted.
 */
const RING = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'];
function chair(): Pos {
  const p: Pos = {};
  RING.forEach((k, i) => {
    const a = i * 60 * D2R;
    p[k] = [1.45 * Math.cos(a), 1.45 * Math.sin(a), i % 2 ? -0.25 : 0.25];
  });
  p.O = vfrom(p.C1, [1, 0, 0], 1.22);
  const eq4 = vnorm(vadd(vmul(vnorm([p.C4[0], p.C4[1], 0]), 0.94), [0, 0, 0.33]));
  p.Cq = vfrom(p.C4, eq4, 1.54);
  tet3(eq4, [0, 0, 1], 0).forEach((d, i) => (p['Ct' + (i + 1)] = vfrom(p.Cq, d, 1.53)));
  return p;
}
const CC: DistC[] = [['C2', 'C3', 1.53], ['C3', 'C4', 1.53], ['C4', 'C5', 1.53], ['C5', 'C6', 1.53], ['C4', 'Cq', 1.55], ['Cq', 'Ct1', 1.53], ['Cq', 'Ct2', 1.53], ['Cq', 'Ct3', 1.53]];
const BR: DistC[] = [...CC, ['C1', 'C2', 1.51], ['C6', 'C1', 1.51], ['C1', 'O', 1.22]];
const BI: DistC[] = [...CC, ['C1', 'C2', 1.53], ['C6', 'C1', 1.53], ['C1', 'O', 1.42]];
const pairs = (b: DistC[]) => b.map(([a, c]) => [a, c] as [string, string]);
const HS: Record<string, string[]> = {
  C2: ['H2a', 'H2b'], C3: ['H3a', 'H3b'], C4: ['H4'], C5: ['H5a', 'H5b'], C6: ['H6a', 'H6b'],
  Ct1: ['Ht1', 'Ht2', 'Ht3'], Ct2: ['Ht4', 'Ht5', 'Ht6'], Ct3: ['Ht7', 'Ht8', 'Ht9'], Cm: ['Hc1', 'Hc2', 'Hc3'],
};
const up = (C: Vec3, a: Vec3, b: Vec3): Vec3 => {
  const n = vnorm(vcross(vsub(a, C), vsub(b, C)));
  return n[2] < 0 ? vmul(n, -1) : n;
};

function build(path: Path) {
  const big = path === 'equatorial';
  const memo: Record<string, Vec3> = {};
  const R = relax(chair(), BR, { iters: 800 });
  const n = up(R.C1, R.C2, R.C6);
  const face = big ? vmul(n, -1) : n; /* axial attack from +n, equatorial attack from −n */
  const dAtt = bent(vnorm(vsub(R.O, R.C1)), face, 107);
  /* alkoxide: pre-pyramidalise C1's neighbours away from the incoming H */
  const g: Pos = { ...R };
  for (const k of ['C2', 'C6', 'O']) g[k] = vadd(R[k], vmul(dAtt, -0.35));
  const I = relax(g, BI, { iters: 800 });
  /* methanol below/beside O, on the face away from the donor */
  const uCO = vnorm(vsub(R.O, R.C1));
  const wM = vnorm(vadd(vmul(uCO, 0.7), vmul(face, -0.7)));
  const methanol = (Opos: Vec3, dist: number): Pos => {
    const Om = vfrom(Opos, wM, dist);
    return { Om, Hm: vfrom(Om, vsub(Opos, Om), 0.98), Cm: vfrom(Om, vadd(vmul(wM, 0.4), vnorm(vcross(wM, [0, 1, 0]))), 1.42) };
  };
  /* donor: BH4− or HBMe3− (H first, the other three tetrahedral; flattened to BX3 after transfer) */
  const donor = (Hpos: Vec3, dirB: Vec3, planar: boolean, env: Pos = R): Pos => {
    const B = vfrom(Hpos, dirB, planar ? (big ? 4.0 : 3.1) : 1.21);
    /* roll chosen to keep the three other substituents (and, for methyls, a point 1 Å further out) away from the substrate */
    const envP = Object.values(env);
    let best: Vec3[] = [];
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const t = tet3(dirB, [0, 0, 1], r).map((d) => (planar ? vnorm(vsub(d, vmul(dirB, vdot(d, dirB)))) : d));
      const pts = t.flatMap((d) => (big ? [vfrom(B, d, 1.62), vfrom(B, d, 2.6)] : [vfrom(B, d, 1.21)]));
      const m = Math.min(...pts.flatMap((q) => envP.map((e) => Math.hypot(q[0] - e[0], q[1] - e[1], q[2] - e[2]))));
      if (m > bs) [bs, best] = [m, t];
    }
    const o: Pos = { B, Hb1: Hpos };
    if (big) best.forEach((d, i) => (o['Cb' + (i + 1)] = vfrom(B, d, 1.62)));
    else best.forEach((d, i) => (o['Hb' + (i + 2)] = vfrom(B, d, 1.21)));
    return o;
  };
  const F: Pos[] = [];
  F[0] = { ...R, ...donor(vfrom(R.C1, dAtt, 2.75), dAtt, false), ...methanol(R.O, 2.95) };
  F[2] = { ...I, ...donor(vfrom(I.C1, dAtt, 1.1), dAtt, true), ...methanol(I.O, 2.73) };
  F[4] = { ...I, ...donor(vfrom(I.C1, dAtt, 1.1), dAtt, true), ...methanol(I.O, 3.0) };
  F[4].Hm = vfrom(I.O, wM, 0.97);
  const hs = (k: number): Record<string, string[]> => {
    const h: Record<string, string[]> = { ...HS };
    if (big) Object.assign(h, { Cb1: ['Hd1', 'Hd2', 'Hd3'], Cb2: ['Hd4', 'Hd5', 'Hd6'], Cb3: ['Hd7', 'Hd8', 'Hd9'] });
    if (k >= 2) h.C1 = ['Hb1'];
    return h;
  };
  const heavy = (k: number): [string, string][] => [...pairs(k === 0 ? BR : BI), ['Om', 'Cm'], ...(big ? [['B', 'Cb1'], ['B', 'Cb2'], ['B', 'Cb3']] as [string, string][] : [])];
  memo.Hb1 = dAtt;
  const memoOut = memo;
  for (const k of [0, 2, 4]) {
    const keep = { Hb1: F[k].Hb1, Hm: F[k].Hm };
    const w = addH(F[k], heavy(k), hs(k), memo);
    F[k] = { ...w, Hb1: k >= 2 ? w.Hb1 : keep.Hb1, Hm: keep.Hm };
  }
  /* donor follows the transferred H in k2/k4 */
  for (const k of [2, 4]) {
    const d = donor(F[k].Hb1, dAtt, true);
    const sh = vsub(d.B, F[k].B);
    for (const key of Object.keys(F[k])) if (key === 'B' || key.startsWith('Cb') || key.startsWith('Hd') || (key.startsWith('Hb') && key !== 'Hb1')) F[k][key] = vadd(F[k][key], sh);
  }
  F[1] = lerpPos(F[0], F[2], 0.5);
  {
    const T = F[1];
    const nT = up(T.C1, T.C2, T.C6);
    const dT = bent(vnorm(vsub(T.O, T.C1)), big ? vmul(nT, -1) : nT, 107);
    /* TS: C···H 1.55, B–H 1.35; donor substituents re-rolled against this frame */
    const Hts = vfrom(T.C1, dT, 1.55);
    for (const k of Object.keys(T)) if (k === 'B' || k.startsWith('Cb') || k.startsWith('Hd') || (k.startsWith('Hb') && k !== 'Hb1')) delete T[k];
    Object.assign(T, donor(vfrom(Hts, dT, 0.14), dT, false, T));
    T.Hb1 = Hts;
    if (big) Object.assign(T, addH(T, [['B', 'Cb1'], ['B', 'Cb2'], ['B', 'Cb3']], { Cb1: ['Hd1', 'Hd2', 'Hd3'], Cb2: ['Hd4', 'Hd5', 'Hd6'], Cb3: ['Hd7', 'Hd8', 'Hd9'] }, { ...memoOut }));
  }
  F[3] = lerpPos(F[2], F[4], 0.5);
  F[3].Hm = vlerp(F[3].O, F[3].Om, 0.5);
  return F;
}

function body(path: Path): Partial<ReactionBody> {
  const F = build(path);
  const big = path === 'equatorial';
  const ringH = ['H2a', 'H2b', 'H3a', 'H3b', 'H4', 'H5a', 'H5b', 'H6a', 'H6b'];
  const atoms: AtomDef[] = [
    ...RING.map((id) => ({ id, el: 'C' })), { id: 'O', el: 'O' }, ...ringH.map((id) => ({ id, el: 'H' })),
    { id: 'Cq', el: 'C' }, ...['Ct1', 'Ct2', 'Ct3'].map((id) => ({ id, el: 'C' })), ...[1, 2, 3, 4, 5, 6, 7, 8, 9].map((i) => ({ id: 'Ht' + i, el: 'H' })),
    { id: 'B', el: 'B' }, { id: 'Hb1', el: 'H' },
    ...(big ? [...['Cb1', 'Cb2', 'Cb3'].map((id) => ({ id, el: 'C' })), ...[1, 2, 3, 4, 5, 6, 7, 8, 9].map((i) => ({ id: 'Hd' + i, el: 'H' }))] : ['Hb2', 'Hb3', 'Hb4'].map((id) => ({ id, el: 'H' }))),
    { id: 'Om', el: 'O' }, { id: 'Hm', el: 'H' }, { id: 'Cm', el: 'C' }, ...['Hc1', 'Hc2', 'Hc3'].map((id) => ({ id, el: 'H' })),
  ];
  const hb = (C: string, ids: string[]): BondDef[] => ids.map((h) => ({ a: C, b: h, o: 1 }));
  const bonds: BondDef[] = [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
    { a: 'C1', b: 'O', o: 2, ref: 'C2' },
    ...hb('C2', ['H2a', 'H2b']), ...hb('C3', ['H3a', 'H3b']), ...hb('C4', ['H4']), ...hb('C5', ['H5a', 'H5b']), ...hb('C6', ['H6a', 'H6b']),
    { a: 'C4', b: 'Cq', o: 1 }, ...hb('Cq', ['Ct1', 'Ct2', 'Ct3']), ...hb('Ct1', ['Ht1', 'Ht2', 'Ht3']), ...hb('Ct2', ['Ht4', 'Ht5', 'Ht6']), ...hb('Ct3', ['Ht7', 'Ht8', 'Ht9']),
    { a: 'B', b: 'Hb1', o: 1 },
    ...(big ? [...hb('B', ['Cb1', 'Cb2', 'Cb3']), ...hb('Cb1', ['Hd1', 'Hd2', 'Hd3']), ...hb('Cb2', ['Hd4', 'Hd5', 'Hd6']), ...hb('Cb3', ['Hd7', 'Hd8', 'Hd9'])] : hb('B', ['Hb2', 'Hb3', 'Hb4'])),
    { a: 'Om', b: 'Hm', o: 1 }, { a: 'Om', b: 'Cm', o: 1 }, ...hb('Cm', ['Hc1', 'Hc2', 'Hc3']),
    { a: 'C1', b: 'Hb1', o: 0 }, { a: 'O', b: 'Hm', o: 0 },
  ];
  const LP_I: Record<string, LpMode> = { o1: { away: 'C1', ang: 70.5, az: 0, ref: 'Hb1' }, o2: { away: 'C1', ang: 70.5, az: 120, ref: 'Hb1' }, o3: { away: 'C1', ang: 70.5, az: 240, ref: 'Hb1' } };
  const LP_P: Record<string, LpMode> = { o1: { tet: ['C1', 'Hm'], k: 0 }, o2: { tet: ['C1', 'Hm'], k: 1 }, om1: { away: 'Cm', ang: 70.5, az: 0 }, om2: { away: 'Cm', ang: 70.5, az: 120 }, om3: { away: 'Cm', ang: 70.5, az: 240 } };
  const donor = big ? 'L-Selectride（HBMe₃⁻ 代表）' : 'BH₄⁻';
  const keyframes: Keyframe[] = [
    {
      title: `4-叔丁基环己酮 + ${donor}`, pos: F[0], q: { B: '−' }, arrows: ['h1', 'h2'], orbs: ['lumo'], ep: 0,
      text: big
        ? '大位阻的 L-Selectride 从平伏方向（羰基的另一面）进攻：直立方向被 C3、C5 上的直立 H 挡住。叔丁基被锁在平伏键上，椅式构象不能翻转。'
        : '小的 BH₄⁻ 优先从直立方向进攻：平伏方向进攻时会与 C2、C6 上的平伏 H 产生扭转张力（重叠），直立进攻则避开了它。叔丁基把椅式构象锁住。',
      orb: big
        ? 'B–H σ 从羰基另一面进入 π* 在 C 上的瓣，仍沿约 107° 进攻（定性示意）；大取代基与 3,5-直立 H 的空间排斥使直立面不可达。'
        : 'B–H σ（HOMO）沿约 107° 进入 C=O π*（LUMO）在直立面一侧的瓣（定性示意）。Cieplak 等观点认为与相邻 C–H σ 的反式共平面给电子也有贡献（存在争议）。',
    },
    {
      title: `过渡态 1（TS1‡，${big ? '平伏' : '直立'}进攻，决速）`, ts: true, pos: F[1], bonds: { 'B-Hb1': 0.5, 'C1-Hb1': 0.5, 'C1-O': 1.5 }, lp: { o3: 0.5 }, q: { B: 'δ−', O: 'δ−' }, arrows: ['h1', 'h2'], orbs: ['lumo'], ep: 0.22,
      text: big ? '新的 H 进入平伏位置，O 被推到直立位置。' : '新的 H 进入直立位置，O 被推到平伏位置。',
    },
    {
      title: big ? '醇盐（OH 直立）' : '醇盐（OH 平伏）', pos: F[2], bonds: { 'B-Hb1': 0, 'C1-Hb1': 1, 'C1-O': 1 }, lp: { o3: 1 }, lpSpec: LP_I, q: { O: '−' }, exceptions: { B: 'electron-deficient' }, arrows: ['p1', 'p3'], ep: 0.48,
      text: '甲醇质子化醇盐（醇的构型在这一步之前已经确定）。',
    },
    {
      title: '过渡态 2（TS2‡，质子转移）', ts: true, pos: F[3], bonds: { 'O-Hm': 0.5, 'Om-Hm': 0.5 }, lp: { o3: 0.5, om3: 0.5 }, lpSpec: LP_I, q: { O: 'δ−', Om: 'δ−' }, exceptions: { B: 'electron-deficient' }, arrows: ['p1', 'p3'], ep: 0.62,
      text: '快速的质子转移。',
    },
    {
      title: big ? '顺-4-叔丁基环己醇（主要产物）' : '反-4-叔丁基环己醇（主要产物）', pos: F[4], bonds: { 'O-Hm': 1, 'Om-Hm': 0 }, lp: { o3: 0, om3: 1 }, lpSpec: LP_P, q: { Om: '−' }, exceptions: { B: 'electron-deficient' }, ep: 1,
      text: big
        ? 'OH 直立、叔丁基平伏 → 顺式（1,4-位一个直立一个平伏）。L-Selectride 给出很高的顺式选择性，得到热力学上较不稳定的异构体（动力学控制）。'
        : 'OH 与叔丁基都在平伏键上 → 反式（热力学更稳定的异构体）。NaBH₄ 以反式为主但不完全，选择性约 9:1 的量级（示意）。',
    },
  ];
  return {
    equation: big
      ? '4-叔丁基环己酮 + L-Selectride（Li[sec-Bu₃BH]，图中画成 HBMe₃⁻）→ 顺-4-叔丁基环己醇（平伏进攻）'
      : '4-叔丁基环己酮 + NaBH₄ / MeOH → 反-4-叔丁基环己醇为主（直立进攻）',
    netCharge: -1,
    atoms, bonds, keyframes,
    lps: [
      { id: 'o1', atom: 'O', away: 'C1', ang: 60, az: 90, ref: 'C2' }, { id: 'o2', atom: 'O', away: 'C1', ang: 60, az: 270, ref: 'C2' }, { id: 'o3', atom: 'O', away: 'C1', ang: 0, on: 0 },
      { id: 'om1', atom: 'Om', tet: ['Cm', 'Hm'], k: 0 }, { id: 'om2', atom: 'Om', tet: ['Cm', 'Hm'], k: 1 }, { id: 'om3', atom: 'Om', toward: 'Hm', on: 0 },
    ],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.55, type: 'R', label: '酮 + 负氢试剂' },
        { id: 'TS1', x: 0.22, E: big ? 0.88 : 0.82, type: 'TS', label: `TS1‡（${big ? '平伏' : '直立'}进攻，决速）` },
        { id: 'I1', x: 0.48, E: 0.35, type: 'I', label: '醇盐' },
        { id: 'TS2', x: 0.62, E: 0.42, type: 'TS', label: 'TS2‡' },
        { id: 'P', x: 1, E: big ? 0.2 : 0.15, type: 'P', label: big ? '顺式醇' : '反式醇' },
      ],
    },
  };
}

const AX = body('axial');
const rx: Reaction = {
  id: 'stereoselective-hydride',
  module: 'reduction',
  ...(AX as ReactionBody),
  view: { target: [0, 0, 0.8], dir: [0.15, -0.95, 0.3], dist: 18 },
  centers: undefined,
  orbitals: [
    {
      id: 'lumo',
      lobes: [
        { between: ['B', 'Hb1'], w: 0.42, ph: 1 }, { at: 'C1', toward: 'Hb1', len: 1.0, w: 0.58, ph: 1 }, { at: 'C1', away: 'Hb1', len: 0.8, w: 0.5, ph: -1 },
        { at: 'O', par: ['C1', 'Hb1'], len: 0.65, w: 0.44, ph: -1 }, { at: 'O', par: ['Hb1', 'C1'], len: 0.65, w: 0.44, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'O'], f: 0.45, r: 0.45 }],
    },
  ],
  arrows: [
    { id: 'h1', from: { bond: ['B', 'Hb1'] }, to: { bond: ['C1', 'Hb1'] }, side: [0, -1, 0], bend: 0.45 },
    { id: 'h2', from: { bond: ['C1', 'O'] }, to: { atom: 'O' }, side: [0, -1, 0], bend: 0.45 },
    { id: 'p1', from: { lp: 'o3' }, to: { bond: ['O', 'Hm'] }, side: [0, -1, 0] },
    { id: 'p3', from: { bond: ['Om', 'Hm'] }, to: { atom: 'Om' }, side: [0, -1, 0], bend: 0.45 },
  ],
  caveats: [
    'L-Selectride 的仲丁基画成甲基，Li⁺ / Na⁺ 未画出；只画出参与质子转移的一个甲醇分子。',
    '直立 / 平伏进攻的成因（扭转张力、空间位阻、Cieplak 的 σ 给电子）至今有不同解释，图中按主流教材的扭转张力 + 空阻写法。',
  ],
  factors: [
    {
      id: 'reag', label: '负氢试剂（Hydride reagent）', def: 0,
      options: [
        { label: 'NaBH₄ / LiAlH₄（小）', variant: '', text: '直立进攻为主 → 平伏 OH → 反式醇（示意：约 9:1）。' },
        { label: 'L-Selectride（大）', variant: 'equatorial', text: '平伏进攻 → 直立 OH → 顺式醇，选择性很高。' },
      ],
    },
    {
      id: 'why', label: '面选择性的解释（存在争议）', def: 0,
      options: [
        { label: '扭转张力（Felkin）', text: '平伏进攻的过渡态中新形成的 C–H 与 C2、C6 的平伏 H 接近重叠；直立进攻无此张力。' },
        { label: '空间位阻', text: '直立进攻会受到 C3、C5 直立 H 的阻挡，对大试剂起主导作用。' },
        { label: 'Cieplak 效应', text: '另一种观点：新形成的键与反式共平面的 C–H σ 键给电子作用有利于直立进攻；这一解释仍有争议。' },
      ],
    },
    {
      id: 'rel', label: '相关反应', def: 0,
      options: [
        { label: '无取代环己酮（NaBH₄）', text: '同样的直立 / 平伏问题，但环可翻转，看不出立体选择性。', jump: 'nabh4' },
        { label: 'Felkin–Anh 模型', text: '开链 α-手性羰基的面选择性。', jump: 'felkin-anh' },
      ],
    },
  ],
  variantFactor: 'reag',
  variants: { equatorial: body('equatorial') },
};
export default rx;
