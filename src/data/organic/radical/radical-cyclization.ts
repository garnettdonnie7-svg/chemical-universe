import type { AtomDef, BondDef, Keyframe, LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, vadd, vcross, vdot, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, addH, relax } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * 5-exo-trig radical cyclisation (chain propagation, Bu3Sn drawn as Me3Sn):
 *   Me3Sn• + BrC6H2–C5–C4–C3–C2H=C1H2 → Me3SnBr + •C6H2… (5-hexenyl radical)
 *   5-hexenyl radical → cyclopentylmethyl radical (C6 attacks C2, the internal alkene carbon: 5-exo)
 *   cyclopentylmethyl radical + Me3SnH → methylcyclopentane + Me3Sn•
 * Frames: R, TS1 (Br abstraction), I1, TS2 (cyclisation, Beckwith chair-like TS), I2, TS3 (H abstraction), P.
 * The chain is relaxed per frame; C2···C6 is held at a pre-cyclisation distance until TS2.
 */
const ST = [
  { d26: 3.05, c12: 1.34, c6br: 1.95, sp2: ['C1', 'C2'] },
  { d26: 3.05, c12: 1.34, c6br: 2.4, sp2: ['C1', 'C2'] },
  { d26: 3.0, c12: 1.34, c6br: 3.6, sp2: ['C1', 'C2', 'C6'] },
  { d26: 2.3, c12: 1.38, c6br: 4.2, sp2: ['C1'] },
  { d26: 1.55, c12: 1.49, c6br: 4.6, sp2: ['C1'] },
  { d26: 1.55, c12: 1.51, c6br: 4.8, sp2: [] as string[] },
  { d26: 1.54, c12: 1.53, c6br: 5.0, sp2: [] as string[] },
];
/* three methyls on Sn around axis u (pointing from Sn to its fourth partner), angle th from u */
const me3 = (Sn: Vec3, u: Vec3, th: number, pre: string): Pos => {
  const [, e1, e2] = basis(u, [0, 0, 1]);
  const o: Pos = {};
  [0, 1, 2].forEach((k) => {
    const ph = (30 + 120 * k) * D2R;
    o[pre + (k + 1)] = vfrom(Sn, vadd(vmul(u, Math.cos(th * D2R)), vadd(vmul(e1, Math.sin(th * D2R) * Math.cos(ph)), vmul(e2, Math.sin(th * D2R) * Math.sin(ph)))), 2.16);
  });
  return o;
};
/* planar CH2 (alkene or radical): two H in the plane ⟂ n, at ±120° from C→nbr */
const ch2planar = (C: Vec3, nbr: Vec3, n: Vec3): [Vec3, Vec3] => {
  const u = vnorm(vsub(nbr, C));
  const w = vnorm(vcross(n, u));
  const r = (t: number) => vadd(vmul(u, Math.cos(t * D2R)), vmul(w, Math.sin(t * D2R)));
  return [vfrom(C, r(120), 1.08), vfrom(C, r(-120), 1.08)];
};

function build(): Pos[] {
  const memo: Record<string, Vec3> = {};
  /* seed: cyclopentane envelope C2..C6 in the xy plane, C1 exocyclic on C2, Br on C6 */
  const seed: Pos = {};
  ['C2', 'C3', 'C4', 'C5', 'C6'].forEach((k, i) => {
    const a = (90 + i * 72) * D2R;
    seed[k] = [1.3 * Math.cos(a), 1.3 * Math.sin(a), k === 'C4' ? 0.45 : 0];
  });
  seed.C1 = vfrom(seed.C2, [0.2, 1, 0.6], 1.5);
  seed.Br = vfrom(seed.C6, [0.3, 0.4, -1], 1.95);
  const F: Pos[] = [];
  let prev = seed;
  ST.forEach((t, s) => {
    const b: DistC[] = [['C2', 'C3', 1.51], ['C3', 'C4', 1.53], ['C4', 'C5', 1.53], ['C5', 'C6', 1.51], ['C1', 'C2', t.c12]];
    if (s >= 4) b.push(['C2', 'C6', t.d26]);
    const extra: DistC[] = s <= 3 ? [['C2', 'C6', t.d26]] : [];
    if (s <= 1) b.push(['C6', 'Br', t.c6br]);
    const ang: Record<string, number> = {};
    t.sp2.forEach((k) => (ang[k] = 120));
    const r = relax(prev, b, { extra, ang, iters: 1200, fixed: s >= 2 ? ['Br'] : [], ring: s >= 4 ? ['C2', 'C3', 'C4', 'C5', 'C6'] : [] });
    prev = r;
    F[s] = r;
  });
  /* Br leaves along its old C6→Br direction */
  const uBr = vnorm(vsub(F[0].Br, F[0].C6));
  F.forEach((p, s) => {
    if (s >= 1) p.Br = vfrom(p.C6, uBr, ST[s].c6br);
  });
  /* Sn• (Sna) abstracts Br; SnH (Snb) waits near C1 for the last step */
  const uH = vnorm(vadd(vnorm(vsub(F[4].C1, F[4].C2)), [0, 0, 0.8]));
  F.forEach((p, s) => {
    const snBr = s === 0 ? 3.4 : s === 1 ? 2.75 : 2.5;
    p.Sna = vfrom(p.Br, uBr, snBr);
    Object.assign(p, me3(p.Sna, vmul(uBr, -1), s === 0 ? 105 : s === 1 ? 102 : 107, 'Ma'));
    /* Snb–Hs: H points at C1 */
    const C1 = p.C1;
    const dCH = s <= 4 ? 3.3 : s === 5 ? 1.45 : 1.09;
    const dSnH = s <= 4 ? 1.72 : s === 5 ? 1.95 : 3.2;
    p.Hs = vfrom(C1, uH, dCH);
    p.Snb = vfrom(p.Hs, uH, dSnH);
    Object.assign(p, me3(p.Snb, vmul(uH, -1), s <= 4 ? 109.5 : s === 5 ? 100 : 105, 'Mb'));
  });
  /* hydrogens; hand-placed CH2 pairs keep the assignment closest to the neighbouring frame */
  const out: Pos[] = [];
  const keep = (o: Pos, C: string, a: string, b: string, pair: [Vec3, Vec3], ref: Pos | undefined) => {
    let [x, y] = pair;
    if (ref) {
      const d = (q: Vec3, r: Vec3) => Math.hypot(...vsub(vsub(q, o[C]), vsub(r, ref[C])));
      if (d(x, ref[a]) + d(y, ref[b]) > d(y, ref[a]) + d(x, ref[b])) [x, y] = [y, x];
    }
    o[a] = x;
    o[b] = y;
  };
  F.forEach((p, s) => {
    const heavy: [string, string][] = [['C2', 'C3'], ['C3', 'C4'], ['C4', 'C5'], ['C5', 'C6'], ['C1', 'C2']];
    if (s >= 3) heavy.push(['C2', 'C6']);
    if (s <= 1) heavy.push(['C6', 'Br']);
    const hs: Record<string, string[]> = { C3: ['H3a', 'H3b'], C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'], C2: ['H2'] };
    if (s !== 2) hs.C6 = ['H6a', 'H6b'];
    if (s >= 5) {
      hs.C1 = ['H1a', 'H1b'];
      heavy.push(['C1', 'Hs']);
    }
    const SnMe = ['Ma1', 'Ma2', 'Ma3', 'Mb1', 'Mb2', 'Mb3'];
    SnMe.forEach((m) => heavy.push([m[1] === 'a' ? 'Sna' : 'Snb', m]));
    SnMe.forEach((m) => (hs[m] = [m + 'h1', m + 'h2', m + 'h3']));
    const o = addH(p, heavy, hs, memo);
    if (s === 2) {
      /* planar •CH2 at C6, SOMO pointing at C2 */
      const n = vnorm(vsub(p.C2, p.C6));
      keep(o, 'C6', 'H6a', 'H6b', ch2planar(p.C6, p.C5, vnorm(vsub(n, vmul(vnorm(vsub(p.C5, p.C6)), vdot(n, vnorm(vsub(p.C5, p.C6))))))), out[1]);
    }
    if (s <= 4) {
      /* C1: alkene CH2 (in the C1=C2–C3 plane) or •CH2 (SOMO toward Hs) */
      const n = s <= 3 ? vnorm(vcross(vsub(p.C1, p.C2), vsub(p.C3, p.C2))) : vnorm(vsub(p.Hs, p.C1));
      keep(o, 'C1', 'H1a', 'H1b', ch2planar(p.C1, p.C2, n), out[s - 1]);
    }
    out.push(o);
  });
  /* the sp3 frames after a hand-placed one follow it too */
  for (const [s, C, a, b] of [[3, 'C6', 'H6a', 'H6b'], [4, 'C6', 'H6a', 'H6b'], [5, 'C1', 'H1a', 'H1b'], [6, 'C1', 'H1a', 'H1b']] as [number, string, string, string][]) {
    const o = out[s];
    keep(o, C, a, b, [o[a], o[b]], out[s - 1]);
  }
  return out;
}

const F = build();
const SnMe = ['Ma1', 'Ma2', 'Ma3', 'Mb1', 'Mb2', 'Mb3'];
const atoms: AtomDef[] = [
  ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6', ...SnMe].map((id) => ({ id, el: 'C' })), { id: 'Br', el: 'Br' }, { id: 'Sna', el: 'Sn' }, { id: 'Snb', el: 'Sn' },
  ...['H1a', 'H1b', 'H2', 'H3a', 'H3b', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b', 'Hs', ...SnMe.flatMap((m) => [m + 'h1', m + 'h2', m + 'h3'])].map((id) => ({ id, el: 'H' })),
];
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const bonds: BondDef[] = [
  { a: 'C1', b: 'C2', o: 2 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C2', b: 'C6', o: 0 },
  { a: 'C6', b: 'Br', o: 1 }, { a: 'Sna', b: 'Br', o: 0 }, { a: 'Snb', b: 'Hs', o: 1 }, { a: 'C1', b: 'Hs', o: 0 },
  ...hb('C1', ['H1a', 'H1b']), ...hb('C2', ['H2']), ...hb('C3', ['H3a', 'H3b']), ...hb('C4', ['H4a', 'H4b']), ...hb('C5', ['H5a', 'H5b']), ...hb('C6', ['H6a', 'H6b']),
  ...SnMe.flatMap((m) => [{ a: m[1] === 'a' ? 'Sna' : 'Snb', b: m, o: 1 }, ...hb(m, [m + 'h1', m + 'h2', m + 'h3'])]),
];
const lps: LpDef[] = [
  { id: 'b1', atom: 'Br', away: 'C6', ang: 70.5, az: 0, hint: [0, 0, 1] }, { id: 'b2', atom: 'Br', away: 'C6', ang: 70.5, az: 120, hint: [0, 0, 1] }, { id: 'b3', atom: 'Br', away: 'C6', ang: 70.5, az: 240, hint: [0, 0, 1] },
  { id: 'sa', atom: 'Sna', e: 1, toward: 'Br' },
  { id: 'c6', atom: 'C6', e: 1, toward: 'C2', on: 0 },
  { id: 'c1', atom: 'C1', e: 1, toward: 'Hs', on: 0 },
  { id: 'sb', atom: 'Snb', e: 1, toward: 'Hs', on: 0 },
];
const B2 = (a: string, b: string) => [a, b] as [string, string];
const keyframes: Keyframe[] = [
  {
    title: 'Bu₃Sn• + 6-溴-1-己烯', pos: F[0], radicals: ['Sna'], arrows: ['f1', 'f2', 'f3'], ep: 0,
    text: '链引发：AIBN 受热分解出的自由基从 Bu₃SnH 夺取 H，生成 Bu₃Sn•（图中从 Bu₃Sn• 开始）。锡自由基亲卤素：Sn–Br 键比 C–Br 键强，夺溴放热。',
  },
  { title: '过渡态 TS1‡（夺取 Br 原子）', ts: true, pos: F[1], bonds: { 'C6-Br': 0.5, 'Sna-Br': 0.5 }, lp: { sa: 0.5, c6: 0.5 }, radicals: [], arrows: ['f1', 'f2', 'f3'], ep: 1 / 6, text: 'Br 原子在 C 与 Sn 之间转移（单电子转移，鱼钩箭头）。' },
  {
    title: '5-己烯基自由基 + Bu₃SnBr', pos: F[2], bonds: { 'C6-Br': 0, 'Sna-Br': 1 }, lp: { sa: 0, c6: 1 }, radicals: ['C6'], exceptions: { C6: 'radical' }, arrows: ['g1', 'g2', 'g3'], orbs: ['somo'], ep: 2 / 6,
    text: '伯碳自由基（平面 •CH₂）。它可以被 Bu₃SnH 直接还原，也可以先进攻分子内的 C=C；环化速率常数约 10⁵ s⁻¹（25 °C）。',
    orb: 'C6 的 SOMO 从约 107° 的角度接近 C2（Beckwith 模型，定性示意），与 C1=C2 的 π* 在 C2 端重叠：五元环过渡态能达到这一角度，六元环（6-endo，进攻 C1）反而不能。',
  },
  {
    title: '过渡态 TS2‡（5-exo-trig 环化）', ts: true, pos: F[3], bonds: { 'C2-C6': 0.5, 'C1-C2': 1.5 }, lp: { c6: 0.5, c1: 0.5 }, radicals: [], arrows: ['g1', 'g2', 'g3'], orbs: ['somo'], ep: 3 / 6,
    text: '类椅式过渡态（Beckwith–Houk）：五元环的成环过渡态张力小、轨道取向合适，动力学上远快于 6-endo（约 50:1），尽管 6-endo 生成更稳定的仲碳自由基。',
  },
  {
    title: '环戊基甲基自由基', pos: F[4], bonds: { 'C2-C6': 1, 'C1-C2': 1 }, lp: { c6: 0, c1: 1 }, radicals: ['C1'], exceptions: { C1: 'radical' }, arrows: ['h1', 'h2', 'h3'], ep: 4 / 6,
    text: 'C–C σ 键代替 π 键，环化放热约 14 kcal/mol（示意），在常温下不可逆。',
  },
  { title: '过渡态 TS3‡（夺取 H 原子）', ts: true, pos: F[5], bonds: { 'C1-Hs': 0.5, 'Snb-Hs': 0.5 }, lp: { c1: 0.5, sb: 0.5 }, radicals: [], arrows: ['h1', 'h2', 'h3'], ep: 5 / 6, text: 'Sn–H 键较弱（约 74 kcal/mol，示意），H 原子转移给碳自由基。' },
  {
    title: '甲基环戊烷 + Bu₃Sn•', pos: F[6], bonds: { 'C1-Hs': 1, 'Snb-Hs': 0 }, lp: { c1: 0, sb: 1 }, radicals: ['Snb'], ep: 1,
    text: '新的 Bu₃Sn• 继续夺取下一分子溴代物的 Br，形成链反应。Bu₃SnH 浓度要低（缓慢滴加），否则 5-己烯基自由基在环化前就被直接还原成 1-己烯。',
  },
];
const rx: Reaction = {
  id: 'radical-cyclization',
  module: 'radical',
  equation: '6-溴-1-己烯 + Bu₃SnH →（AIBN，加热）甲基环戊烷 + Bu₃SnBr（图中 Bu₃Sn 画成 Me₃Sn）',
  netCharge: 0,
  atoms, bonds, lps, keyframes,
  view: { target: [0.5, 0, 0], dir: [0.3, 0.45, 0.84], dist: 20 },
  orbitals: [
    {
      id: 'somo',
      lobes: [
        { at: 'C6', toward: 'C2', len: 0.9, w: 0.52, ph: 1 }, { at: 'C6', away: 'C2', len: 0.7, w: 0.46, ph: -1 },
        { at: 'C2', toward: 'C6', len: 0.85, w: 0.5, ph: 1 }, { at: 'C2', away: 'C6', len: 0.65, w: 0.44, ph: -1 },
        { at: 'C1', par: ['C2', 'C6'], len: 0.65, w: 0.44, ph: 1 }, { at: 'C1', par: ['C6', 'C2'], len: 0.65, w: 0.44, ph: -1 },
      ],
      nodes: [{ between: ['C1', 'C2'], f: 0.5, r: 0.4 }],
    },
  ],
  arrows: [
    { id: 'f1', half: true, from: { lp: 'sa' }, to: { bond: B2('Sna', 'Br') }, bend: 0.4 },
    { id: 'f2', half: true, from: { bond: B2('C6', 'Br') }, to: { bond: B2('Sna', 'Br') }, bend: 0.5 },
    { id: 'f3', half: true, from: { bond: B2('C6', 'Br') }, to: { atom: 'C6' }, bend: 0.6 },
    { id: 'g1', half: true, from: { lp: 'c6' }, to: { bond: B2('C2', 'C6') }, bend: 0.4 },
    { id: 'g2', half: true, from: { bond: B2('C1', 'C2') }, to: { bond: B2('C2', 'C6') }, bend: 0.5 },
    { id: 'g3', half: true, from: { bond: B2('C1', 'C2') }, to: { atom: 'C1' }, bend: 0.6 },
    { id: 'h1', half: true, from: { lp: 'c1' }, to: { bond: B2('C1', 'Hs') }, bend: 0.4 },
    { id: 'h2', half: true, from: { bond: B2('Snb', 'Hs') }, to: { bond: B2('C1', 'Hs') }, bend: 0.5 },
    { id: 'h3', half: true, from: { bond: B2('Snb', 'Hs') }, to: { atom: 'Snb' }, bend: 0.6 },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.52, type: 'R', label: 'Bu₃Sn• + RBr' },
      { id: 'TS1', x: 1 / 6, E: 0.62, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 2 / 6, E: 0.44, type: 'I', label: '5-己烯基自由基' },
      { id: 'TS2', x: 3 / 6, E: 0.62, type: 'TS', label: 'TS2‡（5-exo）' },
      { id: 'I2', x: 4 / 6, E: 0.24, type: 'I', label: '环戊基甲基自由基' },
      { id: 'TS3', x: 5 / 6, E: 0.4, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '甲基环戊烷 + Bu₃Sn•' },
    ],
  },
  caveats: ['Bu₃Sn 画成 Me₃Sn；链引发（AIBN）只在说明中描述。', '能量数值与速率常数为示意。'],
  factors: [
    {
      id: 'mode', label: '成环方式（Ring closure）', def: 0,
      options: [
        { label: '5-exo-trig（本例）', text: '动力学优先：过渡态张力小，SOMO 可以以约 107° 接近 C2。' },
        { label: '6-endo-trig', dE: { TS2: 0.1, I2: -0.04 }, text: '生成更稳定的环己基（仲）自由基，但过渡态需要更大的扭曲，速度约慢 50 倍；只有 C2 上有取代基阻碍 5-exo 时才变得重要。' },
      ],
    },
    {
      id: 'conc', label: 'Bu₃SnH 浓度', def: 0,
      options: [
        { label: '低浓度（慢慢滴加）', text: '自由基有时间先环化，主要得到甲基环戊烷。' },
        { label: '高浓度', dE: { TS3: -0.06 }, text: '5-己烯基自由基在环化前就被 Bu₃SnH 截获，生成未环化的 1-己烯（竞争：k_环化 vs k_H[Bu₃SnH]）。' },
      ],
    },
    {
      id: 'clock', label: '自由基钟（Radical clock）', def: 0,
      options: [
        { label: '5-己烯基（k ≈ 10⁵ s⁻¹）', text: '已知速率的环化反应可作为“钟”，测定未知自由基反应的速率。' },
        { label: '环丙基甲基开环（k ≈ 10⁸ s⁻¹）', dE: { TS2: -0.1 }, text: '更快的自由基钟：环丙基甲基自由基开环生成 3-丁烯基自由基。' },
      ],
    },
  ],
};
export default rx;
