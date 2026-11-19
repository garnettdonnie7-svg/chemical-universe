import type { AtomDef, BondDef, Keyframe, LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, vadd, vcross, vdot, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Kolbe electrolysis of valerate (pentanoate): 2 C4H9CO2⁻ − 2 e⁻ (Pt anode) → 2 C4H9CO2• → 2 C4H9• + 2 CO2 → C8H18.
 * The anode is drawn as four Pt atoms (y = −2.3); two of them carry a "+" for electron bookkeeping (they accept the
 * two electrons). Frames: R, TS1 (electron transfer to the anode), I1 (2 RCO2•), TS2 (decarboxylation), I2 (2 R• + 2 CO2),
 * TS3 (radical coupling), P (octane + 2 CO2). Chains a (x < 0) and b (x > 0) mirror each other.
 */
const PT: Vec3[] = [[-4.15, -2.6, 0], [-1.38, -2.6, 0], [1.38, -2.6, 0], [4.15, -2.6, 0]];
/* planar CH2 (radical): two H in the plane ⟂ n, at ±120° from C→nbr */
const ch2planar = (C: Vec3, nbr: Vec3, n: Vec3): [Vec3, Vec3] => {
  const u = vnorm(vsub(nbr, C));
  const w = vnorm(vcross(n, u));
  const r = (t: number) => vadd(vmul(u, Math.cos(t * D2R)), vmul(w, Math.sin(t * D2R)));
  return [vfrom(C, r(120), 1.08), vfrom(C, r(-120), 1.08)];
};
/* per frame: Cc–C1, C–O lengths, how far the two C1 have leaned toward each other (target C1···C1), CO2 drift */
const T = [
  { cc: 1.53, co: 1.26, c1c1: 4.2, drift: 0 },
  { cc: 1.53, co: 1.25, c1c1: 4.2, drift: 0 },
  { cc: 1.54, co: 1.24, c1c1: 4.2, drift: 0 },
  { cc: 2.0, co: 1.2, c1c1: 4.0, drift: 0.3 },
  { cc: 3.0, co: 1.17, c1c1: 3.6, drift: 1.2 },
  { cc: 3.4, co: 1.16, c1c1: 2.4, drift: 1.6 },
  { cc: 3.6, co: 1.16, c1c1: 1.54, drift: 1.8 },
];
function chain(sign: 1 | -1, t: (typeof T)[number], twist: number): Pos {
  /* C1 of each chain sits at x = ±c1c1/2; the carboxylate below it, the zig-zag chain going up and outward */
  const h = t.c1c1 / 2;
  const C1: Vec3 = [sign * h, 2.1, 0];
  const p: Pos = { C1 };
  const dCc = vnorm([sign * 0.25, -1, 0]);
  const Cc = vfrom(C1, dCc, t.cc);
  /* CO2 leaves sideways and toward the viewer, away from the electrode */
  const [d0, d1, d2] = ('1,0.3,0.8').split(',').map(Number);
  const down = vadd(Cc, [sign * d0 * t.drift, d1 * t.drift, d2 * t.drift]);
  p.Cc = down;
  /* carboxylate / CO2: O's toward the anode, bent (≈125°) until linear CO2 */
  const lin = t.co < 1.19;
  const a = lin ? 90 : 62;
  const dirO = (s2: number): Vec3 => vnorm([Math.sin(a * D2R) * s2, -Math.cos(a * D2R), 0]);
  p.Oa = vfrom(p.Cc, lin ? [0, -1, 0] : dirO(-1), t.co);
  p.Ob = vfrom(p.Cc, lin ? [0, 1, 0] : dirO(1), t.co);
  if (lin) {
    /* linear CO2, tilted toward the viewer as it leaves the electrode */
    const [ax0, ax1, ax2] = ('0.3,-0.35,0.9').split(',').map(Number);
    const ax = vnorm([sign * ax0, ax1, ax2]);
    p.Oa = vfrom(p.Cc, ax, -t.co);
    p.Ob = vfrom(p.Cc, ax, t.co);
  }
  /* butyl chain: zig-zag in the xy plane, going up */
  /* zig-zag (∠C–C–C ≈ 112°); after coupling the two chains twist apart about the C1–C1 axis (staggered) */
  const rho = (sign * twist * D2R) / 1;
  const rx = (v: Vec3): Vec3 => [v[0], v[1] * Math.cos(rho) - v[2] * Math.sin(rho), v[1] * Math.sin(rho) + v[2] * Math.cos(rho)];
  const z1 = rx(vnorm([sign * 0.37, 0.93, 0]));
  const z2 = rx(vnorm([-sign * 0.72, 0.69, 0]));
  p.C2 = vfrom(C1, z1, 1.53);
  p.C3 = vfrom(p.C2, z2, 1.53);
  p.C4 = vfrom(p.C3, z1, 1.53);
  return p;
}
function build(): Pos[] {
  const memo: Record<string, Vec3> = {};
  const out: Pos[] = [];
  T.forEach((t, s) => {
    const p: Pos = {};
    PT.forEach((q, i) => (p['Pt' + (i + 1)] = q));
    for (const [sg, k] of [[-1, 'a'], [1, 'b']] as [1 | -1, string][]) {
      const c = chain(sg, t, [0, 0, 0, 0, 40, 55, 65][s]);
      for (const id in c) p[id + k] = c[id];
    }
    const heavy: [string, string][] = [];
    for (const k of ['a', 'b']) heavy.push(['C1' + k, 'C2' + k], ['C2' + k, 'C3' + k], ['C3' + k, 'C4' + k]);
    if (s <= 3) heavy.push(['C1a', 'Cca'], ['C1b', 'Ccb']);
    if (s >= 5) heavy.push(['C1a', 'C1b']);
    const hs: Record<string, string[]> = {};
    for (const k of ['a', 'b']) {
      hs['C2' + k] = ['H2' + k + '1', 'H2' + k + '2'];
      hs['C3' + k] = ['H3' + k + '1', 'H3' + k + '2'];
      hs['C4' + k] = ['H4' + k + '1', 'H4' + k + '2', 'H4' + k + '3'];
      if (s !== 4) hs['C1' + k] = ['H1' + k + '1', 'H1' + k + '2'];
    }
    const o = addH(p, heavy, hs, memo);
    if (s === 4) {
      /* planar •CH2 radicals, SOMO pointing at the partner C1 */
      for (const [k, other] of [['a', 'b'], ['b', 'a']]) {
        const n0 = vnorm(vsub(p['C1' + other], p['C1' + k]));
        const u = vnorm(vsub(p['C2' + k], p['C1' + k]));
        const n = vnorm(vsub(n0, vmul(u, vdot(n0, u))));
        let [x, y] = ch2planar(p['C1' + k], p['C2' + k], n);
        const ref = out[3];
        const dd = (q: Vec3, r: Vec3) => Math.hypot(...vsub(vsub(q, p['C1' + k]), vsub(r, ref['C1' + k])));
        if (dd(x, ref['H1' + k + '1']) + dd(y, ref['H1' + k + '2']) > dd(y, ref['H1' + k + '1']) + dd(x, ref['H1' + k + '2'])) [x, y] = [y, x];
        o['H1' + k + '1'] = x;
        o['H1' + k + '2'] = y;
      }
    }
    out.push(o);
  });
  /* keep the C1 hydrogens continuous after the hand-placed frame */
  for (const s of [5, 6])
    for (const k of ['a', 'b']) {
      const o = out[s];
      const ref = out[s - 1];
      const dd = (q: Vec3, r: Vec3) => Math.hypot(...vsub(vsub(q, o['C1' + k]), vsub(r, ref['C1' + k])));
      const x = o['H1' + k + '1'];
      const y = o['H1' + k + '2'];
      if (dd(x, ref['H1' + k + '1']) + dd(y, ref['H1' + k + '2']) > dd(y, ref['H1' + k + '1']) + dd(x, ref['H1' + k + '2'])) {
        o['H1' + k + '1'] = y;
        o['H1' + k + '2'] = x;
      }
    }
  return out;
}

const F = build();
const ids = (k: string) => ({
  C: ['Cc' + k, 'C1' + k, 'C2' + k, 'C3' + k, 'C4' + k],
  O: ['Oa' + k, 'Ob' + k],
  H: ['H1' + k + '1', 'H1' + k + '2', 'H2' + k + '1', 'H2' + k + '2', 'H3' + k + '1', 'H3' + k + '2', 'H4' + k + '1', 'H4' + k + '2', 'H4' + k + '3'],
});
const atoms: AtomDef[] = [
  ...['Pt1', 'Pt2', 'Pt3', 'Pt4'].map((id) => ({ id, el: 'Pt' })),
  ...['a', 'b'].flatMap((k) => [...ids(k).C.map((id) => ({ id, el: 'C' })), ...ids(k).O.map((id) => ({ id, el: 'O' })), ...ids(k).H.map((id) => ({ id, el: 'H' }))]),
];
const bonds: BondDef[] = [
  { a: 'Pt1', b: 'Pt2', o: 1 }, { a: 'Pt2', b: 'Pt3', o: 1 }, { a: 'Pt3', b: 'Pt4', o: 1 },
  ...['a', 'b'].flatMap((k) => [
    { a: 'Cc' + k, b: 'Oa' + k, o: 1 }, { a: 'Cc' + k, b: 'Ob' + k, o: 2 }, { a: 'Cc' + k, b: 'C1' + k, o: 1 },
    { a: 'C1' + k, b: 'C2' + k, o: 1 }, { a: 'C2' + k, b: 'C3' + k, o: 1 }, { a: 'C3' + k, b: 'C4' + k, o: 1 },
    { a: 'C1' + k, b: 'H1' + k + '1', o: 1 }, { a: 'C1' + k, b: 'H1' + k + '2', o: 1 }, { a: 'C2' + k, b: 'H2' + k + '1', o: 1 }, { a: 'C2' + k, b: 'H2' + k + '2', o: 1 },
    { a: 'C3' + k, b: 'H3' + k + '1', o: 1 }, { a: 'C3' + k, b: 'H3' + k + '2', o: 1 }, { a: 'C4' + k, b: 'H4' + k + '1', o: 1 }, { a: 'C4' + k, b: 'H4' + k + '2', o: 1 }, { a: 'C4' + k, b: 'H4' + k + '3', o: 1 },
  ]),
  { a: 'C1a', b: 'C1b', o: 0 },
];
const lps: LpDef[] = ['a', 'b'].flatMap((k) => [
  { id: 'oa1' + k, atom: 'Oa' + k, away: 'Cc' + k, ang: 70.5, az: 0, ref: 'Ob' + k }, { id: 'oa2' + k, atom: 'Oa' + k, away: 'Cc' + k, ang: 70.5, az: 120, ref: 'Ob' + k },
  { id: 'oa3' + k, atom: 'Oa' + k, away: 'Cc' + k, ang: 70.5, az: 240, ref: 'Ob' + k },
  { id: 'or' + k, atom: 'Oa' + k, e: 1, away: 'Cc' + k, ang: 70.5, az: 240, ref: 'Ob' + k, on: 0 },
  { id: 'ob1' + k, atom: 'Ob' + k, away: 'Cc' + k, ang: 60, az: 0, ref: 'Oa' + k }, { id: 'ob2' + k, atom: 'Ob' + k, away: 'Cc' + k, ang: 60, az: 180, ref: 'Oa' + k },
  { id: 'cr' + k, atom: 'C1' + k, e: 1, toward: 'C1' + (k === 'a' ? 'b' : 'a'), on: 0 },
] as LpDef[]);
const B2 = (a: string, b: string) => [a, b] as [string, string];
const both = (f: (k: string) => string[]) => [...f('a'), ...f('b')];
const linO = (k: string) => ({ ['oa1' + k]: { away: 'Cc' + k, ang: 60, az: 90, ref: 'C1' + k }, ['oa2' + k]: { away: 'Cc' + k, ang: 60, az: 270, ref: 'C1' + k }, ['ob1' + k]: { away: 'Cc' + k, ang: 60, az: 0, ref: 'C1' + k }, ['ob2' + k]: { away: 'Cc' + k, ang: 60, az: 180, ref: 'C1' + k } });
const keyframes: Keyframe[] = [
  {
    title: '2 戊酸根 + 铂阳极', pos: F[0], q: { Oaa: '−', Oab: '−', Pt2: '+', Pt3: '+' }, exceptions: { Pt1: 'metal', Pt2: 'metal', Pt3: 'metal', Pt4: 'metal' }, arrows: both((k) => ['e' + k]), ep: 0,
    text: '电解浓的戊酸钠溶液，羧酸根在铂阳极上被氧化（图中阳极画成 4 个 Pt 原子，“+”只用于电子记账）。高电流密度、铂电极有利于 Kolbe 偶联。',
  },
  {
    title: '过渡态 TS1‡（单电子转移到阳极）', ts: true, pos: F[1], lp: { oa3a: 0.5, ora: 0.5, oa3b: 0.5, orb: 0.5 }, q: { Oaa: 'δ−', Oab: 'δ−', Pt2: 'δ+', Pt3: 'δ+' },
    exceptions: { Pt1: 'metal', Pt2: 'metal', Pt3: 'metal', Pt4: 'metal' }, arrows: both((k) => ['e' + k]), ep: 1 / 6,
    text: '每个羧酸根把一个电子交给阳极（鱼钩箭头表示单电子转移）。电极表面上吸附物种的细节存在争议。',
  },
  {
    title: '2 RCO₂•（酰氧自由基）', pos: F[2], lp: { oa3a: 0, ora: 1, oa3b: 0, orb: 1 }, radicals: ['Oaa', 'Oab'], exceptions: { Oaa: 'radical', Oab: 'radical', Pt1: 'metal', Pt2: 'metal', Pt3: 'metal', Pt4: 'metal' },
    arrows: both((k) => ['d1' + k, 'd2' + k, 'd3' + k]), ep: 2 / 6,
    text: '羧基自由基不稳定，迅速失去 CO₂。',
  },
  {
    title: '过渡态 TS2‡（脱羧）', ts: true, pos: F[3], bonds: { 'Cca-C1a': 0.5, 'Ccb-C1b': 0.5, 'Cca-Oaa': 1.5, 'Ccb-Oab': 1.5 }, lp: { ora: 0.5, orb: 0.5, cra: 0.5, crb: 0.5 },
    exceptions: { Pt1: 'metal', Pt2: 'metal', Pt3: 'metal', Pt4: 'metal' }, arrows: both((k) => ['d1' + k, 'd2' + k, 'd3' + k]), ep: 3 / 6, text: 'C–C 键均裂，O 的单电子与 C–C 键的一个电子形成新的 C=O π 键。',
  },
  {
    title: '2 丁基自由基 + 2 CO₂', pos: F[4], bonds: { 'Cca-C1a': 0, 'Ccb-C1b': 0, 'Cca-Oaa': 2, 'Ccb-Oab': 2 }, lp: { ora: 0, orb: 0, cra: 1, crb: 1 }, lpSpec: { ...linO('a'), ...linO('b') },
    radicals: ['C1a', 'C1b'], exceptions: { C1a: 'radical', C1b: 'radical', Pt1: 'metal', Pt2: 'metal', Pt3: 'metal', Pt4: 'metal' }, arrows: ['ca', 'cb'], orbs: ['couple'], ep: 4 / 6,
    text: '电极表面附近的自由基浓度很高，两个烷基自由基相遇偶联。',
    orb: '两个 SOMO 相互重叠（定性示意），两个单电子配对成新的 C–C σ 键；几乎没有能垒。',
  },
  {
    title: '过渡态 TS3‡（自由基偶联）', ts: true, pos: F[5], bonds: { 'C1a-C1b': 0.5 }, lp: { cra: 0.5, crb: 0.5 }, exceptions: { Pt1: 'metal', Pt2: 'metal', Pt3: 'metal', Pt4: 'metal' }, arrows: ['ca', 'cb'], orbs: ['couple'], ep: 5 / 6,
    text: '偶联与歧化（一个自由基夺取另一个的 β-H，生成烷烃 + 烯烃）相互竞争。',
  },
  {
    title: '辛烷 + 2 CO₂', pos: F[6], bonds: { 'C1a-C1b': 1 }, lp: { cra: 0, crb: 0 }, exceptions: { Pt1: 'metal', Pt2: 'metal', Pt3: 'metal', Pt4: 'metal' }, ep: 1,
    text: '总反应：2 C₄H₉CO₂⁻ → C₈H₁₈ + 2 CO₂ + 2 e⁻（阴极上同时放出 H₂）。',
  },
];
const rx: Reaction = {
  id: 'kolbe',
  module: 'radical',
  equation: '2 CH₃(CH₂)₃CO₂⁻ − 2 e⁻（Pt 阳极）→ CH₃(CH₂)₆CH₃ + 2 CO₂（Na⁺ 与阴极反应未画出）',
  netCharge: 0,
  atoms, bonds, lps, keyframes,
  view: { target: [0, 0.6, 0], dir: [0.2, 0.25, 0.95], dist: 20 },
  orbitals: [
    {
      id: 'couple',
      lobes: [
        { at: 'C1a', toward: 'C1b', len: 0.9, w: 0.52, ph: 1 }, { at: 'C1a', away: 'C1b', len: 0.6, w: 0.42, ph: -1 },
        { at: 'C1b', toward: 'C1a', len: 0.9, w: 0.52, ph: 1 }, { at: 'C1b', away: 'C1a', len: 0.6, w: 0.42, ph: -1 },
      ],
    },
  ],
  arrows: [
    ...['a', 'b'].flatMap((k) => [
      { id: 'e' + k, half: true, from: { lp: 'oa3' + k }, to: { atom: k === 'a' ? 'Pt2' : 'Pt3' }, bend: 0.4 },
      { id: 'd1' + k, half: true, from: { lp: 'or' + k }, to: { bond: B2('Cc' + k, 'Oa' + k) }, bend: 0.4 },
      { id: 'd2' + k, half: true, from: { bond: B2('Cc' + k, 'C1' + k) }, to: { bond: B2('Cc' + k, 'Oa' + k) }, bend: 0.5 },
      { id: 'd3' + k, half: true, from: { bond: B2('Cc' + k, 'C1' + k) }, to: { atom: 'C1' + k }, bend: 0.6 },
    ]),
    { id: 'ca', half: true, from: { lp: 'cra' }, to: { bond: B2('C1a', 'C1b') }, bend: 0.4 },
    { id: 'cb', half: true, from: { lp: 'crb' }, to: { bond: B2('C1a', 'C1b') }, bend: -0.4 },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.6, type: 'R', label: '2 RCO₂⁻（阳极）' },
      { id: 'TS1', x: 1 / 6, E: 0.76, type: 'TS', label: 'TS1‡（电子转移）' },
      { id: 'I1', x: 2 / 6, E: 0.5, type: 'I', label: '2 RCO₂•' },
      { id: 'TS2', x: 3 / 6, E: 0.55, type: 'TS', label: 'TS2‡（−CO₂）' },
      { id: 'I2', x: 4 / 6, E: 0.3, type: 'I', label: '2 R• + 2 CO₂' },
      { id: 'TS3', x: 5 / 6, E: 0.32, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.0, type: 'P', label: 'R–R + 2 CO₂' },
    ],
  },
  caveats: ['阳极画成 4 个 Pt 原子，Pt 上的“+”只用于电子记账；电极表面上的吸附与电子转移细节存在争议。', '两个羧酸根画成同时被氧化；能量高低为定性示意（第一步的能量取决于电极电位）。'],
  factors: [
    {
      id: 'cond', label: '电极与电流密度', def: 0,
      options: [
        { label: 'Pt 阳极、高电流密度（本例）', text: '表面自由基浓度高，二聚（Kolbe 偶联）为主。' },
        { label: '石墨阳极、低电流密度（Hofer–Moest）', dE: { TS3: 0.12, P: 0.08 }, text: '自由基进一步被氧化成碳正离子，与水生成醇或消除成烯烃，二聚产物减少。', jump: 'sn1' },
      ],
    },
    {
      id: 'mix', label: '混合 Kolbe 电解', def: 0,
      options: [
        { label: '单一羧酸（本例）', text: '得到对称的 R–R。' },
        { label: 'R¹CO₂⁻ + R²CO₂⁻', text: '得到 R¹–R¹、R¹–R²、R²–R² 的统计混合物；常用一种廉价羧酸过量，以提高交叉产物的比例。' },
      ],
    },
    {
      id: 'cmp', label: '相关：Barton 脱羧', def: 0,
      options: [
        { label: '电化学（Kolbe）', text: '自由基偶联。' },
        { label: 'Barton 脱羧', text: '在溶液中由链反应产生 R•，再被 H 供体或其他试剂捕获。', jump: 'barton-decarboxylation' },
      ],
    },
  ],
};
export default rx;
