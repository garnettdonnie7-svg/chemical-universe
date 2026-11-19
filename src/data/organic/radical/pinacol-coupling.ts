import type { AtomDef, BondDef, Keyframe, LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { fill2, vadd, vdot, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Pinacol coupling: 2 Me2C=O + Mg → Mg pinacolate (→ H3O+ → pinacol).
 * Frames: R, TS1 (1st electron Mg → acetone A), I1 (ketyl radical anion A, Mg⁺), TS2 (2nd electron → B),
 * I2 (two ketyls chelated by Mg²⁺), TS3 (radical–radical coupling), P (five-membered Mg chelate of the pinacolate).
 * Mg at the origin; the two acetones sit at ±x, their O toward Mg; the ketyl p orbitals point along x at each other.
 */
/* per frame: half-distance of the two carbonyl C (x), Mg–O (A, B), C–O (A, B), pyramidalisation of C (0 trigonal → 1 sp3) */
const T = [
  { hx: 1.75, moA: 2.45, moB: 2.45, coA: 1.22, coB: 1.22, pA: 0, pB: 0 , tw: 0 },
  { hx: 1.75, moA: 2.25, moB: 2.45, coA: 1.26, coB: 1.22, pA: 0.05, pB: 0 , tw: 0 },
  { hx: 1.72, moA: 2.05, moB: 2.45, coA: 1.32, coB: 1.22, pA: 0.1, pB: 0 , tw: 0 },
  { hx: 1.7, moA: 2.05, moB: 2.25, coA: 1.32, coB: 1.26, pA: 0.1, pB: 0.05 , tw: 0 },
  { hx: 1.65, moA: 2.02, moB: 2.02, coA: 1.32, coB: 1.32, pA: 0.1, pB: 0.1 , tw: 0 },
  { hx: 1.15, moA: 2.0, moB: 2.0, coA: 1.38, coB: 1.38, pA: 0.5, pB: 0.5, tw: 12 },
  { hx: 0.79, moA: 2.0, moB: 2.0, coA: 1.43, coB: 1.43, pA: 1, pB: 1, tw: 24 },
];
function build(): Pos[] {
  const memo: Record<string, Vec3> = {};
  const z: Vec3 = [0, 0, 1];
  return T.map((t) => {
    const p: Pos = { Mg: [0, 0, 0] };
    for (const [k, sg, mo, co, py] of [['a', -1, t.moA, t.coA, t.pA], ['b', 1, t.moB, t.coB, t.pB]] as [string, number, number, number, number][]) {
      /* carbonyl C on the ring line y = 2.85; O placed at distance mo from Mg and co from C */
      const C: Vec3 = [sg * t.hx, 2.85, 0];
      /* O: intersection of |O| = mo and |O − C| = co, on the Mg side */
      const d = Math.hypot(C[0], C[1]);
      const x = (mo * mo - co * co + d * d) / (2 * d);
      const h = Math.sqrt(Math.max(mo * mo - x * x, 0));
      const ex: Vec3 = [C[0] / d, C[1] / d, 0];
      const ey: Vec3 = [-ex[1] * sg, ex[0] * sg, 0];
      const O = vadd(vmul(ex, x), vmul(ey, -h));
      p['C' + k] = C;
      p['O' + k] = O;
      /* methyls: trigonal (in the plane of C–O and z) → tetrahedral (away from the partner C) */
      const uO = vnorm(vsub(O, C));
      const tri = [vnorm(vadd(vmul(uO, -0.5), vmul(z, 0.866))), vnorm(vadd(vmul(uO, -0.5), vmul(z, -0.866)))];
      const partner: Vec3 = [-sg * t.hx, 2.85, 0];
      const tet = fill2(C, O, partner);
      if (vdot(tet[0], z) < vdot(tet[1], z)) tet.reverse();
      const m1 = vnorm(vadd(vmul(tri[0], 1 - py), vmul(tet[0], py)));
      const m2 = vnorm(vadd(vmul(tri[1], 1 - py), vmul(tet[1], py)));
      p['M1' + k] = vfrom(C, m1, 1.51);
      p['M2' + k] = vfrom(C, m2, 1.51);
      /* as the C–C bond forms, each unit turns about the C···C axis (x) so that O–C–C–O becomes gauche and the
         methyls stagger */
      const tw = (sg * t.tw * Math.PI) / 180;
      const rx = (q: Vec3): Vec3 => {
        const r = vsub(q, C);
        return vadd(C, [r[0], r[1] * Math.cos(tw) - r[2] * Math.sin(tw), r[1] * Math.sin(tw) + r[2] * Math.cos(tw)]);
      };
      for (const id of ['O' + k, 'M1' + k, 'M2' + k]) p[id] = rx(p[id]);
    }
    return addH(p, [['Ca', 'M1a'], ['Ca', 'M2a'], ['Cb', 'M1b'], ['Cb', 'M2b']], { M1a: ['H1a1', 'H1a2', 'H1a3'], M2a: ['H2a1', 'H2a2', 'H2a3'], M1b: ['H1b1', 'H1b2', 'H1b3'], M2b: ['H2b1', 'H2b2', 'H2b3'] }, memo);
  });
}

const F = build();
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const atoms: AtomDef[] = [
  { id: 'Mg', el: 'Mg' },
  ...['a', 'b'].flatMap((k) => [{ id: 'C' + k, el: 'C' }, { id: 'O' + k, el: 'O' }, { id: 'M1' + k, el: 'C' }, { id: 'M2' + k, el: 'C' }, ...[1, 2].flatMap((i) => [1, 2, 3].map((j) => ({ id: 'H' + i + k + j, el: 'H' })))]),
];
const bonds: BondDef[] = [
  ...['a', 'b'].flatMap((k) => [
    { a: 'C' + k, b: 'O' + k, o: 2 }, { a: 'C' + k, b: 'M1' + k, o: 1 }, { a: 'C' + k, b: 'M2' + k, o: 1 },
    ...hb('M1' + k, ['H1' + k + '1', 'H1' + k + '2', 'H1' + k + '3']), ...hb('M2' + k, ['H2' + k + '1', 'H2' + k + '2', 'H2' + k + '3']),
  ]),
  { a: 'Ca', b: 'Cb', o: 0 },
];
const lps: LpDef[] = [
  { id: 'mg', atom: 'Mg', toward: 'Ca', e: 2 },
  { id: 'm1', atom: 'Mg', toward: 'Cb', e: 1, on: 0 },
  ...['a', 'b'].flatMap((k) => [
    { id: 'o1' + k, atom: 'O' + k, away: 'C' + k, ang: 60, az: 90, ref: 'Mg' }, { id: 'o2' + k, atom: 'O' + k, away: 'C' + k, ang: 60, az: 270, ref: 'Mg' },
    { id: 'o3' + k, atom: 'O' + k, toward: 'Mg', on: 0 },
    { id: 'r' + k, atom: 'C' + k, e: 1, toward: 'C' + (k === 'a' ? 'b' : 'a'), on: 0 },
  ] as LpDef[]),
];
const B2 = (a: string, b: string) => [a, b] as [string, string];
const keyframes: Keyframe[] = [
  {
    title: '2 丙酮 + Mg', pos: F[0], arrows: ['s1'], ep: 0,
    text: '镁（常用 Mg 汞齐，或 Mg / TiCl₄ 等低价金属）把电子一个一个地转移给羰基。这是单电子还原，与负氢还原（得到异丙醇）不同。',
  },
  { title: '过渡态 TS1‡（第一次单电子转移）', ts: true, pos: F[1], bonds: { 'Ca-Oa': 1.5 }, lp: { mg: 0.5, m1: 0.5, o3a: 0.5, ra: 0.5 }, q: { Mg: 'δ+', Oa: 'δ−' }, arrows: ['s1'], ep: 1 / 6, text: '电子进入 C=O 的 π*。' },
  {
    title: '羰自由基负离子（ketyl）+ Mg⁺', pos: F[2], bonds: { 'Ca-Oa': 1 }, lp: { mg: 0, m1: 1, o3a: 1, ra: 1 }, q: { Mg: '+', Oa: '−' }, radicals: ['Mg', 'Ca'], exceptions: { Ca: 'radical' }, arrows: ['s2'], orbs: ['ketyl'], ep: 2 / 6,
    text: '羰自由基负离子：负电荷在 O 上（与 Mg⁺ 配位），单电子主要在 C 上。',
    orb: '电子填入 C=O 的 π*：该轨道在 C 上的系数大，所以 C 带单电子（定性示意）。',
  },
  { title: '过渡态 TS2‡（第二次单电子转移）', ts: true, pos: F[3], bonds: { 'Cb-Ob': 1.5 }, lp: { m1: 0.5, o3b: 0.5, rb: 0.5 }, q: { Mg: '+', Oa: '−', Ob: 'δ−' }, radicals: [], arrows: ['s2'], ep: 3 / 6, text: 'Mg⁺ 把第二个电子交给另一分子丙酮。' },
  {
    title: '两个羰自由基负离子（Mg²⁺ 螯合）', pos: F[4], bonds: { 'Cb-Ob': 1 }, lp: { m1: 0, o3b: 1, rb: 1 }, q: { Mg: '2+', Oa: '−', Ob: '−' }, radicals: ['Ca', 'Cb'], exceptions: { Ca: 'radical', Cb: 'radical' }, arrows: ['c1', 'c2'], orbs: ['couple'], ep: 4 / 6,
    text: 'Mg²⁺ 同时与两个氧配位，把两个自由基中心拉到一起——这是偶联而非还原成醇的关键。',
    orb: '两个碳上的单电子轨道相互重叠（定性示意），配对成新的 C–C σ 键。',
  },
  { title: '过渡态 TS3‡（自由基偶联）', ts: true, pos: F[5], bonds: { 'Ca-Cb': 0.5 }, lp: { ra: 0.5, rb: 0.5 }, q: { Mg: '2+', Oa: '−', Ob: '−' }, radicals: [], arrows: ['c1', 'c2'], orbs: ['couple'], ep: 5 / 6, text: '两个自由基偶联，几乎没有能垒。' },
  {
    title: '频哪醇镁盐（五元螯合环）', pos: F[6], bonds: { 'Ca-Cb': 1 }, lp: { ra: 0, rb: 0 }, q: { Mg: '2+', Oa: '−', Ob: '−' }, ep: 1,
    text: '酸化后得到 2,3-二甲基丁-2,3-二醇（频哪醇）。频哪醇在酸中可进一步发生频哪醇重排生成频哪酮。',
  },
];
const rx: Reaction = {
  id: 'pinacol-coupling',
  module: 'radical',
  equation: '2 CH₃COCH₃ + Mg（Hg）→ 频哪醇镁盐 →（H₃O⁺）(CH₃)₂C(OH)C(OH)(CH₃)₂',
  netCharge: 0,
  atoms, bonds, lps, keyframes,
  view: { target: [0, 1.8, 0], dir: [0.2, 0.3, 0.93], dist: 15 },
  orbitals: [
    {
      id: 'ketyl',
      lobes: [
        { at: 'Ca', toward: 'Cb', len: 0.9, w: 0.52, ph: 1 }, { at: 'Ca', away: 'Cb', len: 0.7, w: 0.46, ph: -1 },
        { at: 'Oa', par: ['Ca', 'Cb'], len: 0.45, w: 0.32, ph: -1 }, { at: 'Oa', par: ['Cb', 'Ca'], len: 0.45, w: 0.32, ph: 1 },
      ],
      nodes: [{ between: ['Ca', 'Oa'], f: 0.45, r: 0.4 }],
    },
    {
      id: 'couple',
      lobes: [
        { at: 'Ca', toward: 'Cb', len: 0.9, w: 0.52, ph: 1 }, { at: 'Ca', away: 'Cb', len: 0.6, w: 0.42, ph: -1 },
        { at: 'Cb', toward: 'Ca', len: 0.9, w: 0.52, ph: 1 }, { at: 'Cb', away: 'Ca', len: 0.6, w: 0.42, ph: -1 },
      ],
    },
  ],
  arrows: [
    { id: 's1', half: true, from: { lp: 'mg' }, to: { bond: B2('Ca', 'Oa') }, bend: 0.4 },
    { id: 's2', half: true, from: { lp: 'm1' }, to: { bond: B2('Cb', 'Ob') }, bend: 0.4 },
    { id: 'c1', half: true, from: { lp: 'ra' }, to: { bond: B2('Ca', 'Cb') }, bend: 0.5 },
    { id: 'c2', half: true, from: { lp: 'rb' }, to: { bond: B2('Ca', 'Cb') }, bend: -0.5 },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.6, type: 'R', label: '2 丙酮 + Mg' },
      { id: 'TS1', x: 1 / 6, E: 0.72, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 2 / 6, E: 0.56, type: 'I', label: 'ketyl + Mg⁺' },
      { id: 'TS2', x: 3 / 6, E: 0.68, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 4 / 6, E: 0.48, type: 'I', label: '双 ketyl·Mg²⁺' },
      { id: 'TS3', x: 5 / 6, E: 0.5, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '频哪醇镁盐' },
    ],
  },
  caveats: ['Mg 汞齐画成一个 Mg 原子；溶剂与表面未画出。', '能量高低为定性示意；第一次电子转移的难易取决于金属。'],
  factors: [
    {
      id: 'metal', label: '还原剂（Reductant）', def: 0,
      options: [
        { label: 'Mg / Mg(Hg)（本例）', text: '二价金属把两个羰自由基拴在一起，有利于偶联。' },
        { label: 'Na / 质子溶剂', dE: { TS3: 0.12, P: 0.06 }, text: '一价金属无法螯合两个羰自由基；在质子溶剂中羰自由基被进一步还原、质子化，得到醇。', jump: 'dissolving-metal-alkyne' },
        { label: '低价钛（TiCl₄ / Zn，McMurry）', text: '先偶联成频哪醇钛盐，加热时脱氧得到烯烃（McMurry 偶联）。' },
      ],
    },
    {
      id: 'next', label: '后续反应', def: 0,
      options: [
        { label: '酸化得到频哪醇', text: '二醇。' },
        { label: '频哪醇重排', text: '酸催化下失水、甲基迁移，得到 3,3-二甲基-2-丁酮（频哪酮）。', jump: 'pinacol' },
      ],
    },
  ],
};
export default rx;
