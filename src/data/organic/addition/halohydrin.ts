import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { tet3, vadd, vfrom, vlerp, vnorm, vsub } from '../../../engine/geom.ts';
import { alkenePair, lp3, lp3Spec, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const X: Vec3 = [1, 0, 0];
const Z: Vec3 = [0, 0, 1];

/** propene: C1 (=CH2, left) = C2 (origin), methyl C3 on the front slot of C2; f1 / f2 = face of the group added */
function skel(L: number, m1: number, f1: number, m2: number, f2: number) {
  const g = alkenePair(L, m1, f1, m2, f2);
  const p: Pos = { C1: g.Ca, C2: g.Cb };
  p.H1a = vfrom(g.Ca, g.a1, 1.09);
  p.H1b = vfrom(g.Ca, g.a2, 1.09);
  p.H2 = vfrom(g.Cb, g.b1, 1.09);
  p.C3 = vfrom(g.Cb, g.b2, 1.5);
  tet3(g.b2, Y, 0).forEach((d, k) => (p['H3' + 'abc'[k]] = vfrom(p.C3, d, 1.09)));
  return { p, g };
}

const s0 = skel(1.34, 0, 1, 0, 1);
const s1 = skel(1.4, 0.3, 1, 0.3, 1);
const s2 = skel(1.47, 0.65, 1, 0.5, 1);
const s3 = skel(1.5, 0.9, 1, 0, -1);
const s4 = skel(1.52, 1, 1, 1, -1);
const mid = (s: { p: Pos }) => vlerp(s.p.C1, s.p.C2, 0.5);
/* unsymmetrical bromonium ion: C1–Br 1.95, C2–Br 2.15 (C2 carries more of the positive charge) */
const BaI: Vec3 = [-1.014, 1.896, 0];
/* water (Ow, Hw1, Hw2) below C2; Hw1 is the proton later passed to the second water Ox */
const water = (O: Vec3, T: Vec3): Pos => {
  const t = tet3(vnorm(vsub(O, T)), X, 0);
  return { Ow: O, Hw1: vfrom(O, t[0], 0.97), Hw2: vfrom(O, t[1], 0.97) };
};
const OwP = vfrom(s4.p.C2, s4.g.bX, 1.48);
const tO = tet3(s4.g.bX, X, 0);
const t0 = tO[0];
const tx = tet3(t0, Z, 0);
const W2 = (O: Vec3): Pos => ({ Ox: O, Hx1: vfrom(O, tx[0], 0.97), Hx2: vfrom(O, tx[1], 0.97) });
const park = W2(vfrom(OwP, t0, 4.6));
const oxonium: Pos = { Ow: OwP, Hw1: vfrom(OwP, t0, 0.98), Hw2: vfrom(OwP, tO[1], 0.98) };
const W0 = vadd(s0.p.C2, [0.35, -3.3, 0.2]);
const BaP = vfrom(s4.p.C1, s4.g.aX, 1.96);
const BbFar: Vec3 = [-3.8, 5.4, 1.4];
const P: Pos[] = [
  { ...s0.p, Ba: vadd(mid(s0), [0, 3.0, 0.2]), Bb: vadd(mid(s0), [0, 5.28, 0.2]), ...water(W0, s0.p.C2), ...park },
  { ...s1.p, Ba: vadd(mid(s1), [0, 2.35, 0]), Bb: vadd(mid(s1), [0, 5.1, 0]), ...water(W0, s1.p.C2), ...park },
  { ...s2.p, Ba: BaI, Bb: [-2.8, 4.9, 0.9], ...water(vadd(s2.p.C2, [0.3, -3.0, 0.1]), s2.p.C2), ...park },
  { ...s3.p, Ba: vfrom(s3.p.C1, vnorm(vsub(BaP, s4.p.C1)), 1.97), Bb: BbFar, ...water(vfrom(s3.p.C2, s3.g.bX, 2.05), s3.p.C2), ...park },
  { ...s4.p, Ba: BaP, Bb: BbFar, ...oxonium, ...W2(vfrom(OwP, t0, 2.72)) },
  { ...s4.p, Ba: BaP, Bb: BbFar, ...oxonium, ...W2(vfrom(OwP, t0, 2.45)), Hw1: vfrom(OwP, t0, 1.25) },
  { ...s4.p, Ba: BaP, Bb: BbFar, ...oxonium, ...W2(vfrom(OwP, t0, 3.9)), Hw1: vfrom(OwP, t0, 2.93) },
];
const BRONIUM = { BaL2: { tet: ['C1', 'C2'] as [string, string], k: 0 as const }, BaL3: { tet: ['C1', 'C2'] as [string, string], k: 1 as const } };
const BB_FREE = { BbL4: { dir: [0.6, -0.8, 0] as Vec3 }, ...lp3Spec('Bb', 'C2', [1, 0, 0]) };
const OW = { owB: { opp: ['Hw1', 'Hw2', 'C2'] } };

const rx: Reaction = {
  id: 'halohydrin',
  module: 'addition',
  netCharge: 0,
  equation: 'CH₃CH=CH₂ + Br₂ + 2 H₂O → CH₃CH(OH)CH₂Br（1-溴-2-丙醇）+ H₃O⁺ + Br⁻',
  view: { target: [-0.7, 0.5, 0], dir: [-0.45, 0.4, 1], dist: 17 },
  atoms: [
    { id: 'C1', el: 'C' }, { id: 'C2', el: 'C' }, { id: 'C3', el: 'C' },
    ...['H1a', 'H1b', 'H2', 'H3a', 'H3b', 'H3c'].map((id) => ({ id, el: 'H' })),
    { id: 'Ba', el: 'Br' }, { id: 'Bb', el: 'Br' },
    { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' },
    { id: 'Ox', el: 'O' }, { id: 'Hx1', el: 'H' }, { id: 'Hx2', el: 'H' },
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2, ref: 'C3' }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
    { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 }, { a: 'C3', b: 'H3c', o: 1 },
    { a: 'Ba', b: 'Bb', o: 1 }, { a: 'C1', b: 'Ba', o: 0 }, { a: 'C2', b: 'Ba', o: 0 },
    { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'C2', b: 'Ow', o: 0 },
    { a: 'Ox', b: 'Hx1', o: 1 }, { a: 'Ox', b: 'Hx2', o: 1 }, { a: 'Ox', b: 'Hw1', o: 0 },
  ],
  lps: [
    ...lp3('Ba', 'Bb', [-1, 0, 0]), ...lp3('Bb', 'Ba', [1, 0, 0]), { id: 'BbL4', atom: 'Bb', toward: 'Ba', on: 0 },
    { id: 'owA', atom: 'Ow', toward: 'C2' }, { id: 'owB', atom: 'Ow', opp: ['Hw1', 'Hw2', 'C2'] }, { id: 'owH', atom: 'Ow', toward: 'Hw1', on: 0 },
    { id: 'oxA', atom: 'Ox', toward: 'Hw1' }, { id: 'oxB', atom: 'Ox', opp: ['Hx1', 'Hx2', 'Hw1'] },
  ],
  orbitals: [
    { id: 'pi', lobes: [...pz('C1', 1, 0.95, 0.62), ...pz('C2', 1, 0.95, 0.62)] },
    {
      id: 'sBr',
      lobes: [{ at: 'Ba', away: 'Bb', len: 1.0, w: 0.62, ph: 1 }, { at: 'Bb', away: 'Ba', len: 0.9, w: 0.6, ph: -1 }],
      nodes: [{ between: ['Ba', 'Bb'], f: 0.5, r: 0.9 }],
    },
    {
      id: 'sCBr',
      lobes: [
        { at: 'C2', away: 'Ba', len: 1.15, w: 0.68, ph: 1 }, { at: 'C1', away: 'Ba', len: 0.7, w: 0.45, ph: 1 }, { at: 'Ba', toward: 'C2', len: 0.7, w: 0.5, ph: -1 },
        { at: 'Ow', toward: 'C2', len: 0.95, w: 0.56, ph: 1 },
      ],
    },
  ],
  arrows: [
    { id: 'b1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C2', 'Ba'] }, side: [1, 0, 0], bend: 0.4 },
    { id: 'b2', from: { bond: ['Ba', 'Bb'] }, to: { atom: 'Bb' }, side: [1, 0, 0], bend: 0.5 },
    { id: 'b3', from: { lp: 'BaL1' }, to: { atom: 'C1' }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'w1', from: { lp: 'owA' }, to: { atom: 'C2' }, side: [1, 0, 0] },
    { id: 'w2', from: { bond: ['C2', 'Ba'] }, to: { atom: 'Ba' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'd1', from: { lp: 'oxA' }, to: { atom: 'Hw1' }, side: [0, -1, 0] },
    { id: 'd2', from: { bond: ['Ow', 'Hw1'] }, to: { atom: 'Ow' }, side: [0, -1, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], arrows: ['b1', 'b2', 'b3'], orbs: ['pi', 'sBr'], ep: 0,
      text: '丙烯在溴水中。第一步与溴加成相同：π 电子进攻 Br₂，生成溴鎓离子。水分子在烯烃下方待命。',
      orb: 'π 键（HOMO）与 σ*(Br–Br)（LUMO）沿 Br–Br 轴同相重叠。',
    },
    {
      title: '过渡态 1（TS1‡，决速步）', ts: true, pos: P[1], bonds: { 'C1-C2': 1.5, 'C1-Ba': 0.4, 'C2-Ba': 0.4, 'Ba-Bb': 0.5 }, lp: { BaL1: 0.5, BbL4: 0.5 }, q: { Ba: 'δ+', Bb: 'δ−' }, arrows: ['b1', 'b2', 'b3'], orbs: ['pi', 'sBr'], ep: 0.2,
      text: 'Br–Br 键异裂，Br 与两个碳同时成键。',
    },
    {
      title: '不对称的溴鎓离子（Unsymmetrical bromonium）', pos: P[2], bonds: { 'C1-C2': 1, 'C1-Ba': 1, 'C2-Ba': 1, 'Ba-Bb': 0 }, lp: { BaL1: 0, BbL4: 1 }, lpSpec: { ...BRONIUM, ...BB_FREE }, q: { Ba: '+', Bb: '−', C2: 'δ+' },
      orbs: ['sCBr'], arrows: ['w1', 'w2'], ep: 0.36,
      text: '溴鎓离子不对称：C2（仲碳）分到更多正电荷，C2–Br 键更长、更弱（图中 C2–Br 比 C1–Br 长）。水的浓度远大于 Br⁻，所以由水来开环。',
      orb: '开环轨道 σ*(C–Br⁺) 在 C2 上的系数更大（键更弱、正电荷更多），水的孤对电子从背面对准 C2 的大叶。',
    },
    {
      title: '过渡态 2（TS2‡，水从背面进攻 C2）', ts: true, pos: P[3], bonds: { 'C2-Ba': 0.5, 'C2-Ow': 0.5 }, lp: { BaL1: 0.5, owA: 0.5 }, lpSpec: { ...BRONIUM, ...BB_FREE, ...OW, BaL1: { toward: 'C2' } }, q: { C2: 'δ+', Ow: 'δ+', Bb: '−' },
      orbs: ['sCBr'], arrows: ['w1', 'w2'], ep: 0.5,
      text: '过渡态“松散”，类似 SN1：C2–Br 键断得多、C2–O 键成得少，正电荷主要在 C2 上。所以虽然 C2 位阻更大，进攻仍发生在取代较多的碳上（与 SN2 的选择性相反）。',
      orb: '水的孤对电子（HOMO）与 σ*(C2–Br⁺) 在 C2 背面的大叶同相重叠，C2 构型翻转。',
    },
    {
      title: '质子化的溴醇（Oxonium ion）', pos: P[4], bonds: { 'C2-Ba': 0, 'C2-Ow': 1 }, lp: { BaL1: 1, owA: 0 }, lpSpec: { ...lp3Spec('Ba', 'C1', [-1, 0, 0]), ...BB_FREE, ...OW }, q: { Ow: '+', Bb: '−' }, arrows: ['d1', 'd2'], ep: 0.64,
      text: 'OH₂⁺ 在 C2 的下面，Br 在 C1 的上面：两者反式（anti）加成。另一分子水夺取 O 上的质子。',
    },
    {
      title: '过渡态 3（TS3‡，质子转移）', ts: true, pos: P[5], bonds: { 'Ow-Hw1': 0.5, 'Ox-Hw1': 0.5 }, lp: { oxA: 0.5, owH: 0.5 }, lpSpec: { ...lp3Spec('Ba', 'C1', [-1, 0, 0]), ...BB_FREE, ...OW }, q: { Ow: 'δ+', Ox: 'δ+', Bb: '−' }, arrows: ['d1', 'd2'], ep: 0.78,
      text: '质子转移给溶剂水。',
    },
    {
      title: '产物（Products）', pos: P[6], bonds: { 'Ow-Hw1': 0, 'Ox-Hw1': 1 }, lp: { oxA: 0, owH: 1 }, lpSpec: { ...lp3Spec('Ba', 'C1', [-1, 0, 0]), ...BB_FREE, owB: { tet: ['C2', 'Hw2'], k: 0 }, owH: { tet: ['C2', 'Hw2'], k: 1 } }, q: { Ox: '+', Bb: '−' }, ep: 1,
      text: '得到 1-溴-2-丙醇：Br 在取代较少的碳上，OH 在取代较多的碳上（“Markovnikov 方向”）。水可以进攻溴鎓离子的任一对映面，C2 为手性中心，产物外消旋。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.3, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.2, E: 0.8, type: 'TS', label: 'TS1‡（决速）' },
      { id: 'I1', x: 0.36, E: 0.5, type: 'I', label: '溴鎓离子' },
      { id: 'TS2', x: 0.5, E: 0.6, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.64, E: 0.32, type: 'I', label: '氧鎓离子' },
      { id: 'TS3', x: 0.78, E: 0.38, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '溴醇' },
    ],
  },
  factors: [
    {
      id: 'site', label: '水进攻的碳（Site of attack）', def: 0,
      options: [
        { label: 'C2（取代较多，本例）', text: '主产物 1-溴-2-丙醇。' },
        { label: 'C1（取代较少）', dE: { TS2: 0.1 }, text: '进攻 C1 需要在正电荷较少的碳上断开较强的 C–Br 键，过渡态更高（示意），只得到少量 2-溴-1-丙醇。' },
      ],
    },
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '丙烯（本例）', text: '一个甲基使溴鎓离子不对称，区域选择性较好。' },
        { label: '2-甲基丙烯', dE: { TS1: -0.08, I1: -0.06, TS2: -0.04 }, text: '叔碳一端带更多正电荷，溴鎓离子更不对称，几乎只得到 1-溴-2-甲基-2-丙醇。' },
        { label: '苯乙烯', dE: { TS1: -0.06, I1: -0.08, TS2: -0.06 }, text: '苄位碳正电荷被苯环离域，溴鎓离子更接近开放的苄基正离子：区域选择性很高（OH 在苄位），但反式选择性可能下降。' },
      ],
    },
    {
      id: 'nuc', label: '溶剂 / 亲核试剂（Solvent）', def: 0,
      options: [
        { label: 'H₂O（本例）', text: '水大量过量，与 Br⁻ 竞争开环时占优，得到溴醇。' },
        { label: 'CH₃OH', dE: { I2: 0.02 }, text: '甲醇开环，得到 1-溴-2-甲氧基丙烷（同样的区域和立体选择性）。' },
        { label: 'CCl₄（无水）', text: '只有 Br⁻ 开环，得到 1,2-二溴丙烷。', jump: 'halogen-addition' },
      ],
    },
    {
      id: 'reag', label: '溴源（Bromine source）', def: 0,
      options: [
        { label: 'Br₂ / H₂O（本例）', text: 'Br₂ 浓度较高时，Br⁻ 开环生成的二溴化物是主要副产物。' },
        { label: 'NBS / DMSO–H₂O', dE: { TS1: 0.04 }, text: 'NBS 持续提供低浓度的“Br⁺”，Br⁻ 浓度也低，溴醇选择性更高。' },
      ],
    },
  ],
  caveats: [
    '溴鎓离子的不对称程度、以及开环过渡态中 C–Br 断裂与 C–O 形成的先后程度，图中只作定性示意。',
    '1-溴-2-丙醇在碱中可发生分子内 SN2（O⁻ 从背面进攻 C–Br）生成环氧丙烷，这要求 O 与 Br 反式共平面。',
  ],
};
export default rx;
