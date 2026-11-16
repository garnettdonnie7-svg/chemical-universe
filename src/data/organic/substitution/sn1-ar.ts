import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { merge, tet3, vadd, vfrom, vnorm } from '../../../engine/geom.ts';
import { AR, XH2, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const C1 = AR.C1;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
const ring = AR.ring([2, 3, 4, 5, 6]);
const water = (O: Vec3, T: Vec3) => XH2(O, T, ['Ow', 'Hw1', 'Hw2'], 0.97);
const OwP = vfrom(C1, X, 1.45);
const t0 = tet3(X, Y, 0)[0];
const tx = tet3(t0, [0, 0, 1], 0);
const W2 = (O: Vec3): Pos => ({ Ox: O, Hx1: vfrom(O, tx[0], 0.97), Hx2: vfrom(O, tx[1], 0.97) });
const park = W2(vfrom(OwP, t0, 4.6));
const N2 = (Na: Vec3, d: Vec3): Pos => ({ Na, Nb: vfrom(Na, d, 1.1) });
const NgA = vadd(C1, [0.6, 2.6, -1.8]);
const NgB = vadd(C1, [-0.2, 4.0, -3.4]);
const dN = vnorm([0.3, 0.8, -0.5]);
const P: Pos[] = [
  merge(ring, { Na: vfrom(C1, X, 1.4), Nb: vfrom(C1, X, 2.5) }, water(vadd(C1, [3.4, -2.6, 1.4]), C1), park),
  merge(ring, { Na: vfrom(C1, X, 2.1), Nb: vfrom(C1, X, 3.2) }, water(vadd(C1, [3.3, -2.2, 1.2]), C1), park),
  merge(ring, N2(NgA, dN), water(vfrom(C1, X, 3.0), C1), park),
  merge(ring, N2(NgA, dN), water(vfrom(C1, X, 2.1), C1), park),
  merge(ring, N2(NgB, dN), water(OwP, C1), W2(vfrom(OwP, t0, 2.72))),
  merge(ring, N2(NgB, dN), water(OwP, C1), W2(vfrom(OwP, t0, 2.45)), { Hw1: vfrom(OwP, t0, 1.25) }),
  merge(ring, N2(NgB, dN), water(OwP, C1), W2(vfrom(OwP, t0, 3.9)), { Hw1: vfrom(OwP, t0, 2.93) }),
];

const rx: Reaction = {
  id: 'sn1-ar',
  module: 'substitution',
  netCharge: 1,
  equation: 'C₆H₅N₂⁺ + 2 H₂O →（稀 H₂SO₄，加热）C₆H₅OH + N₂ + H₃O⁺',
  view: { target: [1.8, 1.0, 0], dir: [0.2, 0.35, 1], dist: 19 },
  atoms: [...AR.atoms([2, 3, 4, 5, 6]), { id: 'Na', el: 'N' }, { id: 'Nb', el: 'N' }, { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' }, { id: 'Ox', el: 'O' }, { id: 'Hx1', el: 'H' }, { id: 'Hx2', el: 'H' }],
  bonds: [
    ...AR.bonds([2, 3, 4, 5, 6]),
    { a: 'C1', b: 'Na', o: 1 }, { a: 'Na', b: 'Nb', o: 3 }, { a: 'C1', b: 'Ow', o: 0 }, { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 },
    { a: 'Ox', b: 'Hx1', o: 1 }, { a: 'Ox', b: 'Hx2', o: 1 }, { a: 'Ox', b: 'Hw1', o: 0 },
  ],
  centers: AR.centers,
  lps: [
    { id: 'nA', atom: 'Na', away: 'Nb', ang: 0, on: 0 },
    { id: 'nB', atom: 'Nb', away: 'Na', ang: 0 },
    { id: 'wA', atom: 'Ow', toward: 'C1' },
    { id: 'wB', atom: 'Ow', opp: ['Hw1', 'Hw2', 'C1'] },
    { id: 'wC', atom: 'Ow', toward: 'Hw1', on: 0 },
    { id: 'xA', atom: 'Ox', toward: 'Hw1' },
    { id: 'xB', atom: 'Ox', opp: ['Hx1', 'Hx2', 'Hw1'] },
  ],
  orbitals: [
    {
      id: 'cn',
      lobes: [
        { at: 'C1', toward: 'Na', len: 0.55, w: 0.38, ph: 1 }, { at: 'C1', away: 'Na', len: 0.4, w: 0.3, ph: -1 },
        { at: 'Na', toward: 'C1', len: 0.6, w: 0.4, ph: -1 }, { at: 'Na', away: 'C1', len: 0.7, w: 0.45, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'Na'], f: 0.45, r: 0.55 }],
    },
    {
      id: 'ar',
      lobes: [
        { at: 'C1', away: 'C4', len: 1.25, w: 0.72, ph: 1 }, { at: 'C1', toward: 'C4', len: 0.4, w: 0.3, ph: -1 }, { at: 'Ow', toward: 'C1', len: 1.0, w: 0.58, ph: 1 },
        ...[1, 2, 3, 4, 5, 6].flatMap((k) => pz('C' + k, 1, 0.7, 0.46)),
      ],
    },
  ],
  arrows: [
    { id: 'z1', from: { bond: ['C1', 'Na'] }, to: { atom: 'Na' }, side: [0, 1, 0], bend: 0.5 },
    { id: 'z2', from: { lp: 'wA' }, to: { atom: 'C1' }, side: [0, 1, 0] },
    { id: 'z3', from: { lp: 'xA' }, to: { atom: 'Hw1' } },
    { id: 'z4', from: { bond: ['Ow', 'Hw1'] }, to: { atom: 'Ow' }, bend: 0.4 },
  ],
  keyframes: [
    {
      title: '芳基重氮盐（Arenediazonium）', pos: P[0], q: { Na: '+' }, arrows: ['z1'], orbs: ['cn'], ep: 0,
      text: '苯重氮盐 Ph–N⁺≡N 在稀硫酸中加热。N₂ 是极好的离去基团（生成稳定的气体分子，熵和焓都有利）。',
      orb: 'C–N 键的 σ* 轨道（C 与 N 之间有节面）；加热时 C–N 键异裂，成键电子对留给 N₂。',
    },
    {
      title: '失去 N₂（TS1‡，决速步）', ts: true, pos: P[1], bonds: { 'C1-Na': 0.5 }, lp: { nA: 0.4 }, q: { C1: 'δ+', Na: 'δ+' }, arrows: ['z1'], orbs: ['cn'], ep: 0.22,
      text: 'C–N 键断裂，生成芳基正离子和 N₂。这一步是单分子的，速率 = k[ArN₂⁺]。',
    },
    {
      title: '芳基正离子（Aryl cation）', pos: P[2], bonds: { 'C1-Na': 0 }, lp: { nA: 1 }, q: { C1: '+' }, arrows: ['z2'], orbs: ['ar'], exceptions: { C1: 'carbocation' }, ep: 0.4,
      text: '苯基正离子极不稳定、极活泼，几乎立即被周围的水分子捕获。',
      orb: '芳基正离子的空轨道是环平面内指向环外的 sp² 轨道（蓝色大叶），与芳香 π 体系（上下的 p 轨道）正交，所以正电荷得不到共振离域。这也是芳基卤代物不走 SN1 的原因：只有 N₂ 这样极好的离去基团才能生成芳基正离子。水的孤对电子在环平面内从外侧进攻这个空轨道。',
    },
    {
      title: '水进攻（TS2‡）', ts: true, pos: P[3], bonds: { 'C1-Ow': 0.5 }, lp: { wA: 0.4 }, q: { C1: 'δ+', Ow: 'δ+' }, arrows: ['z2'], orbs: ['ar'], ep: 0.5,
      text: '水的氧在环平面内进攻 C1。',
    },
    {
      title: '质子化的苯酚（Oxonium ion）', pos: P[4], bonds: { 'C1-Ow': 1 }, lp: { wA: 0 }, q: { Ow: '+' }, arrows: ['z3', 'z4'], ep: 0.64,
      text: '另一分子水夺取 O 上的质子。',
    },
    {
      title: '质子转移（TS3‡）', ts: true, pos: P[5], bonds: { 'Ow-Hw1': 0.5, 'Ox-Hw1': 0.5 }, lp: { xA: 0.4, wC: 0.4 }, q: { Ow: 'δ+', Ox: 'δ+' }, arrows: ['z3', 'z4'], ep: 0.76,
      text: '质子转移给溶剂水。',
    },
    {
      title: '产物（Products）', pos: P[6], bonds: { 'Ow-Hw1': 0, 'Ox-Hw1': 1 }, lp: { xA: 0, wC: 1 }, q: { Ox: '+' }, ep: 1,
      text: '得到苯酚、N₂ 和 H₃O⁺。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.3, type: 'R', label: 'ArN₂⁺' },
      { id: 'TS1', x: 0.22, E: 0.86, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.4, E: 0.72, type: 'I', label: 'Ar⁺' },
      { id: 'TS2', x: 0.5, E: 0.75, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.64, E: 0.25, type: 'I', label: 'ArOH₂⁺' },
      { id: 'TS3', x: 0.76, E: 0.32, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.05, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 't', label: '温度（Temperature）', def: 0,
      options: [
        { label: '加热（本例）', text: '在稀硫酸中加热，重氮盐失去 N₂ 生成芳基正离子，被水捕获得到苯酚。' },
        { label: '0–5 °C', dE: { TS1: 0.15 }, text: '低温下芳基重氮盐在溶液中相对稳定，可用于偶联反应或 Sandmeyer 反应。' },
      ],
    },
    {
      id: 'nu', label: '抗衡离子（Counter-ion）', def: 0,
      options: [
        { label: 'HSO₄⁻（本例）', text: 'HSO₄⁻ 亲核性很弱，芳基正离子主要被大量的水捕获。' },
        { label: 'Cl⁻', dE: { TS2: -0.02 }, text: '芳基正离子极活泼、选择性很低，周围的 Cl⁻ 也会参与，生成副产物 ArCl；所以制备苯酚时用硫酸而不用盐酸。' },
      ],
    },
    {
      id: 'cu', label: '铜盐（Copper salt）', def: 0,
      options: [
        { label: '无（本例）', text: '没有铜盐时，重氮盐经异裂（SN1(Ar)）分解。' },
        { label: 'CuCl', text: '加入 Cu(I) 后，反应改走单电子转移的自由基路径，得到 ArCl（Sandmeyer 反应）；图中 SN1(Ar) 路径本身的能垒不变。', jump: 'sandmeyer' },
      ],
    },
  ],
  caveats: [
    '游离芳基正离子是否参与存在争议：多数教材按 SN1(Ar) 写；也有研究认为在某些溶剂中溶剂分子与 C–N 断裂部分协同（预缔合），待核实。',
    '在某些溶剂或有还原剂时，重氮盐也可能均裂分解（经芳基自由基）。',
    '苯基正离子的基态是单线态（空 sp² 轨道），图中按单线态绘制。',
  ],
};
export default rx;
