import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { fill2, tet3, vadd, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
const BR_FREE = { BrL1: { away: 'Ag', ang: 70.5, az: 0 }, BrL2: { away: 'Ag', ang: 70.5, az: 120 }, BrL4: { away: 'Ag', ang: 70.5, az: 240 } };

type Pos = Record<string, Vec3>;
const Z: Vec3 = [0, 0, 1];
/*
 * Neopentyl bromide: quaternary C2 at the origin, C1 (CH2Br) along −x. The migrating methyl C3 points down from C2,
 * anti-periplanar to C1–Br (Br points up-left from C1). C4 / C5 are the other two methyls.
 */
const tq = (deg: number): Vec3 => [1 / 3, 0.943 * Math.cos((deg * Math.PI) / 180), 0.943 * Math.sin((deg * Math.PI) / 180)];
const dC3 = tq(180); // (1/3, −0.943, 0): down, anti to C1–Br
const dC4 = tq(60);
const dC5 = tq(300);
const dBr = vnorm([-0.33, 0.943, 0]);
const C1R: Vec3 = [-1.53, 0, 0];
const methylH = (C: Vec3, d: Vec3, pre: string, roll = 60): Pos => {
  const o: Pos = {};
  tet3(d, Z, roll).forEach((h, k) => (o[pre + (k + 1)] = vfrom(C, h, 1.09)));
  return o;
};
/** t = migration progress (0: C3 on C2, 1: C3 on C1); s = pyramidalisation of C2's C4 / C5 (+1 up, 0 planar cation, −1 down, OH on top) */
function skel(t: number, s: number): Pos {
  const C1: Vec3 = [-1.53 + 0.05 * t, 0, 0];
  const p: Pos = { C2: [0, 0, 0], C1 };
  const C3a = vfrom([0, 0, 0], dC3, 1.53);
  const C3b = vfrom(C1, vnorm([-0.33, -0.943, 0]), 1.53);
  const bridge = vadd(vlerp(C1, [0, 0, 0], 0.5), [0, -1.55, 0]);
  p.C3 = t <= 0.5 ? vlerp(C3a, bridge, t * 2) : vlerp(bridge, C3b, (t - 0.5) * 2);
  const fl = (d: Vec3) => vnorm([(1 / 3) * Math.abs(s) + 0.5 * (1 - Math.abs(s)), 0.47 * s, Math.sign(d[2]) * (0.82 * Math.abs(s) + 0.866 * (1 - Math.abs(s)))]);
  p.C4 = vfrom([0, 0, 0], fl(dC4), 1.53);
  p.C5 = vfrom([0, 0, 0], fl(dC5), 1.53);
  Object.assign(p, methylH(p.C4, fl(dC4), 'H4'), methylH(p.C5, fl(dC5), 'H5'));
  const d3 = vnorm(vsub(p.C3, vlerp(C1, [0, 0, 0], 1 - t)));
  Object.assign(p, methylH(p.C3, d3, 'H3', 0));
  const [ha, hb] = fill2(C1, [0, 0, 0], vfrom(C1, t < 0.5 ? dBr : vnorm([-0.33, -0.943, 0]), 1.5));
  /* C1 hydrogens: away from Br at the start, away from C3 at the end */
  const [ha0, hb0] = fill2(C1, [0, 0, 0], vfrom(C1, dBr, 1.5));
  const [ha1, hb1] = fill2(C1, [0, 0, 0], vfrom(C1, vnorm([-0.33, -0.943, 0]), 1.5));
  void ha;
  void hb;
  p.H1a = vfrom(C1, vnorm(vlerp(ha0[2] > hb0[2] ? ha0 : hb0, ha1[2] > hb1[2] ? ha1 : hb1, t)), 1.09);
  p.H1b = vfrom(C1, vnorm(vlerp(ha0[2] > hb0[2] ? hb0 : ha0, ha1[2] > hb1[2] ? hb1 : ha1, t)), 1.09);
  return p;
}
const water = (O: Vec3, toward: Vec3, ids: [string, string, string]): Pos => {
  const t = tet3(vnorm(vsub(O, toward)), Z, 0);
  return { [ids[0]]: O, [ids[1]]: vfrom(O, t[0], 0.97), [ids[2]]: vfrom(O, t[1], 0.97) };
};
const C2u: Vec3 = [0.05, 1, 0];
const OwP = vfrom([0, 0, 0], vnorm(C2u), 1.48);
const tO = tet3(vnorm(C2u), Z, 0);
const OxPark = vfrom(OwP, tO[0], 4.4);
const brAg = (d: number): Pos => {
  const Br = vfrom(C1R, dBr, d);
  return { Br, Ag: vfrom(Br, vnorm([-0.4, 0.92, 0]), 2.5) };
};
const F: Pos[] = [
  { ...skel(0, 1), ...brAg(1.97), ...water([0.3, 3.6, 0.4], [0, 0, 0], ['Ow', 'Hw1', 'Hw2']), ...water(OxPark, OwP, ['Ox', 'Hx1', 'Hx2']) },
  { ...skel(0.5, 0.5), ...brAg(2.55), ...water([0.3, 3.6, 0.4], [0, 0, 0], ['Ow', 'Hw1', 'Hw2']), ...water(OxPark, OwP, ['Ox', 'Hx1', 'Hx2']) },
  { ...skel(1, 0), ...brAg(3.7), ...water([0.2, 3.1, 0.3], [0, 0, 0], ['Ow', 'Hw1', 'Hw2']), ...water(OxPark, OwP, ['Ox', 'Hx1', 'Hx2']) },
  { ...skel(1, -0.45), ...brAg(3.9), ...water(vfrom([0, 0, 0], vnorm(C2u), 2.05), [0, 0, 0], ['Ow', 'Hw1', 'Hw2']), ...water(OxPark, OwP, ['Ox', 'Hx1', 'Hx2']) },
];
const oxon: Pos = { Ow: OwP, Hw1: vfrom(OwP, tO[0], 0.98), Hw2: vfrom(OwP, tO[1], 0.98) };
const W2 = (d: number): Pos => water(vfrom(OwP, tO[0], d), OwP, ['Ox', 'Hx1', 'Hx2']);
F.push({ ...skel(1, -1), ...brAg(4.0), ...oxon, ...W2(2.72) });
F.push({ ...skel(1, -1), ...brAg(4.0), ...oxon, ...W2(2.45), Hw1: vfrom(OwP, tO[0], 1.25) });
F.push({ ...skel(1, -1), ...brAg(4.0), ...oxon, ...W2(3.9), Hw1: vfrom(OwP, tO[0], 2.93) });
/* in the product the tert-pentyl C2 is tetrahedral again (flat = 0 bends C4 / C5 back down) */
void vmul;

const OW = { owB: { opp: ['Hw1', 'Hw2', 'C2'] } };
const rx: Reaction = {
  id: 'wagner-meerwein',
  module: 'rearrangement',
  netCharge: 1,
  equation: '(CH₃)₃CCH₂Br + Ag⁺ + 2 H₂O → (CH₃)₂C(OH)CH₂CH₃ + AgBr + H₃O⁺',
  view: { target: [-0.6, 0.6, 0], dir: [0.3, 0.3, 1], dist: 18 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5'].map((id) => ({ id, el: 'C' })), ...['H1a', 'H1b', 'H31', 'H32', 'H33', 'H41', 'H42', 'H43', 'H51', 'H52', 'H53'].map((id) => ({ id, el: 'H' })),
    { id: 'Br', el: 'Br' }, { id: 'Ag', el: 'Ag' }, { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' }, { id: 'Ox', el: 'O' }, { id: 'Hx1', el: 'H' }, { id: 'Hx2', el: 'H' },
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C2', b: 'C4', o: 1 }, { a: 'C2', b: 'C5', o: 1 }, { a: 'C1', b: 'Br', o: 1 }, { a: 'C1', b: 'C3', o: 0 },
    { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, ...[1, 2, 3].flatMap((k) => ['C3', 'C4', 'C5'].map((C) => ({ a: C, b: 'H' + C[1] + k, o: 1 }))),
    { a: 'Br', b: 'Ag', o: 1, dative: 'Br' }, { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'C2', b: 'Ow', o: 0 }, { a: 'Ox', b: 'Hx1', o: 1 }, { a: 'Ox', b: 'Hx2', o: 1 }, { a: 'Ox', b: 'Hw1', o: 0 },
  ],
  lps: [
    { id: 'BrL1', atom: 'Br', away: 'C1', ang: 70.5, az: 120, hint: [0, 0, 1] }, { id: 'BrL2', atom: 'Br', away: 'C1', ang: 70.5, az: 240, hint: [0, 0, 1] }, { id: 'BrL4', atom: 'Br', toward: 'C1', on: 0 },
    { id: 'owA', atom: 'Ow', toward: 'C2' }, { id: 'owB', atom: 'Ow', opp: ['Hw1', 'Hw2', 'C2'] }, { id: 'owH', atom: 'Ow', toward: 'Hw1', on: 0 },
    { id: 'oxA', atom: 'Ox', toward: 'Hw1' }, { id: 'oxB', atom: 'Ox', opp: ['Hx1', 'Hx2', 'Hw1'] },
  ],
  orbitals: [
    {
      id: 'mig',
      lobes: [{ between: ['C2', 'C3'], w: 0.5, ph: 1 }, { at: 'C1', away: 'Br', len: 0.85, w: 0.52, ph: 1 }, { at: 'Br', away: 'C1', len: 0.6, w: 0.45, ph: -1 }],
      nodes: [{ between: ['C1', 'Br'], f: 0.45, r: 0.7 }],
    },
    { id: 'cat', lobes: [{ at: 'C2', dir: [0, 1, 0], len: 1.1, w: 0.66, ph: 1 }, { at: 'C2', dir: [0, -1, 0], len: 1.1, w: 0.66, ph: -1 }, { at: 'Ow', toward: 'C2', len: 0.9, w: 0.55, ph: 1 }] },
  ],
  arrows: [
    { id: 'm1', from: { bond: ['C2', 'C3'] }, to: { bond: ['C1', 'C3'] }, side: [0, 0, 1], bend: 0.5 },
    { id: 'm2', from: { bond: ['C1', 'Br'] }, to: { atom: 'Br' }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'w1', from: { lp: 'owA' }, to: { atom: 'C2' }, side: [1, 0, 0] },
    { id: 'd1', from: { lp: 'oxA' }, to: { atom: 'Hw1' } },
    { id: 'd2', from: { bond: ['Ow', 'Hw1'] }, to: { atom: 'Ow' }, bend: 0.4 },
  ],
  keyframes: [
    {
      title: '新戊基溴 + Ag⁺（Reactants）', pos: F[0], q: { Ag: '+' }, arrows: ['m1', 'm2'], orbs: ['mig'], ep: 0,
      text: '新戊基是伯碳，但 β 位是季碳，SN2 背面进攻被三个甲基挡住，几乎不发生。Ag⁺ 与 Br 配位，把 Br⁻ 拉走（亲卤性）。C2 上与 C–Br 反式共平面的甲基（C3）准备迁移。',
      orb: 'C2–C3 σ 键与 C1–Br σ* 反式共平面：C–Br 键拉长时，C2–C3 键的电子对随之流向 C1 的背面。',
    },
    {
      title: '过渡态 1（TS1‡，离解与 1,2-甲基迁移协同，决速步）', ts: true, pos: F[1], bonds: { 'C1-Br': 0.5, 'C2-C3': 0.5, 'C1-C3': 0.5 }, lp: { BrL4: 0.5 }, q: { Ag: '+', Br: 'δ−', C2: 'δ+' }, arrows: ['m1', 'm2'], orbs: ['mig'], ep: 0.2,
      text: '甲基带着成键电子对，从 C2 迁移到 C1，同时 Br⁻ 离去：不经过不稳定的伯碳正离子（一般认为迁移与离解协同或几乎同时）。迁移的甲基构型保持，在 C1 上从 Br 的背面进入。',
    },
    {
      title: '叔碳正离子（tert-Pentyl cation）', pos: F[2], bonds: { 'C1-Br': 0, 'C2-C3': 0, 'C1-C3': 1 }, lp: { BrL4: 1 }, lpSpec: BR_FREE, q: { C2: '+', Ag: '+', Br: '−' }, exceptions: { C2: 'carbocation' }, orbs: ['cat'], arrows: ['w1'], ep: 0.4,
      text: '得到更稳定的叔碳正离子（2-甲基-2-丁基正离子），AgBr 沉淀。推动力：伯 → 叔。',
      orb: '水的孤对电子与平面叔碳正离子的空 p 轨道同相重叠。',
    },
    {
      title: '过渡态 2（TS2‡，水进攻）', ts: true, pos: F[3], bonds: { 'C2-Ow': 0.5 }, lp: { owA: 0.5 }, lpSpec: { ...BR_FREE, ...OW }, q: { C2: 'δ+', Ow: 'δ+', Ag: '+', Br: '−' }, orbs: ['cat'], arrows: ['w1'], ep: 0.52,
      text: '水捕获碳正离子（SN1 的后半段）；碳正离子也可失去 H⁺ 生成烯烃（E1），图中只画捕获。',
    },
    {
      title: '质子化的醇（Oxonium）', pos: F[4], bonds: { 'C2-Ow': 1 }, lp: { owA: 0 }, lpSpec: { ...BR_FREE, ...OW }, q: { Ow: '+', Ag: '+', Br: '−' }, arrows: ['d1', 'd2'], ep: 0.66,
      text: '另一分子水夺取质子。',
    },
    {
      title: '过渡态 3（TS3‡）', ts: true, pos: F[5], bonds: { 'Ow-Hw1': 0.5, 'Ox-Hw1': 0.5 }, lp: { oxA: 0.5, owH: 0.5 }, lpSpec: { ...BR_FREE, ...OW }, q: { Ow: 'δ+', Ox: 'δ+', Ag: '+', Br: '−' }, arrows: ['d1', 'd2'], ep: 0.8,
      text: '质子转移。',
    },
    {
      title: '2-甲基-2-丁醇（Product）', pos: F[6], bonds: { 'Ow-Hw1': 0, 'Ox-Hw1': 1 }, lp: { oxA: 0, owH: 1 }, lpSpec: { ...BR_FREE, owB: { tet: ['C2', 'Hw2'], k: 0 }, owH: { tet: ['C2', 'Hw2'], k: 1 } }, q: { Ox: '+', Ag: '+', Br: '−' }, ep: 1,
      text: '得到碳骨架重排的产物 2-甲基-2-丁醇（不是新戊醇）：碳骨架改变是 Wagner–Meerwein 重排的标志。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.2, E: 0.9, type: 'TS', label: 'TS1‡（迁移，决速）' },
      { id: 'I1', x: 0.4, E: 0.55, type: 'I', label: '3° 碳正离子' },
      { id: 'TS2', x: 0.52, E: 0.6, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.66, E: 0.32, type: 'I', label: '氧鎓离子' },
      { id: 'TS3', x: 0.8, E: 0.39, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.2, type: 'P', label: '叔醇' },
    ],
  },
  factors: [
    {
      id: 'free', label: '是否生成伯碳正离子（存在争议）', def: 0,
      options: [
        { label: '离解与迁移协同（本例）', text: '甲基迁移与 C–Br 断裂同步，避免了高能的伯碳正离子。' },
        { label: '先生成游离伯碳正离子', dE: { TS1: 0.3 }, text: '游离伯碳正离子能量极高，这条路一般认为不可行（示意）。' },
      ],
    },
    {
      id: 'mig', label: '迁移基团（Migrating group）', def: 0,
      options: [
        { label: 'CH₃（本例）', text: '甲基迁移。' },
        { label: 'H（负氢迁移）', dE: { TS1: -0.08 }, text: '若 β 碳上有 H，1,2-负氢迁移通常更快（如 3-甲基-2-丁基正离子 → 叔碳正离子，示意）。', jump: 'fc-alkylation' },
        { label: '芳基', dE: { TS1: -0.12 }, text: '芳基迁移经桥连的苯鎓离子（phenonium），迁移能力强（示意）。', jump: 'ngp' },
      ],
    },
    {
      id: 'nonclassical', label: '非经典碳正离子（Non-classical ions）', def: 0,
      options: [
        { label: '本例（经典碳正离子）', text: '叔戊基正离子是经典的三配位碳正离子。' },
        { label: '2-降冰片基正离子', text: '其 C–C σ 电子离域，形成三中心两电子的桥连结构（非经典离子）；它是否为非经典结构曾是著名的长期争论（存在争议），现在多数证据支持桥连结构。' },
      ],
    },
  ],
  caveats: [
    '迁移是否与离解完全同步存在争议；图中按“协同 / 几乎同步”的主流画法。',
    'AgBr 画成 Ag⁺···Br⁻ 离子对。',
  ],
};
export default rx;
