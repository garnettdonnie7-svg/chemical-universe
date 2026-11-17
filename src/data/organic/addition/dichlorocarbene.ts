import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { vadd, vfrom, vlerp, vmul, vnorm } from '../../../engine/geom.ts';
import { BUTENE_ATOMS, buteneBonds, cisButene, lp3, lp3Spec, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const M: Vec3 = [-0.67, 0, 0];
const X: Vec3 = [1, 0, 0];
/* CHCl3 high above the alkene: H along +x, Cl3 (the one that leaves) pointing down-left */
const dCl1: Vec3 = vnorm([-0.333, 0.471, 0.816]);
const dCl2: Vec3 = vnorm([-0.333, 0.471, -0.816]);
const dCl3: Vec3 = vnorm([-0.333, -0.943, 0]);
const Cc0 = vadd(M, [0, 4.6, 0]);
const cl3Out = vnorm([-0.6, -0.25, -0.76]);
/** CCl2 unit at C with chlorines along d1, d2 */
const ccl2 = (C: Vec3, d1: Vec3, d2: Vec3): Pos => ({ Cc: C, Cl1: vfrom(C, d1, 1.77), Cl2: vfrom(C, d2, 1.77) });
const water = (O: Vec3): Pos => ({ Oh: O, Hh: vfrom(O, vnorm([0.4, 0.92, 0]), 0.97) });
/* planar singlet carbene: lone pair along +x, chlorines at ±125° from it in the horizontal plane */
const cA = vnorm([-0.57, 0, 0.82]);
const cB = vnorm([-0.57, 0, -0.82]);
/* tilted on approach (non-least-motion): the empty p orbital leads, then the lone pair swings down */
const tA = vnorm([-0.4, 0.4, 0.82]);
const tB = vnorm([-0.4, 0.4, -0.82]);
const b0 = cisButene(1.34, 0, 0);
const b1 = cisButene(1.4, 0.35, 0.35);
const bP = cisButene(1.51, 0.85, 0.85);
const hP = Math.sqrt(1.51 ** 2 - 0.755 ** 2);
const OhR = vfrom(Cc0, X, 2.79);
const F: Pos[] = [
  { ...b0, ...ccl2(Cc0, dCl1, dCl2), Cl3: vfrom(Cc0, dCl3, 1.77), Hc: vfrom(Cc0, X, 1.09), ...water(OhR) },
  { ...b0, ...ccl2(Cc0, dCl1, dCl2), Cl3: vfrom(Cc0, dCl3, 1.8), Hc: vfrom(Cc0, X, 1.35), ...water(vfrom(Cc0, X, 2.6)) },
  { ...b0, ...ccl2(Cc0, dCl1, dCl2), Cl3: vfrom(Cc0, dCl3, 1.85), ...water(vfrom(Cc0, X, 3.05)), Hc: vfrom(Cc0, X, 2.08) },
  { ...b0, ...ccl2(Cc0, vnorm(vlerp(dCl1, cA, 0.5)), vnorm(vlerp(dCl2, cB, 0.5))), Cl3: vfrom(Cc0, vnorm(vlerp(dCl3, cl3Out, 0.5)), 2.6), ...water(vfrom(Cc0, [1, 0.3, 0], 4.2)), Hc: vadd(vfrom(Cc0, [1, 0.3, 0], 4.2), vmul(X, -0.97)) },
  { ...b0, ...ccl2(Cc0, cA, cB), Cl3: vfrom(Cc0, cl3Out, 4.6), ...water(vfrom(Cc0, [1, 0.3, 0], 5.0)), Hc: vadd(vfrom(Cc0, [1, 0.3, 0], 5.0), vmul(X, -0.97)) },
  { ...b1, ...ccl2(vadd(M, [-0.15, 2.2, 0]), tA, tB), Cl3: vfrom(Cc0, cl3Out, 4.6), ...water(vfrom(Cc0, [1, 0.3, 0], 5.0)), Hc: vadd(vfrom(Cc0, [1, 0.3, 0], 5.0), vmul(X, -0.97)) },
  {
    ...bP, ...ccl2(vadd(M, [0, hP, 0]), vnorm([0, 0.55, 0.83]), vnorm([0, 0.55, -0.83])), Cl3: vfrom(Cc0, cl3Out, 4.6),
    ...water(vfrom(Cc0, [1, 0.3, 0], 5.0)), Hc: vadd(vfrom(Cc0, [1, 0.3, 0], 5.0), vmul(X, -0.97)),
  },
];
const CL3_FREE = { cl3x: { away: 'Cc' }, ...lp3Spec('Cl3', 'Cc', [0, 1, 0]) };

const rx: Reaction = {
  id: 'dichlorocarbene',
  module: 'addition',
  netCharge: -1,
  equation: 'CHCl₃ + HO⁻ → :CCl₂ + H₂O + Cl⁻；:CCl₂ + 顺-2-丁烯 → 顺-1,1-二氯-2,3-二甲基环丙烷',
  view: { target: [-0.6, 2.2, 0], dir: [0.35, 1, 0.5], dist: 20 },
  atoms: [...BUTENE_ATOMS, { id: 'Cc', el: 'C' }, { id: 'Hc', el: 'H' }, { id: 'Cl1', el: 'Cl' }, { id: 'Cl2', el: 'Cl' }, { id: 'Cl3', el: 'Cl' }, { id: 'Oh', el: 'O' }, { id: 'Hh', el: 'H' }],
  bonds: [
    ...buteneBonds(2), { a: 'Cc', b: 'Hc', o: 1 }, { a: 'Cc', b: 'Cl1', o: 1 }, { a: 'Cc', b: 'Cl2', o: 1 }, { a: 'Cc', b: 'Cl3', o: 1 }, { a: 'Oh', b: 'Hh', o: 1 },
    { a: 'Oh', b: 'Hc', o: 0 }, { a: 'C1', b: 'Cc', o: 0 }, { a: 'C2', b: 'Cc', o: 0 },
  ],
  lps: [
    { id: 'cN', atom: 'Cc', toward: 'Hc', on: 0 },
    { id: 'ohA', atom: 'Oh', toward: 'Hc' }, { id: 'ohB', atom: 'Oh', tet: ['Hh', 'Hc'], k: 0 }, { id: 'ohC', atom: 'Oh', tet: ['Hh', 'Hc'], k: 1 },
    ...lp3('Cl1', 'Cc', [0, 1, 0]), ...lp3('Cl2', 'Cc', [0, 1, 0]), ...lp3('Cl3', 'Cc', [0, 1, 0]), { id: 'cl3x', atom: 'Cl3', toward: 'Cc', on: 0 },
  ],
  orbitals: [
    {
      id: 'carbP',
      lobes: [
        { at: 'Cc', perp: ['Cl1', 'Cl2'], len: 1.0, w: 0.6, ph: 1 }, { at: 'Cc', perp: ['Cl2', 'Cl1'], len: 1.0, w: 0.6, ph: -1 },
        ...pz('C1', 1, 0.9, 0.58), ...pz('C2', 1, 0.9, 0.58),
      ],
    },
    {
      id: 'carbS',
      lobes: [
        { at: 'Cc', toward: 'C2', len: 0.95, w: 0.58, ph: 1 },
        { at: 'C1', dir: [0, 1, 0], len: 0.85, w: 0.55, ph: -1 }, { at: 'C1', dir: [0, -1, 0], len: 0.85, w: 0.55, ph: 1 },
        { at: 'C2', dir: [0, 1, 0], len: 0.85, w: 0.55, ph: 1 }, { at: 'C2', dir: [0, -1, 0], len: 0.85, w: 0.55, ph: -1 },
      ],
      nodes: [{ between: ['C1', 'C2'], f: 0.5, r: 0.8 }],
    },
  ],
  arrows: [
    { id: 's1', from: { lp: 'ohA' }, to: { atom: 'Hc' }, side: [0, 1, 0] },
    { id: 's2', from: { bond: ['Cc', 'Hc'] }, to: { atom: 'Cc' }, side: [0, 1, 0], bend: 0.4 },
    { id: 'e1', from: { bond: ['Cc', 'Cl3'] }, to: { atom: 'Cl3' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'c1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C1', 'Cc'] }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'c2', from: { lp: 'cN' }, to: { bond: ['C2', 'Cc'] }, side: [1, 0, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '氯仿 + HO⁻（Reactants）', pos: F[0], q: { Oh: '−' }, arrows: ['s1', 's2'], ep: 0,
      text: '50% NaOH / KOH 水溶液与含烯烃的有机相，加少量季铵盐作相转移催化剂（图中略去），HO⁻ 被带入有机相。三个 Cl 的吸电子作用使 CHCl₃ 的 H 有一定酸性。',
    },
    {
      title: '过渡态 1（TS1‡，去质子）', ts: true, pos: F[1], bonds: { 'Cc-Hc': 0.5, 'Oh-Hc': 0.5 }, lp: { ohA: 0.5, cN: 0.5 }, q: { Oh: 'δ−', Cc: 'δ−' }, arrows: ['s1', 's2'], ep: 0.1,
      text: '质子转移给 HO⁻。',
    },
    {
      title: '三氯甲基负离子（CCl₃⁻）', pos: F[2], bonds: { 'Cc-Hc': 0, 'Oh-Hc': 1 }, lp: { ohA: 0, cN: 1 }, q: { Cc: '−' }, arrows: ['e1'], ep: 0.22,
      text: 'CCl₃⁻ 不稳定，失去 Cl⁻：α-消除（同一个碳上失去 H⁺ 和 Cl⁻）。',
    },
    {
      title: '过渡态 2（TS2‡，失去 Cl⁻）', ts: true, pos: F[3], bonds: { 'Cc-Cl3': 0.5 }, lp: { cl3x: 0.5 }, q: { Cc: 'δ−', Cl3: 'δ−' }, arrows: ['e1'], ep: 0.36,
      text: 'C–Cl 键异裂。',
    },
    {
      title: '单线态二氯卡宾（Singlet :CCl₂）', pos: F[4], bonds: { 'Cc-Cl3': 0 }, lp: { cl3x: 1 }, lpSpec: { ...CL3_FREE, cN: { dir: [1, 0, 0] } }, q: { Cl3: '−' }, exceptions: { Cc: 'carbene' }, orbs: ['carbP'], arrows: ['c1', 'c2'], ep: 0.5,
      text: ':CCl₂ 是单线态卡宾：一对电子在 sp² 轨道中（成对），另有一个空 p 轨道。Cl 的孤对电子向空 p 轨道给电子，使单线态稳定。',
      orb: '卡宾的空 p 轨道（LUMO）首先与烯烃的 π（HOMO）作用（亲电阶段）；随后卡宾转动，sp² 孤对电子再与 π* 作用（亲核阶段）。图中先显示空 p 与 π 的同相重叠。',
    },
    {
      title: '过渡态 3（TS3‡，协同加成）', ts: true, pos: F[5], bonds: { 'C1-C2': 1.5, 'C1-Cc': 0.5, 'C2-Cc': 0.4 }, lp: { cN: 0.5 }, lpSpec: { ...CL3_FREE, cN: { toward: 'C2' } }, q: { Cl3: '−' }, orbs: ['carbS'], arrows: ['c1', 'c2'], ep: 0.62,
      text: '单线态卡宾一步同时形成两个 C–C 键（非对称、非最小运动的过渡态），没有可以旋转的中间体：立体专一。',
      orb: '卡宾 sp² 孤对电子（HOMO）与烯烃 π*（LUMO）同相重叠；与上一帧的 p/π 作用合起来完成两个新键。',
    },
    {
      title: '二氯环丙烷（Product）', pos: F[6], bonds: { 'C1-C2': 1, 'C1-Cc': 1, 'C2-Cc': 1 }, lp: { cN: 0 }, lpSpec: CL3_FREE, q: { Cl3: '−' }, ep: 1,
      text: '顺-2-丁烯得到顺-1,1-二氯-2,3-二甲基环丙烷（内消旋）：两个甲基仍在环同侧，烯烃构型完全保留。反-2-丁烯则只得到反式产物。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: 'CHCl₃ + HO⁻' },
      { id: 'TS1', x: 0.1, E: 0.53, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.22, E: 0.45, type: 'I', label: 'CCl₃⁻' },
      { id: 'TS2', x: 0.36, E: 0.72, type: 'TS', label: 'TS2‡（决速）' },
      { id: 'I2', x: 0.5, E: 0.64, type: 'I', label: ':CCl₂' },
      { id: 'TS3', x: 0.62, E: 0.69, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '二氯环丙烷' },
    ],
  },
  factors: [
    {
      id: 'alk', label: '烯烃构型（Alkene geometry）', def: 0,
      options: [
        { label: '顺-2-丁烯（本例）', text: '得到顺式（内消旋）二氯环丙烷。' },
        { label: '反-2-丁烯', text: '得到反式（外消旋）二氯环丙烷：立体专一，说明加成是协同的单线态卡宾过程。' },
      ],
    },
    {
      id: 'carbene', label: '卡宾（Carbene）', def: 0,
      options: [
        { label: ':CCl₂（单线态基态）', text: '卤素的 π 给电子稳定单线态，基态即单线态，加成立体专一。' },
        { label: ':CH₂（光解 CH₂N₂）', text: 'CH₂ 的基态是三线态；直接光解先得到单线态，敏化或碰撞后变为三线态，立体专一性随之改变。', jump: 'carbene-spin' },
        { label: '类卡宾（Simmons–Smith）', text: '不经游离卡宾，同样立体专一地生成环丙烷。', jump: 'simmons-smith' },
      ],
    },
    {
      id: 'ptc', label: '相转移催化（Phase transfer）', def: 0,
      options: [
        { label: '有季铵盐（本例）', text: '季铵正离子把 HO⁻（或 CCl₃⁻）带入有机相，卡宾在有机相中生成并立即与烯烃反应。' },
        { label: '无催化剂', dE: { TS1: 0.2, I1: 0.1, TS2: 0.1 }, text: '两相几乎不接触，反应很慢；且卡宾若在水相生成会被水解（示意）。' },
      ],
    },
  ],
  caveats: [
    'α-消除中，失去 Cl⁻ 生成 :CCl₂ 一般认为是决速步（CCl₃⁻ 的形成是快速可逆的）。',
    '卡宾的非线性接近方式（先亲电、后亲核）是理论计算得出的定性图景；图中的倾斜角度为示意。',
  ],
};
export default rx;
