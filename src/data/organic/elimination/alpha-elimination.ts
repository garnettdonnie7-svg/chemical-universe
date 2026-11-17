import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { tet3, vfrom, vlerp, vnorm } from '../../../engine/geom.ts';
import { lp3, lp3Spec } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
/* CHCl3: carbon at the origin, H along +x; Cl3 (the one that leaves) along the −x/−y tetrahedral slot */
const dCl1 = vnorm([-0.333, 0.471, 0.816]);
const dCl2 = vnorm([-0.333, 0.471, -0.816]);
const dCl3 = vnorm([-0.333, -0.943, 0]);
const cA = vnorm([-0.57, 0.15, 0.81]);
const cB = vnorm([-0.57, 0.15, -0.81]);
const cl3Out = vnorm([-0.55, -0.8, -0.25]);
/** tert-butoxide / tert-butanol: O, central C pointing away along +x, three methyls */
function tBuO(O: Vec3): Pos {
  const C = vfrom(O, X, 1.43);
  const o: Pos = { Ob: O, Cb: C };
  tet3(X, Y, 0).forEach((d, k) => {
    const Ck = vfrom(C, d, 1.53);
    o['Cb' + (k + 1)] = Ck;
    tet3(d, Y, 60).forEach((h, j) => (o['Hb' + (k + 1) + (j + 1)] = vfrom(Ck, h, 1.09)));
  });
  return o;
}
const ccl = (d1: Vec3, d2: Vec3, d3: Vec3, l3: number): Pos => ({ C: [0, 0, 0], Cl1: vfrom([0, 0, 0], d1, 1.77), Cl2: vfrom([0, 0, 0], d2, 1.77), Cl3: vfrom([0, 0, 0], d3, l3) });
const F: Pos[] = [
  { ...ccl(dCl1, dCl2, dCl3, 1.77), H: vfrom([0, 0, 0], X, 1.09), ...tBuO(vfrom([0, 0, 0], X, 2.85)) },
  { ...ccl(dCl1, dCl2, dCl3, 1.8), H: vfrom([0, 0, 0], X, 1.35), ...tBuO(vfrom([0, 0, 0], X, 2.6)) },
  { ...ccl(dCl1, dCl2, dCl3, 1.85), H: vfrom([0, 0, 0], X, 2.15), ...tBuO(vfrom([0, 0, 0], X, 3.12)) },
  { ...ccl(vnorm(vlerp(dCl1, cA, 0.5)), vnorm(vlerp(dCl2, cB, 0.5)), vnorm(vlerp(dCl3, cl3Out, 0.5)), 2.6), H: vfrom([0, 0, 0], X, 3.0), ...tBuO(vfrom([0, 0, 0], X, 3.97)) },
  { ...ccl(cA, cB, cl3Out, 4.4), H: vfrom([0, 0, 0], X, 3.4), ...tBuO(vfrom([0, 0, 0], X, 4.37)) },
];

const rx: Reaction = {
  id: 'alpha-elimination',
  module: 'elimination',
  netCharge: -1,
  equation: 'CHCl₃ + t-BuO⁻ → t-BuOH + Cl₃C⁻ → :CCl₂ + Cl⁻',
  view: { target: [1.2, 0, 0], dir: [0.3, 0.35, 1], dist: 16 },
  atoms: [
    { id: 'C', el: 'C' }, { id: 'H', el: 'H' }, { id: 'Cl1', el: 'Cl' }, { id: 'Cl2', el: 'Cl' }, { id: 'Cl3', el: 'Cl' },
    { id: 'Ob', el: 'O' }, { id: 'Cb', el: 'C' }, ...[1, 2, 3].flatMap((k) => [{ id: 'Cb' + k, el: 'C' }, ...[1, 2, 3].map((j) => ({ id: 'Hb' + k + j, el: 'H' }))]),
  ],
  bonds: [
    { a: 'C', b: 'H', o: 1 }, { a: 'C', b: 'Cl1', o: 1 }, { a: 'C', b: 'Cl2', o: 1 }, { a: 'C', b: 'Cl3', o: 1 },
    { a: 'Ob', b: 'Cb', o: 1 }, ...[1, 2, 3].flatMap((k) => [{ a: 'Cb', b: 'Cb' + k, o: 1 }, ...[1, 2, 3].map((j) => ({ a: 'Cb' + k, b: 'Hb' + k + j, o: 1 }))]),
    { a: 'Ob', b: 'H', o: 0 },
  ],
  lps: [
    { id: 'cN', atom: 'C', toward: 'H', on: 0 },
    { id: 'obA', atom: 'Ob', toward: 'H' }, { id: 'obB', atom: 'Ob', tet: ['Cb', 'H'], k: 0 }, { id: 'obC', atom: 'Ob', tet: ['Cb', 'H'], k: 1 },
    ...lp3('Cl1', 'C', [0, 1, 0]), ...lp3('Cl2', 'C', [0, 1, 0]), ...lp3('Cl3', 'C', [0, 1, 0]), { id: 'cl3x', atom: 'Cl3', toward: 'C', on: 0 },
  ],
  orbitals: [
    { id: 'acid', lobes: [{ between: ['C', 'H'], w: 0.45, ph: 1 }, { at: 'Ob', toward: 'H', len: 0.8, w: 0.5, ph: 1 }] },
    {
      id: 'carb',
      lobes: [{ at: 'C', perp: ['Cl1', 'Cl2'], len: 1.0, w: 0.6, ph: 1 }, { at: 'C', perp: ['Cl2', 'Cl1'], len: 1.0, w: 0.6, ph: -1 }],
    },
  ],
  arrows: [
    { id: 's1', from: { lp: 'obA' }, to: { atom: 'H' }, side: [0, 1, 0] },
    { id: 's2', from: { bond: ['C', 'H'] }, to: { atom: 'C' }, side: [0, 1, 0], bend: 0.4 },
    { id: 'e1', from: { bond: ['C', 'Cl3'] }, to: { atom: 'Cl3' }, side: [1, 0, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '氯仿 + 叔丁醇钾（Reactants）', pos: F[0], q: { Ob: '−' }, arrows: ['s1', 's2'], orbs: ['acid'], ep: 0,
      text: '三个 Cl 的吸电子诱导效应使 CHCl₃ 的 H 有一定酸性（pKa 约 24，待核实）。强碱 t-BuO⁻ 夺取这个 H——注意它与 Cl 连在同一个碳上（α 位）。',
      orb: 'C–H σ 键在 Cl 的诱导下极化；t-BuO⁻ 的孤对电子与 σ*(C–H) 的 H 端重叠。',
    },
    {
      title: '过渡态 1（TS1‡，α-去质子）', ts: true, pos: F[1], bonds: { 'C-H': 0.5, 'Ob-H': 0.5 }, lp: { obA: 0.5, cN: 0.5 }, q: { Ob: 'δ−', C: 'δ−' }, arrows: ['s1', 's2'], orbs: ['acid'], ep: 0.18,
      text: '质子转移，可逆。',
    },
    {
      title: '三氯甲基负离子（Cl₃C⁻）', pos: F[2], bonds: { 'C-H': 0, 'Ob-H': 1 }, lp: { obA: 0, cN: 1 }, q: { C: '−' }, arrows: ['e1'], ep: 0.36,
      text: '碳负离子被三个 Cl 的诱导效应稳定。它随后从同一个碳上失去 Cl⁻：H⁺ 与 Cl⁻ 都离开同一个碳——α-消除（1,1-消除）。',
    },
    {
      title: '过渡态 2（TS2‡，失去 Cl⁻，决速步）', ts: true, pos: F[3], bonds: { 'C-Cl3': 0.5 }, lp: { cl3x: 0.5 }, q: { C: 'δ−', Cl3: 'δ−' }, arrows: ['e1'], ep: 0.58,
      text: 'C–Cl 键异裂；碳上的孤对电子留下，成为卡宾的 sp² 孤对电子。',
    },
    {
      title: '二氯卡宾 + Cl⁻（:CCl₂）', pos: F[4], bonds: { 'C-Cl3': 0 }, lp: { cl3x: 1 }, lpSpec: { cN: { dir: [1, -0.1, 0] }, cl3x: { away: 'C' }, ...lp3Spec('Cl3', 'C', [0, 1, 0]) }, q: { Cl3: '−' }, exceptions: { C: 'carbene' }, orbs: ['carb'], ep: 1,
      text: '得到单线态 :CCl₂（成对的 sp² 孤对 + 空 p 轨道）。它是活泼的中间体，原位被烯烃捕获生成二氯环丙烷；没有烯烃时与 t-BuO⁻ 或水反应。',
      orb: '空 p 轨道垂直于 Cl–C–Cl 平面；Cl 的孤对电子向它给电子，使单线态较稳定。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: 'CHCl₃ + t-BuO⁻' },
      { id: 'TS1', x: 0.18, E: 0.55, type: 'TS', label: 'TS1‡' },
      { id: 'I', x: 0.36, E: 0.48, type: 'I', label: 'Cl₃C⁻' },
      { id: 'TS2', x: 0.58, E: 0.8, type: 'TS', label: 'TS2‡（决速）' },
      { id: 'P', x: 1, E: 0.68, type: 'P', label: ':CCl₂ + Cl⁻' },
    ],
  },
  factors: [
    {
      id: 'type', label: 'α- 与 β-消除（α vs β）', def: 0,
      options: [
        { label: 'α-消除（本例）', text: '离去基团和被夺取的 H 在同一个碳上：生成卡宾。' },
        { label: 'β-消除（E2 等）', text: '离去基团和 H 在相邻碳上：生成 C=C。', jump: 'e2' },
      ],
    },
    {
      id: 'trap', label: '卡宾的去向（Fate）', def: 0,
      options: [
        { label: '加入烯烃', text: '原位与烯烃立体专一地生成 1,1-二氯环丙烷。', jump: 'dichlorocarbene' },
        { label: '水中（KOH 水溶液）', dE: { P: -0.2 }, text: '卡宾被水解，最终得到 CO 与甲酸盐（示意）；所以常用相转移条件或无水条件。' },
      ],
    },
    {
      id: 'hal', label: '卤仿（Haloform）', def: 0,
      options: [
        { label: 'CHCl₃（本例）', text: '生成 :CCl₂。' },
        { label: 'CHBr₃', dE: { TS1: -0.03, TS2: -0.12 }, text: 'Br⁻ 离去更容易，:CBr₂ 更易生成（示意）。' },
      ],
    },
  ],
  caveats: [
    '有证据表明 CCl₃⁻ 的形成可逆（同位素交换），失去 Cl⁻ 较慢；图中按此标注决速步。',
    'CHCl₃ 的 pKa 数值随测定方法差异较大（待核实）。',
  ],
};
export default rx;
