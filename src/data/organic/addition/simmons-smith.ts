import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { vadd, vfrom, vlerp, vnorm } from '../../../engine/geom.ts';
import { CYHEX_ATOMS, cyclohexene, cyhexBonds, lp3, lp3Spec, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const mid = (p: Pos) => vlerp(p.C1, p.C2, 0.5);
/** ICH2ZnI carbenoid above the C1=C2 bond: CH2 carbon Cz at height h; I1 on the left (−x), Zn on the right */
function carbenoid(M: Vec3, h: number, t: number, flatH: number): Pos {
  const Cz = vadd(M, [0, h, 0]);
  const I1 = vfrom(Cz, vnorm(vlerp(vnorm([-0.8, 0.6, 0]), vnorm([-0.35, 0.94, 0]), t)), 2.15 + 0.9 * t);
  const Zn = vfrom(Cz, vnorm(vlerp(vnorm([0.75, 0.66, 0]), vnorm([0.3, 0.95, 0]), t)), 1.95 + 1.0 * t);
  const I2 = vfrom(Zn, vnorm([0.55, 0.83, 0.1]), 2.45);
  const hz = (s: number): Vec3 => vnorm([0, 0.3 + 0.25 * flatH, s * 0.9]);
  return { Cz, Hz1: vfrom(Cz, hz(1), 1.09), Hz2: vfrom(Cz, hz(-1), 1.09), I1, Zn, I2 };
}
const r0 = cyclohexene(1.34, 0, 1, 0, 1);
const r1 = cyclohexene(1.42, 0.45, 1, 0.45, 1);
const r2 = cyclohexene(1.51, 0.85, 1, 0.85, 1);
const hP = Math.sqrt(1.51 ** 2 - 0.755 ** 2);
const P: Pos[] = [
  { ...r0.p, ...carbenoid(mid(r0.p), 3.2, 0, 0) },
  { ...r1.p, ...carbenoid(mid(r1.p), 2.05, 0.45, 0.5) },
  { ...r2.p, ...carbenoid(mid(r2.p), hP, 1, 1), Zn: vadd(mid(r2.p), [0.3, hP + 3.6, 0]), I1: vadd(mid(r2.p), [-2.2, hP + 3.9, 0]), I2: vadd(mid(r2.p), [2.6, hP + 4.7, 0.2]) },
];
const I_ON_ZN = { ...lp3Spec('I1', 'Zn', [0, 0, 1]) };

const rx: Reaction = {
  id: 'simmons-smith',
  module: 'addition',
  netCharge: 0,
  equation: '环己烯 + ICH₂ZnI（由 CH₂I₂ + Zn(Cu) 生成）→ 双环[4.1.0]庚烷（降蒈烷）+ ZnI₂',
  view: { target: [-0.7, 1.8, -0.6], dir: [0.45, 0.35, 1], dist: 18 },
  atoms: [...CYHEX_ATOMS, { id: 'Cz', el: 'C' }, { id: 'Hz1', el: 'H' }, { id: 'Hz2', el: 'H' }, { id: 'I1', el: 'I' }, { id: 'Zn', el: 'Zn' }, { id: 'I2', el: 'I' }],
  bonds: [
    ...cyhexBonds(2), { a: 'Cz', b: 'Hz1', o: 1 }, { a: 'Cz', b: 'Hz2', o: 1 }, { a: 'Cz', b: 'I1', o: 1 }, { a: 'Cz', b: 'Zn', o: 1 }, { a: 'Zn', b: 'I2', o: 1 },
    { a: 'C1', b: 'Cz', o: 0 }, { a: 'C2', b: 'Cz', o: 0 }, { a: 'Zn', b: 'I1', o: 0 },
  ],
  lps: [...lp3('I1', 'Cz', [0, 0, 1]), ...lp3('I2', 'Zn', [0, 0, 1])],
  orbitals: [
    {
      id: 'butterfly',
      lobes: [
        ...pz('C1', 1, 0.95, 0.6), ...pz('C2', 1, 0.95, 0.6),
        { at: 'Cz', away: 'I1', len: 0.95, w: 0.58, ph: 1 }, { at: 'I1', away: 'Cz', len: 0.8, w: 0.55, ph: -1 },
      ],
      nodes: [{ between: ['Cz', 'I1'], f: 0.45, r: 0.7 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C2', 'Cz'] }, side: [1, 0, 0], bend: 0.4 },
    { id: 'a2', from: { bond: ['Cz', 'Zn'] }, to: { bond: ['C1', 'Cz'] }, side: [-1, 0, 0], bend: 0.6 },
    { id: 'a3', from: { bond: ['Cz', 'I1'] }, to: { bond: ['Zn', 'I1'] }, side: [0, 1, 0], bend: 0.5 },
  ],
  keyframes: [
    {
      title: '类卡宾 + 环己烯（Carbenoid）', pos: P[0], arrows: ['a1', 'a2', 'a3'], orbs: ['butterfly'], ep: 0,
      text: 'Zn(Cu) 插入 CH₂I₂ 的 C–I 键生成 ICH₂ZnI（Simmons–Smith 试剂，图中从它开始）。它不是游离卡宾，而是“类卡宾”：CH₂ 连着好的离去基团 I 和富电子的 C–Zn 键。',
      orb: '烯烃的 π 电子（HOMO）进攻 CH₂ 碳上 σ*(C–I) 的背面大叶；同时 C–Zn 键的电子流向另一个烯烃碳。',
    },
    {
      title: '“蝴蝶型”过渡态（Butterfly TS‡）', ts: true, pos: P[1], bonds: { 'C1-C2': 1.5, 'C1-Cz': 0.5, 'C2-Cz': 0.5, 'Cz-I1': 0.5, 'Cz-Zn': 0.5, 'Zn-I1': 0.5 }, lpSpec: { ...lp3Spec('I1', 'Cz', [0, 0, 1]) }, q: { I1: 'δ−', Zn: 'δ+' }, arrows: ['a1', 'a2', 'a3'], orbs: ['butterfly'], ep: 0.45,
      text: '两个新的 C–C 键在同一过渡态中形成，I 同时转移到 Zn 上：协同、一步。CH₂ 从烯烃的同一面加上，所以是立体专一的顺式加成。',
    },
    {
      title: '环丙烷 + ZnI₂（Cyclopropane）', pos: P[2], bonds: { 'C1-C2': 1, 'C1-Cz': 1, 'C2-Cz': 1, 'Cz-I1': 0, 'Cz-Zn': 0, 'Zn-I1': 1 }, lpSpec: I_ON_ZN, ep: 1,
      text: '得到双环[4.1.0]庚烷（降蒈烷），环己烷与环丙烷顺式稠合；ZnI₂ 为副产物。烯烃原有的立体化学完全保留：顺-烯烃得到顺-取代环丙烷。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '类卡宾 + 烯烃' },
      { id: 'TS', x: 0.45, E: 0.8, type: 'TS', label: '蝴蝶型 TS‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '环丙烷' },
    ],
  },
  factors: [
    {
      id: 'dir', label: '导向基团（Directing group）', def: 0,
      options: [
        { label: '无（本例）', text: '环己烯两面等价；本例产物是非手性的内消旋化合物。' },
        { label: '烯丙醇（如 2-环己烯-1-醇）', dE: { TS: -0.1 }, text: 'OH 与 Zn 配位，把 CH₂ 递送到 OH 所在的一面：环丙烷与 OH 顺式，选择性很高（示意：TS 降低）。' },
      ],
    },
    {
      id: 'reag', label: '试剂（Reagent）', def: 0,
      options: [
        { label: 'CH₂I₂ / Zn(Cu)（本例）', text: '经典 Simmons–Smith 条件。' },
        { label: 'CH₂I₂ / Et₂Zn（Furukawa 改良）', dE: { TS: -0.04 }, text: '生成 EtZnCH₂I，均相、活性更高、重现性好（示意）。' },
        { label: 'CH₂N₂ / hν（游离卡宾）', text: '游离 CH₂ 活性极高，选择性差，还会插入 C–H 键；自旋态决定立体专一性。', jump: 'carbene-spin' },
      ],
    },
    {
      id: 'alk', label: '烯烃电子性质（Alkene）', def: 0,
      options: [
        { label: '普通 / 富电子烯烃（本例）', text: '类卡宾带亲电性，富电子烯烃反应更快。' },
        { label: '缺电子烯烃（如烯酮）', dE: { TS: 0.12 }, text: '反应明显变慢（示意）。' },
      ],
    },
  ],
  caveats: [
    'Simmons–Smith 试剂在溶液中的真实结构（单体、二聚体、Schlenk 型平衡）复杂；图中画成单个 ICH₂ZnI，过渡态几何为示意。',
    '溶剂（乙醚）对 Zn 的配位未画出。',
  ],
};
export default rx;
