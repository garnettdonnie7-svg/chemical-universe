import type { NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { merge, vfrom, vnorm } from '../../../engine/geom.ts';
import { SUBST, lp3, lp3Spec } from '../helpers.ts';

type Pos = Record<string, Vec3>;
type Kind = 'H' | 'Me' | 'Et' | 'Pr';
/* (R)-sec-butyl: H, methyl, ethyl around C; Hg on +x */
const G: { id: string; k: Kind; phi: number }[] = [
  { id: 'Hc', k: 'H', phi: 90 },
  { id: 'M', k: 'Me', phi: 210 },
  { id: 'E', k: 'Et', phi: 330 },
];
const core = (th: number): Pos => {
  const p: Pos = { C: [0, 0, 0] };
  G.forEach((g) => SUBST.grow(p, g.id, [0, 0, 0], SUBST.sd(th, g.phi), g.k));
  return p;
};
/* the incoming HgBr2 approaches the front of the C–Hg bond over the H side (clear of the ethyl group) */
const HG2_0: Vec3 = [1.6, 1.2, 4.2];
const HG2_TS = vfrom([0, 0, 0], vnorm([0.45, 0.1, 0.9]), 2.4);
/* the HgBr2 released leaves on the same face */
const HG_OUT: Vec3 = [0.8, 1.0, 4.4];
const hgBr2 = (Hg: Vec3, d: Vec3, a: string, b: string): Pos => ({ [a]: vfrom(Hg, d, 2.45), [b]: vfrom(Hg, d, -2.45) });
const P: Pos[] = [
  merge(core(109.47), { Hg: [2.1, 0, 0], Br1: [4.55, 0, 0], Hg2: HG2_0 }, hgBr2(HG2_0, vnorm([1, -0.2, 0]), 'Brx', 'Brz')),
  merge(core(104), { Hg: [2.35, 0, 0], Br1: vfrom([2.35, 0, 0], vnorm([1, -0.25, 0]), 2.45), Hg2: HG2_TS, Brx: [3.3, 0.4, 2.0], Brz: vfrom(HG2_TS, vnorm([-0.5, 0.1, 1]), 2.45) }),
  merge(core(109.47), { Hg2: [2.1, 0, 0], Brz: [4.55, 0, 0], Hg: HG_OUT }, hgBr2(HG_OUT, vnorm([1, -0.2, 0]), 'Brx', 'Br1')),
];
const cfg = (t: string): NoteDef[] => [{ id: 'cfg', at: 'C', off: [-0.4, -2.0, 0.9], text: t }];

const rx: Reaction = {
  id: 'se2',
  module: 'substitution',
  netCharge: 0,
  equation: '(R)-sec-BuHgBr + *HgBr₂ → (R)-sec-Bu*HgBr + HgBr₂（构型保持）',
  view: { target: [1.4, 0.3, 0], dir: [0.2, 0.8, -0.55], dist: 17 },
  atoms: [
    { id: 'C', el: 'C' },
    ...G.flatMap((g) => SUBST.atoms(g.id, g.k)),
    { id: 'Hg', el: 'Hg' }, { id: 'Br1', el: 'Br' }, { id: 'Hg2', el: 'Hg', lab: 'Hg*' }, { id: 'Brx', el: 'Br' }, { id: 'Brz', el: 'Br' },
  ],
  bonds: [
    ...G.flatMap((g) => SUBST.bonds('C', g.id, g.k)),
    { a: 'C', b: 'Hg', o: 1 }, { a: 'Hg', b: 'Br1', o: 1 }, { a: 'Hg2', b: 'Brx', o: 1 }, { a: 'Hg2', b: 'Brz', o: 1 }, { a: 'C', b: 'Hg2', o: 0 }, { a: 'Hg', b: 'Brx', o: 0 },
  ],
  lps: [...lp3('Br1', 'Hg'), ...lp3('Brx', 'Hg2'), ...lp3('Brz', 'Hg2')],
  orbitals: [{ id: 'se', lobes: [{ between: ['C', 'Hg'], w: 0.6, ph: 1 }, { at: 'Hg2', toward: 'C', len: 1.1, w: 0.66, ph: 1 }] }],
  arrows: [
    { id: 'g1', from: { bond: ['C', 'Hg'] }, to: { bond: ['C', 'Hg2'] }, side: [1, 0.3, 0], bend: 0.45 },
    { id: 'g2', from: { bond: ['Hg2', 'Brx'] }, to: { bond: ['Hg', 'Brx'] }, side: [1, 0, 0], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], arrows: ['g1', 'g2'], orbs: ['se'], notes: cfg('(R)'), ep: 0,
      text: '光学活性的仲丁基溴化汞与（放射性标记的）HgBr₂。亲电试剂 Hg* 从 C–Hg 键的同一侧（前面）接近碳。',
      orb: 'C–Hg σ 键（HOMO）的电子密度集中在两原子之间；亲电试剂 Hg* 的空轨道（示意）在键的前面与之重叠。不需要进攻碳背面的小叶，所以碳的构型不翻转。',
    },
    {
      title: '过渡态（Transition state, ‡）', ts: true, pos: P[1], bonds: { 'C-Hg': 0.5, 'C-Hg2': 0.5, 'Hg2-Brx': 0.5, 'Hg-Brx': 0.5 }, orbs: ['se'], arrows: ['g1', 'g2'], notes: cfg('三中心'), ep: 0.5,
      text: 'C 与两个 Hg 形成三中心的部分键，同时一个 Br 在两个 Hg 之间桥连（四中心环状过渡态，常记为 SEi）。',
    },
    {
      title: '产物（Products）', pos: P[2], bonds: { 'C-Hg': 0, 'C-Hg2': 1, 'Hg2-Brx': 0, 'Hg-Brx': 1 }, lpSpec: lp3Spec('Brx', 'Hg'), notes: cfg('(R)：构型保持'), ep: 1,
      text: 'Hg* 占据原来 Hg 的位置，三个烷基没有翻转：构型保持（retention）。CIP 优先级 Hg > 乙基 > 甲基 > H 不变，所以仍为 (R)。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.35, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.5, E: 0.8, type: 'TS', label: 'TS‡' },
      { id: 'P', x: 1, E: 0.35, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'dir', label: '进攻方向（Direction）', def: 0,
      options: [
        { label: '前面（本例）', text: '亲电试剂从 C–Hg 键同侧进攻，构型保持（retention）。' },
        { label: '背面', dE: { TS1: 0.15 }, text: '背面进攻需要与 C–Hg 键在碳背面的小叶重叠，通常不利；少数体系观察到构型翻转的 SE2(back)，具体哪些体系待核实。' },
      ],
    },
    {
      id: 'e', label: '亲电试剂（Electrophile）', def: 0,
      options: [
        { label: 'HgBr₂（本例）', text: '以放射性标记 HgBr₂ 交换时产物构型保持（Winstein、Jensen 等的经典研究，待核实）。这是简并交换，反应物与产物能量相同。' },
        { label: 'H⁺（质子解汞）', dE: { TS1: -0.05, P: -0.2 }, text: '质子解（protodemercuration）同样以前面进攻为主，得到 R–H。' },
        { label: 'Br₂', dE: { TS1: -0.02, P: -0.15 }, text: '溴解汞可能经自由基途径，立体化学结果随条件变化（待核实）。' },
      ],
    },
    {
      id: 'sol', label: '溶剂（Solvent）', def: 0,
      options: [
        { label: '非极性 / 中等极性（本例）', text: '协同的 SE2 路径。' },
        { label: '强极性、利于离解', dE: { TS1: 0.1 }, text: '若碳负离子足够稳定、溶剂能稳定离子，反应可转为经碳负离子的 SE1，立体化学丢失。', jump: 'se1' },
      ],
    },
  ],
  caveats: [
    '存在争议：SE2(front)、SE2(back) 与 SEi（经环状过渡态）的区分。本例的四中心过渡态更接近 SEi，教材中常统称为前面进攻的 SE2；存在不同的分类方式。',
    'Hg 的形式电荷不参与自检；Hg 的空轨道只作示意。',
  ],
};
export default rx;
