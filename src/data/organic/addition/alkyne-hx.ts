import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, tet3, vfrom, vnorm } from '../../../engine/geom.ts';
import { lp3, lp3Spec } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const ang = (deg: number): Vec3 => [Math.cos(deg * D2R), Math.sin(deg * D2R), 0];

/*
 * Propyne along x in the xy plane: C1 (≡CH, left), C2 (origin), C3 methyl (right). The proton adds to C1 in the
 * xy plane (+y side), consuming the π bond whose lobes lie along ±y; the π bond along ±z survives.
 * a1 / aN: directions of H1 / Hn on C1 (deg); c3: direction of C3 from C2 (deg); L = C1–C2.
 */
function skel(L: number, a1: number, c3: number): Pos {
  const p: Pos = { C1: [-L, 0, 0], C2: [0, 0, 0] };
  p.H1 = vfrom(p.C1, ang(a1), 1.08);
  const d3 = ang(c3);
  p.C3 = vfrom(p.C2, d3, 1.47);
  tet3(d3, Y, 0).forEach((d, k) => (p['H3' + 'abc'[k]] = vfrom(p.C3, d, 1.09)));
  return p;
}
const P: Pos[] = [
  { ...skel(1.2, 180, 0), Hn: vfrom([-1.2, 0, 0], vnorm([-0.15, 1, 0]), 2.45), Br: vfrom([-1.2, 0, 0], vnorm([-0.15, 1, 0]), 3.86) },
  { ...skel(1.25, 215, 0), Hn: vfrom([-1.25, 0, 0], ang(105), 1.5), Br: vfrom([-1.25, 0, 0], ang(105), 3.25) },
  { ...skel(1.29, 240, 0), Hn: vfrom([-1.29, 0, 0], ang(120), 1.09), Br: [0.4, 3.6, 0] },
  { ...skel(1.31, 240, -25), Hn: vfrom([-1.31, 0, 0], ang(120), 1.09), Br: vfrom([0, 0, 0], ang(78), 2.55) },
  { ...skel(1.33, 240, -60), Hn: vfrom([-1.33, 0, 0], ang(120), 1.09), Br: vfrom([0, 0, 0], ang(60), 1.9) },
];

const rx: Reaction = {
  id: 'alkyne-hx',
  module: 'addition',
  netCharge: 0,
  equation: 'CH₃C≡CH + HBr → CH₃CBr=CH₂（2-溴丙烯，Markovnikov 产物）',
  view: { target: [-0.4, 1.2, 0], dir: [0.15, 0.35, 1], dist: 14 },
  atoms: [
    { id: 'C1', el: 'C' }, { id: 'C2', el: 'C' }, { id: 'C3', el: 'C' },
    ...['H1', 'H3a', 'H3b', 'H3c', 'Hn'].map((id) => ({ id, el: 'H' })),
    { id: 'Br', el: 'Br' },
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 3 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C1', b: 'H1', o: 1 },
    { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 }, { a: 'C3', b: 'H3c', o: 1 },
    { a: 'Hn', b: 'Br', o: 1 }, { a: 'C1', b: 'Hn', o: 0 }, { a: 'C2', b: 'Br', o: 0 },
  ],
  lps: [...lp3('Br', 'Hn', [1, 0, 0]), { id: 'BrL4', atom: 'Br', toward: 'Hn', on: 0 }],
  orbitals: [
    {
      id: 'piy',
      lobes: [
        { at: 'C1', dir: [0, 1, 0], len: 0.9, w: 0.58, ph: 1 }, { at: 'C1', dir: [0, -1, 0], len: 0.9, w: 0.58, ph: -1 },
        { at: 'C2', dir: [0, 1, 0], len: 0.9, w: 0.58, ph: 1 }, { at: 'C2', dir: [0, -1, 0], len: 0.9, w: 0.58, ph: -1 },
        { at: 'Hn', away: 'Br', len: 0.9, w: 0.5, ph: 1 }, { at: 'Br', away: 'Hn', len: 0.85, w: 0.55, ph: -1 },
      ],
      nodes: [{ between: ['Hn', 'Br'], f: 0.45, r: 0.75 }],
    },
    {
      id: 'vinyl',
      lobes: [
        { at: 'C2', dir: [0, 1, 0], len: 1.1, w: 0.66, ph: 1 }, { at: 'C2', dir: [0, -1, 0], len: 1.1, w: 0.66, ph: -1 },
        { between: ['C1', 'Hn'], w: 0.4, ph: 1 }, { between: ['C1', 'H1'], w: 0.4, ph: -1 }, { between: ['C3', 'H3a'], w: 0.4, ph: 1 },
        { at: 'C1', dir: [0, 0, 1], len: 0.75, w: 0.45, ph: 1 }, { at: 'C1', dir: [0, 0, -1], len: 0.75, w: 0.45, ph: -1 },
        { at: 'C2', dir: [0, 0, 1], len: 0.75, w: 0.45, ph: 1 }, { at: 'C2', dir: [0, 0, -1], len: 0.75, w: 0.45, ph: -1 },
      ],
    },
    { id: 'nBr', lobes: [{ at: 'C2', dir: [0, 1, 0], len: 1.05, w: 0.64, ph: 1 }, { at: 'C2', dir: [0, -1, 0], len: 1.05, w: 0.64, ph: -1 }, { at: 'Br', toward: 'C2', len: 1.0, w: 0.6, ph: 1 }] },
  ],
  arrows: [
    { id: 'a1', from: { bond: ['C1', 'C2'] }, to: { atom: 'Hn' }, side: [-1, 0, 0], bend: 0.5 },
    { id: 'a2', from: { bond: ['Hn', 'Br'] }, to: { atom: 'Br' }, side: [1, 0, 0], bend: 0.5 },
    { id: 'a3', from: { lp: 'BrL4' }, to: { atom: 'C2' }, side: [1, 0, 0] },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], arrows: ['a1', 'a2'], orbs: ['piy'], ep: 0,
      text: '丙炔有两个互相垂直的 π 键（图中只画出与 HBr 作用的一个）。π 电子进攻 HBr 的 H，H 加到末端 C1。',
      orb: '一个 π 键（上叶）与 σ*(H–Br) 的 H 端同相重叠；另一个 π 键（沿 z）不参与。',
    },
    {
      title: '过渡态 1（TS1‡，决速步）', ts: true, pos: P[1], bonds: { 'C1-C2': 2.5, 'C1-Hn': 0.5, 'Hn-Br': 0.5 }, lp: { BrL4: 0.5 }, q: { C2: 'δ+', Br: 'δ−' }, arrows: ['a1', 'a2'], orbs: ['piy'], ep: 0.25,
      text: '质子化生成乙烯基正离子。乙烯基正离子比相应的烷基碳正离子稳定性差得多，所以炔烃加 HX 一般比烯烃慢。',
    },
    {
      title: '乙烯基正离子（Vinyl cation）', pos: P[2], bonds: { 'C1-C2': 2, 'C1-Hn': 1, 'Hn-Br': 0 }, lp: { BrL4: 1 }, lpSpec: { BrL4: { toward: 'C2' }, ...lp3Spec('Br', 'C2', [1, 0, 0]) }, q: { C2: '+', Br: '−' },
      exceptions: { C2: 'carbocation' }, orbs: ['vinyl'], arrows: ['a3'], ep: 0.5,
      text: 'C2 为 sp 杂化、直线形（C1=C2–C3 成一直线），空 p 轨道在 CH₂ 所在的平面内；剩下的 π 键（沿 z）与空 p 轨道垂直，不能帮助稳定正电荷。正电荷在仲碳 C2 上，甲基通过超共轭稳定它（Markovnikov 方向）。',
      orb: '空 p 轨道与 C1 上两个 C–H σ 键、甲基上的 C–H σ 键处于同一平面，发生超共轭；与之垂直的 π 键（沿 z）对它没有贡献。',
    },
    {
      title: '过渡态 2（TS2‡）', ts: true, pos: P[3], bonds: { 'C2-Br': 0.5 }, lp: { BrL4: 0.5 }, lpSpec: { BrL4: { toward: 'C2' }, ...lp3Spec('Br', 'C2', [1, 0, 0]) }, q: { C2: 'δ+', Br: 'δ−' }, orbs: ['nBr'], arrows: ['a3'], ep: 0.68,
      text: 'Br⁻ 进攻 C2 的空 p 轨道，C2 由 sp 变为 sp²。',
      orb: 'Br⁻ 的孤对电子（HOMO）与 C2 的空 p 轨道（LUMO）同相重叠。',
    },
    {
      title: '产物（Product）', pos: P[4], bonds: { 'C2-Br': 1 }, lp: { BrL4: 0 }, lpSpec: lp3Spec('Br', 'C2', [1, 0, 0]), ep: 1,
      text: '得到 2-溴丙烯。再加一分子 HBr 时，H 加到 C1、Br 加到 C2，得到 2,2-二溴丙烷：Br 的孤对电子能稳定相邻的正电荷，第二次加成同样是 Markovnikov 方向。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.35, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.25, E: 0.92, type: 'TS', label: 'TS1‡（决速）' },
      { id: 'I', x: 0.5, E: 0.65, type: 'I', label: '乙烯基正离子' },
      { id: 'TS2', x: 0.68, E: 0.7, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '2-溴丙烯' },
    ],
  },
  factors: [
    {
      id: 'mech', label: '机理（Mechanism，存在争议）', def: 0,
      options: [
        { label: '乙烯基正离子（本例）', text: '教材常用的两步机理；对能稳定正电荷的炔（如芳基炔）证据较充分。' },
        { label: 'AdE3（三分子）', dE: { TS1: -0.12, I: 0.15, TS2: 0.1 }, text: '对烷基炔，另一种观点认为不生成游离的乙烯基正离子，而是炔–HX 络合物再与第二分子 HX（或 X⁻）协同反应，常给出反式加成产物。能量图中的变化只是示意（存在争议，待核实）。' },
      ],
    },
    {
      id: 'eq', label: 'HBr 用量（Equivalents）', def: 0,
      options: [
        { label: '1 当量（本例）', text: '停在 2-溴丙烯。' },
        { label: '2 当量', dE: { P: -0.12 }, text: '继续加成得到 2,2-二溴丙烷（偕二卤代物）；第二步经 Br 孤对电子稳定的碳正离子（溴鎓式共振），同样是 Markovnikov 方向。' },
      ],
    },
    {
      id: 'perox', label: '过氧化物（Peroxides）', def: 0,
      options: [
        { label: '无（本例）', text: '离子型加成。' },
        { label: '有 ROOR', text: '经自由基链反应得到反 Markovnikov 的 1-溴丙烯（E/Z 混合物）。', jump: 'radical-hbr' },
      ],
    },
  ],
  caveats: [
    '炔烃加 HX 的机理存在争议：乙烯基正离子（AdE2）与三分子 AdE3 机理随底物和条件而变；本页按教材画乙烯基正离子。',
    '实际的乙烯基正离子 C1=C2 键长、C1–C2–C3 键角为示意值。',
  ],
};
export default rx;
