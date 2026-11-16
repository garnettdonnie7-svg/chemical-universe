import type { NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, merge, vadd, vfrom, vnorm } from '../../../engine/geom.ts';
import { AR, lp3, lp3Spec } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const C1 = AR.C1;
const X: Vec3 = [1, 0, 0];
const ring = AR.ring([2, 3, 4, 5, 6]);
/* CuCl2⁻ / CuCl2: Cu with Cla (toward the aryl) and Clb, linear */
const cu = (Cu: Vec3, dl: number, dr: number): Pos => ({ Cu, Cla: vfrom(Cu, [-1, 0, 0], dl), Clb: vfrom(Cu, X, dr) });
const cuAt = (xCla: number, dCuCla: number): Pos => {
  const Cla = vfrom(C1, X, xCla);
  const Cu = vfrom(Cla, X, dCuCla);
  return { Cla, Cu, Clb: vfrom(Cu, X, 2.1) };
};
const Nlin = (d: number): Pos => ({ Na: vfrom(C1, X, 1.4), Nb: vfrom(C1, X, 1.4 + d) });
const Nbent = (dCN: number, dNN: number, ang: number): Pos => {
  const Na = vfrom(C1, X, dCN);
  return { Na, Nb: vfrom(Na, bent(X, [0, 1, 0], ang), dNN) };
};
const NgA = vadd(C1, [1.9, 2.8, 0]);
const NgB = vadd(C1, [1.5, 4.3, 0.6]);
const dN = vnorm([0.4, 0.9, 0]);
const cuLab = (t: string): NoteDef[] => [{ id: 'cu', at: 'Cu', off: [0, 1.1, 0], text: t }];
const P: Pos[] = [
  merge(ring, Nlin(1.1), cu([5.4, -2.8, 0.4], 2.12, 2.12)),
  merge(ring, Nlin(1.13), cu([5.8, -2.6, 0.4], 2.12, 2.12)),
  merge(ring, Nbent(1.42, 1.25, 60), cu([5.8, -2.6, 0.4], 2.1, 2.1)),
  merge(ring, Nbent(2.05, 1.16, 40), cu([5.8, -2.6, 0.4], 2.1, 2.1)),
  merge(ring, { Na: NgA, Nb: vfrom(NgA, dN, 1.1) }, cuAt(2.6, 2.15)),
  merge(ring, { Na: NgA, Nb: vfrom(NgA, dN, 1.1) }, cuAt(2.2, 2.4)),
  merge(ring, { Na: NgB, Nb: vfrom(NgB, dN, 1.1) }, cuAt(1.75, 3.4)),
];

const rx: Reaction = {
  id: 'sandmeyer',
  module: 'substitution',
  netCharge: 0,
  equation: 'C₆H₅N₂⁺ + CuCl₂⁻ → C₆H₅Cl + N₂ + CuCl',
  view: { target: [2.8, 0.6, 0.2], dir: [0.15, 0.3, 1], dist: 20 },
  atoms: [...AR.atoms([2, 3, 4, 5, 6]), { id: 'Na', el: 'N' }, { id: 'Nb', el: 'N' }, { id: 'Cu', el: 'Cu' }, { id: 'Cla', el: 'Cl' }, { id: 'Clb', el: 'Cl' }],
  bonds: [...AR.bonds([2, 3, 4, 5, 6]), { a: 'C1', b: 'Na', o: 1 }, { a: 'Na', b: 'Nb', o: 3 }, { a: 'Cu', b: 'Cla', o: 1 }, { a: 'Cu', b: 'Clb', o: 1 }, { a: 'C1', b: 'Cla', o: 0 }],
  centers: AR.centers,
  lps: [
    { id: 'nA', atom: 'Na', opp: ['C1', 'Nb'], on: 0 },
    { id: 'nB', atom: 'Nb', away: 'Na', ang: 0 },
    { id: 'nR', atom: 'Nb', away: 'Na', ang: 75, az: 90, hint: [0, 0, 1], e: 1, on: 0 },
    { id: 'rA', atom: 'C1', away: 'C4', ang: 0, e: 1, on: 0 },
    // the d electron given away by Cu(I): only the start point of the SET arrow (never drawn as a dot)
    { id: 'cuE', atom: 'Cu', dir: [0, 1, 0], e: 1, on: 0 },
    ...lp3('Cla', 'Cu', [0, 1, 0]),
    ...lp3('Clb', 'Cu', [0, 1, 0]),
  ],
  orbitals: [
    {
      id: 'set',
      lobes: [
        { at: 'Na', dir: [0, 1, 0], len: 0.8, w: 0.5, ph: 1 }, { at: 'Na', dir: [0, -1, 0], len: 0.8, w: 0.5, ph: -1 },
        { at: 'Nb', dir: [0, 1, 0], len: 0.8, w: 0.5, ph: -1 }, { at: 'Nb', dir: [0, -1, 0], len: 0.8, w: 0.5, ph: 1 },
        { at: 'Cu', toward: 'Nb', len: 0.9, w: 0.6, ph: 1 },
      ],
      nodes: [{ between: ['Na', 'Nb'], f: 0.5, r: 0.5 }],
    },
    { id: 'cn', lobes: [{ between: ['C1', 'Na'], w: 0.5, ph: 1 }, { at: 'Nb', away: 'Na', len: 0.8, w: 0.5, ph: 1 }] },
    {
      id: 'arR',
      lobes: [{ at: 'C1', away: 'C4', len: 1.1, w: 0.62, ph: 1 }, { at: 'Cla', toward: 'C1', len: 0.75, w: 0.5, ph: 1 }, { at: 'Cla', toward: 'Cu', len: 0.5, w: 0.36, ph: -1 }],
      nodes: [{ between: ['Cla', 'Cu'], f: 0.5, r: 0.55 }],
    },
    AR.orb.aro(),
  ],
  arrows: [
    { id: 'y1', from: { lp: 'cuE' }, to: { atom: 'Nb' }, half: true, side: [1, 0, 0] },
    { id: 'y2', from: { bond: ['Na', 'Nb'] }, to: { atom: 'Na', off: [-0.1, 0.55, 0] }, side: [0, 1, 0], bend: 0.35 },
    { id: 'y3', from: { bond: ['C1', 'Na'] }, to: { atom: 'C1', off: [0.25, -0.5, 0] }, half: true, side: [0, -1, 0], bend: 0.35 },
    { id: 'y4', from: { bond: ['C1', 'Na'] }, to: { bond: ['Na', 'Nb'] }, half: true, side: [0, 1, 0], bend: 0.35 },
    { id: 'y5', from: { lp: 'nR' }, to: { bond: ['Na', 'Nb'] }, half: true, side: [0, 0, 1] },
    { id: 'y6', from: { lp: 'rA' }, to: { bond: ['C1', 'Cla'] }, half: true, side: [0, 1, 0] },
    { id: 'y7', from: { bond: ['Cu', 'Cla'] }, to: { bond: ['C1', 'Cla'] }, half: true, side: [0, 1, 0], bend: 0.4 },
    { id: 'y8', from: { bond: ['Cu', 'Cla'] }, to: { atom: 'Cu' }, half: true, side: [0, -1, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], q: { Na: '+', Cu: '−' }, arrows: ['y1', 'y2'], orbs: ['set'], notes: cuLab('Cu(I)'), ep: 0,
      text: '苯重氮盐与 CuCl₂⁻（CuCl 溶于浓盐酸）。Cu(I)（d¹⁰）是单电子还原剂。',
      orb: 'Cu(I) 给出一个电子，进入 ArN₂⁺ 的 π*(N≡N) 轨道（两个 N 之间有节面；铜的 d 轨道只作示意）。',
    },
    {
      title: '单电子转移（TS1‡）', ts: true, pos: P[1], bonds: { 'Na-Nb': 2.5 }, q: { Na: 'δ+', Cu: 'δ−' }, arrows: ['y1', 'y2'], orbs: ['set'], notes: cuLab('Cu(I)'), ep: 0.15,
      text: '电子从 Cu(I) 转移到重氮离子（单电子转移, SET），鱼钩箭头表示单个电子。',
    },
    {
      title: '芳基重氮自由基（ArN=N•）', pos: P[2], bonds: { 'Na-Nb': 2 }, lp: { nA: 1, nR: 1 }, q: { Nb: '•' }, arrows: ['y3', 'y4', 'y5'], orbs: ['cn'], notes: cuLab('Cu(II)'), radicals: ['Nb'], exceptions: { Nb: 'radical' }, ep: 0.3,
      text: '得到 Ar–N=N• 和 Cu(II)Cl₂。Ar–N=N• 极不稳定，迅速放出 N₂。',
      orb: 'C–N σ 键的两个电子均裂：一个留在苯环 C1 上（形成 σ 自由基），另一个与 N 上的单电子一起形成 N≡N 的第三个键。',
    },
    {
      title: '放出 N₂（TS2‡）', ts: true, pos: P[3], bonds: { 'C1-Na': 0.5, 'Na-Nb': 2.5 }, lp: { nR: 0.4, rA: 0.4 }, q: { C1: 'δ•', Nb: 'δ•' }, arrows: ['y3', 'y4', 'y5'], orbs: ['cn'], notes: cuLab('Cu(II)'), ep: 0.45,
      text: 'C–N 键均裂，生成芳基自由基与 N₂。',
    },
    {
      title: '芳基自由基（Ar•）', pos: P[4], bonds: { 'C1-Na': 0, 'Na-Nb': 3 }, lp: { nR: 0, rA: 1 }, lpSpec: { nA: { away: 'Nb', ang: 0 } }, q: { C1: '•' }, arrows: ['y6', 'y7', 'y8'], orbs: ['arR'], notes: cuLab('Cu(II)'), radicals: ['C1'], exceptions: { C1: 'radical' }, ep: 0.6,
      text: 'Ar• 从 Cu(II)Cl₂ 上夺取一个 Cl 原子，生成 ArCl，Cu(II) 还原为 Cu(I)。',
      orb: 'Ar• 的 SOMO（环平面内 sp² 轨道）与 Cu–Cl 键在 Cl 端的轨道重叠（Cu 与 Cl 之间有节面，示意），Cl 原子转移到芳基上。',
    },
    {
      title: 'Cl 原子转移（TS3‡）', ts: true, pos: P[5], bonds: { 'C1-Cla': 0.5, 'Cu-Cla': 0.5 }, lp: { rA: 0.4 }, q: { C1: 'δ•', Cla: 'δ•' }, arrows: ['y6', 'y7', 'y8'], orbs: ['arR'], notes: cuLab('Cu(II)→Cu(I)'), ep: 0.76,
      text: 'C–Cl 键形成、Cu–Cl 键断裂，同时进行。',
    },
    {
      title: '产物（Products）', pos: P[6], bonds: { 'C1-Cla': 1, 'Cu-Cla': 0 }, lp: { rA: 0 }, lpSpec: lp3Spec('Cla', 'C1', [0, 1, 0]), orbs: ['aro'], notes: cuLab('Cu(I)'), ep: 1,
      text: '得到氯苯、N₂，CuCl 再生（实际常用化学计量的铜盐）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.4, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.15, E: 0.55, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.3, E: 0.45, type: 'I', label: 'ArN₂•' },
      { id: 'TS2', x: 0.45, E: 0.52, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.6, E: 0.2, type: 'I', label: 'Ar•' },
      { id: 'TS3', x: 0.76, E: 0.28, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'cu', label: '铜盐（Copper salt）', def: 0,
      options: [
        { label: 'CuCl（本例）', text: '得到氯苯。' },
        { label: 'CuBr', dE: { TS3: -0.02, P: 0.02 }, text: '得到溴苯。' },
        { label: 'CuCN', dE: { TS3: 0.04 }, text: '得到苯甲腈（ArCN）。' },
        { label: '无铜（水中加热）', dE: { TS1: 0.4 }, text: '没有 Cu(I) 时不能发生单电子转移，重氮盐在水中加热主要经芳基正离子生成苯酚。', jump: 'sn1-ar' },
      ],
    },
    {
      id: 'mech', label: 'Cl 转移的写法', def: 0,
      options: [
        { label: 'Cl 原子直接转移（本例）', text: 'Ar• 从 Cu(II)Cl₂ 上直接夺取 Cl 原子，Cu(II) 还原为 Cu(I)。' },
        { label: '经 Ar–Cu(III) 中间体', dE: { TS3: 0.03 }, text: '另一种观点：Ar• 先与 Cu(II) 结合成 Ar–Cu(III)Cl₂，再还原消除得到 ArCl 与 Cu(I)。两种写法的产物相同，细节存在争议（图中能量差仅为示意）。' },
      ],
    },
  ],
  caveats: [
    '存在争议：Cl 从铜转移到芳基的方式（直接原子转移，或经 Ar–Cu(III) 中间体）。本动画按主流教材的自由基–原子转移写法。',
    'Ar–N=N• 可能非常短寿，电子转移与 N₂ 的放出也可能协同发生。',
    '铜的 d 轨道和价态变化只作示意；Lewis 形式电荷对过渡金属不适用，图中只标注铜的氧化态（Cu(I)/Cu(II)）。CuCl₂⁻ 中 Cu 的“−”只是整个离子电荷的记账位置。哪一步决速待核实。',
  ],
};
export default rx;
