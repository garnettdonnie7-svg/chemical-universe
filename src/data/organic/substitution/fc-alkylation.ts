import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, merge, tet3, vadd, vfrom, vlerp, vmul, vnorm } from '../../../engine/geom.ts';
import { AL, AR, RING, avgPos } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const { dUp, dDn } = RING;
const C1 = AR.C1;
const ring = AR.ring([2, 3, 4, 5, 6]);
const Y: Vec3 = [0, 1, 0];
const W0: Vec3 = [-0.6, 6.6, 0];
const aD = vnorm([1, -0.3, 0]);
const e1 = vnorm([0.6, 0.55, 0.58]);
const e2 = vnorm([0.7, -0.3, 0.65]);
const sb = tet3([-1, 0, 0], Y, 0);
const sa = tet3([1, 0, 0], [0, -1, 0], 0);
const sbC = sb[1][2] > 0 ? sb[1] : sb[2];
const sbH = sb[1][2] > 0 ? sb[2] : sb[1];
const saP = sa[1][2] > 0 ? sa[1] : sa[2];
const saM = sa[1][2] > 0 ? sa[2] : sa[1];
/* 1-chloropropane: Ca (CH2Cl), Cb (CH2, its H Hb1 antiperiplanar to Cl and later migrating), Cc (CH3) */
function propyl(dCl: number): Pos {
  const p: Pos = { Cb: W0, Ca: vadd(W0, [1.53, 0, 0]) };
  p.Hb1 = vfrom(p.Cb, sb[0], 1.09);
  p.Cc = vfrom(p.Cb, sbC, 1.53);
  p.Hb2 = vfrom(p.Cb, sbH, 1.09);
  p.Cl0 = vfrom(p.Ca, sa[0], dCl);
  p.Ha1 = vfrom(p.Ca, saP, 1.09);
  p.Ha2 = vfrom(p.Ca, saM, 1.09);
  tet3(sbC, Y, 0).forEach((d, k) => (p['Hc' + (k + 1)] = vfrom(p.Cc, d, 1.09)));
  return p;
}
/* isopropyl cation / isopropyl group: axis = unit from Cb toward the ring (C1); m = sp3 character at Cb */
function iso(Cb: Vec3, axis: Vec3, m: number, dC: number): Pos {
  const [U, V, W] = basis(vmul(axis, -1), [1, 1, 0]);
  const s8 = Math.sqrt(8 / 9);
  const o: Pos = { Cb };
  const dir = (k: number) => {
    const g = 120 * k * D2R;
    const sl = vadd(vmul(V, Math.cos(g)), vmul(W, Math.sin(g)));
    return vnorm(vlerp(sl, vadd(vmul(U, 1 / 3), vmul(sl, s8)), m));
  };
  const dA = dir(0);
  const dH = dir(1);
  const dCc = dir(2);
  o.Ca = vfrom(Cb, dA, dC);
  o.Hb2 = vfrom(Cb, dH, 1.09);
  o.Cc = vfrom(Cb, dCc, dC);
  const ta = tet3(dA, Y, 0);
  o.Hb1 = vfrom(o.Ca, ta[0], 1.09);
  o.Ha1 = vfrom(o.Ca, ta[1], 1.09);
  o.Ha2 = vfrom(o.Ca, ta[2], 1.09);
  tet3(dCc, Y, 0).forEach((d, k) => (o['Hc' + (k + 1)] = vfrom(o.Cc, d, 1.09)));
  return o;
}
const at = (d: Vec3, dist: number, m: number) => {
  const a = vnorm(d);
  const Cb = vfrom(C1, a, dist);
  return iso(Cb, vmul(a, -1), m, 1.52);
};
const [H1a, H1t, H1c] = AR.H1;
const G = AL.grp;
const pre0 = propyl(1.8);
const pre1 = propyl(1.92);
const K3 = merge(ring, { H1: H1a }, iso(W0, [0, -1, 0], 0, 1.48), G(vfrom(pre0.Ca, sa[0], 3.4), aD, 2.15, 1));
const K1 = merge(ring, { H1: H1a }, pre1, G(pre1.Cl0, aD, 2.35, 0.85));
const K2 = merge(avgPos(K1, K3, 0.5), { Hb1: vadd(vlerp(pre0.Cb, pre0.Ca, 0.5), [0, 0.95, 0]) }, G(vfrom(pre0.Ca, sa[0], 2.5), aD, 2.2, 0.95));
const K0 = merge(ring, { H1: H1a }, pre0, G(pre0.Cl0, aD, 3.2, 0));
const P: Pos[] = [
  K0, K1, K2, K3,
  merge(ring, { H1: H1a }, at([0.25, 1, 0], 3.0, 0.1), G([5.9, 3.4, 1.8], e1, 2.15, 1)),
  merge(ring, { H1: H1t }, at([0.45, 0.9, 0], 2.1, 0.45), G([5.9, 3.4, 1.8], e1, 2.15, 1)),
  merge(ring, { H1: H1c }, at(dUp, 1.54, 1), G([5.6, -1.6, 2.2], e1, 2.15, 1)),
  merge(ring, { H1: H1c }, at(dUp, 1.54, 1), G(vfrom(H1c, dDn, 2.3), e2, 2.15, 1)),
  merge(ring, { H1: vfrom(C1, dDn, 1.42) }, at([0.8, 0.6, 0], 1.53, 1), G(vfrom(C1, dDn, 3.02), e2, 2.5, 0.6)),
  merge(ring, { H1: vfrom(C1, dDn, 3.33) }, at([1, 0, 0], 1.52, 1), G(vfrom(C1, dDn, 4.6), e2, 3.8, 0)),
];
const qW = { ...AR.qW, Al: '−' };
const CAT = { Cb: 'carbocation' as const };

const rx: Reaction = {
  id: 'fc-alkylation',
  module: 'substitution',
  netCharge: 0,
  equation: 'C₆H₆ + CH₃CH₂CH₂Cl →(AlCl₃) C₆H₅CH(CH₃)₂（异丙苯，重排产物）+ HCl',
  view: { target: [1.6, 2.8, 0.4], dir: [0.2, 0.25, 1], dist: 23 },
  atoms: [
    ...AR.atoms([1, 2, 3, 4, 5, 6]),
    { id: 'Ca', el: 'C' }, { id: 'Cb', el: 'C' }, { id: 'Cc', el: 'C' }, { id: 'Ha1', el: 'H' }, { id: 'Ha2', el: 'H' }, { id: 'Hb1', el: 'H' }, { id: 'Hb2', el: 'H' },
    { id: 'Hc1', el: 'H' }, { id: 'Hc2', el: 'H' }, { id: 'Hc3', el: 'H' },
    ...AL.atoms,
  ],
  bonds: [
    ...AR.bonds([1, 2, 3, 4, 5, 6]),
    { a: 'Ca', b: 'Cb', o: 1 }, { a: 'Cb', b: 'Cc', o: 1 }, { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, { a: 'Ca', b: 'Hb1', o: 0 },
    { a: 'Ca', b: 'Ha1', o: 1 }, { a: 'Ca', b: 'Ha2', o: 1 }, { a: 'Cc', b: 'Hc1', o: 1 }, { a: 'Cc', b: 'Hc2', o: 1 }, { a: 'Cc', b: 'Hc3', o: 1 },
    { a: 'Ca', b: 'Cl0', o: 1 }, { a: 'C1', b: 'Cb', o: 0 }, { a: 'Cl0', b: 'H1', o: 0 },
    ...AL.bonds,
  ],
  centers: AR.centers,
  lps: [
    { id: 'cA', atom: 'Cl0', toward: 'Al' },
    { id: 'cB', atom: 'Cl0', tet: ['Ca', 'Al'], k: 0 },
    { id: 'cC', atom: 'Cl0', tet: ['Ca', 'Al'], k: 1 },
    { id: 'cD', atom: 'Cl0', toward: 'Ca', on: 0 },
    ...AL.lps(),
  ],
  orbitals: [
    {
      id: 'shift',
      lobes: [
        { between: ['Cb', 'Hb1'], w: 0.5, ph: 1 }, { at: 'Ca', away: 'Cl0', len: 0.9, w: 0.55, ph: 1 }, { at: 'Ca', toward: 'Cl0', len: 0.5, w: 0.36, ph: -1 },
        { at: 'Cl0', toward: 'Ca', len: 0.6, w: 0.42, ph: 1 }, { at: 'Cl0', away: 'Ca', len: 0.85, w: 0.52, ph: -1 },
      ],
      nodes: [{ between: ['Ca', 'Cl0'], f: 0.45, r: 0.65 }],
    },
    { id: 'pCb', lobes: [{ at: 'Cb', toward: 'C1', len: 1.25, w: 0.75, ph: 1 }, { at: 'Cb', away: 'C1', len: 1.25, w: 0.75, ph: -1 }] },
    AR.orb.homo(), AR.orb.wh(), AR.orb.ch('H1'), AR.orb.aro(),
  ],
  arrows: [
    { id: 'a1', from: { lp: 'cA' }, to: { atom: 'Al' }, side: [0, 0, 1] },
    { id: 'a2', from: { bond: ['Cb', 'Hb1'] }, to: { atom: 'Ca' }, side: [0, 1, 0], bend: 0.5 },
    { id: 'a3', from: { bond: ['Ca', 'Cl0'] }, to: { atom: 'Cl0' }, side: [0, 0, 1], bend: 0.5 },
    { id: 'a4', from: { bond: ['C1', 'C2'], off: [0, 0.38, 0] }, to: { atom: 'Cb' }, side: [0.3, 0, 1] },
    { id: 'a5', from: { lp: 'cD' }, to: { atom: 'H1' }, side: [0, 0, 1] },
    { id: 'a6', from: { bond: ['C1', 'H1'] }, to: { bond: ['C1', 'C2'], off: [0, -0.25, 0] }, side: [0.4, -0.5, 0.8], bend: 0.45 },
    { id: 'a7', from: { bond: ['Al', 'Cl0'] }, to: { atom: 'Al' }, side: [0, 0, -1], bend: 0.5 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], arrows: ['a1'], exceptions: { Al: 'electron-deficient' }, ep: 0,
      text: '苯、1-氯丙烷与 Lewis 酸 AlCl₃。AlCl₃ 的空轨道接受 Cl 的孤对电子。',
    },
    {
      title: 'Cl→Al 配位（TSa‡）', ts: true, pos: avgPos(P[0], P[1], 0.5), bonds: { 'Cl0-Al': 0.5 }, lp: { cA: 0.5 }, q: { Cl0: 'δ+', Al: 'δ−' }, arrows: ['a1'], ep: 0.08,
      text: 'Cl 的孤对电子进入 Al 的空轨道，Cl···Al 键部分形成。Lewis 酸–碱配位的能垒很低（示意）。',
    },
    {
      title: 'Lewis 酸配位（Complexation）', pos: P[1], bonds: { 'Cl0-Al': 1 }, lp: { cA: 0 }, q: { Cl0: '+', Al: '−' }, arrows: ['a2', 'a3'], orbs: ['shift'], ep: 0.16,
      text: '生成 R–Cl⁺–AlCl₃⁻ 络合物，C–Cl 键被削弱。伯碳正离子极不稳定，C–Cl 断裂时相邻 C–H 的氢带着电子对同步迁移（1,2-氢迁移, 1,2-hydride shift）。',
      orb: '迁移的 C–H σ 键与正在断裂的 C–Cl 键反式共平面（antiperiplanar）：σ(C–H) 与 σ*(C–Cl) 在 Cα 背面的一叶同相重叠（C 与 Cl 之间有节面），所以氢迁移与 C–Cl 断裂可以同步进行。',
    },
    {
      title: '离解与氢迁移（TSₛ‡）', ts: true, pos: P[2], bonds: { 'Ca-Cl0': 0.5, 'Cb-Hb1': 0.5, 'Ca-Hb1': 0.5 }, lp: { cD: 0.4 }, q: { Ca: 'δ+', Cb: 'δ+', Al: '−' }, arrows: ['a2', 'a3'], orbs: ['shift'], ep: 0.27,
      text: 'H 处在 Cα 与 Cβ 之间的桥连位置，C–Cl 键接近断开，正电荷移向中间的碳。',
    },
    {
      title: '仲碳正离子（Isopropyl cation）', pos: P[3], bonds: { 'Ca-Cl0': 0, 'Cb-Hb1': 0, 'Ca-Hb1': 1 }, lp: { cD: 1 }, q: { Cb: '+', Al: '−' }, orbs: ['pCb'], exceptions: CAT, ep: 0.38,
      text: '得到更稳定的异丙基正离子（仲碳）和 AlCl₄⁻。原来的 CH₂Cl 变成了甲基，碳骨架连接方式改变（重排, rearrangement）。',
      orb: '碳正离子为 sp² 平面，空 p 轨道垂直于取代基平面；两个甲基的 C–H 键通过超共轭稳定正电荷，所以仲碳正离子比伯碳正离子稳定得多。',
    },
    {
      title: 'π 电子进攻（π attack）', pos: P[4], q: { Cb: '+', Al: '−' }, arrows: ['a4'], orbs: ['homo', 'pCb'], exceptions: CAT, ep: 0.45,
      text: '苯的 C1=C2 π 电子对进攻碳正离子的中心碳。',
      orb: '芳环 HOMO 在 C1 上的一叶与碳正离子空 p 轨道（LUMO）朝向苯环的一叶同相重叠。',
    },
    {
      title: '过渡态 1（TS1‡，决速步）', ts: true, pos: P[5], bonds: { 'C1-Cb': 0.5, 'C1-C2': 1.5 }, q: { Cb: 'δ+', '@ring': 'δ+', Al: '−' }, arrows: ['a4'], orbs: ['homo', 'pCb'], ep: 0.52,
      text: 'C–C 键部分形成，芳香性开始丧失。',
    },
    {
      title: 'σ 络合物（Wheland 中间体）', pos: P[6], bonds: { 'C1-Cb': 1, ...AR.wh }, q: qW, orbs: ['wh'], ep: 0.66,
      text: 'C1 同时连 H 和异丙基，正电荷离域在 C2、C4、C6。',
      orb: AR.whText,
    },
    {
      title: '去质子化（Deprotonation）', pos: P[7], lpSpec: { cD: { toward: 'H1' }, cB: { tet: ['Al', 'H1'], k: 0 }, cC: { tet: ['Al', 'H1'], k: 1 } }, q: qW, arrows: ['a5', 'a6', 'a7'], orbs: ['ch'], ep: 0.71,
      text: 'AlCl₄⁻ 的一个 Cl 夺取 C1 上的 H；C1–H 电子对流回环中；Al–Cl 键的电子对回到 Al，AlCl₃ 再生。',
      orb: AR.chText,
    },
    {
      title: '过渡态 2（TS2‡）', ts: true, pos: P[8], bonds: { 'C1-H1': 0.5, 'Cl0-H1': 0.5, 'Cl0-Al': 0.5, 'C1-C2': 1.5 }, lp: { cD: 0.4, cA: 0.4 }, q: { '@pd': 'δ+', Cl0: 'δ−', Al: 'δ−' }, arrows: ['a5', 'a6', 'a7'], orbs: ['ch'], ep: 0.78,
      text: 'H 转移到 Cl，同时 Cl 离开 Al。',
    },
    {
      title: '产物（Products）', pos: P[9], bonds: { 'C1-H1': 0, 'Cl0-H1': 1, 'Cl0-Al': 0, ...AR.kek }, lp: { cD: 0, cA: 1 }, lpSpec: { cB: { tet: ['H1', 'Al'], k: 0 }, cC: { tet: ['H1', 'Al'], k: 1 } }, orbs: ['aro'], exceptions: { Al: 'electron-deficient' }, ep: 1,
      text: '得到异丙苯（cumene）、HCl，AlCl₃ 再生。主产物是重排后的异丙苯，而不是正丙苯。',
      orb: AR.aroText,
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.4, type: 'R', label: '反应物' },
      { id: 'TSa', x: 0.08, E: 0.45, type: 'TS', label: '‡' },
      { id: 'Ia', x: 0.16, E: 0.32, type: 'I', label: '络合物' },
      { id: 'TSs', x: 0.27, E: 0.72, type: 'TS', label: 'TSₛ‡' },
      { id: 'Ib', x: 0.38, E: 0.55, type: 'I', label: '仲 C⁺' },
      { id: 'TS1', x: 0.52, E: 0.86, type: 'TS', label: 'TS1‡' },
      { id: 'I', x: 0.66, E: 0.6, type: 'I', label: 'σ 络合物' },
      { id: 'TS2', x: 0.78, E: 0.66, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.2, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'rx', label: '卤代烷（Alkyl halide）', def: 0,
      options: [
        { label: '1-氯丙烷（本例）', text: '伯卤代烷不生成游离伯碳正离子：在与 AlCl₃ 络合的同时发生 1,2-氢迁移，得到仲碳正离子，主产物为异丙苯（重排），正丙苯很少。' },
        { label: '2-氯丙烷', dE: { TSs: -0.12 }, text: '直接离解为异丙基正离子，无需重排，同样得到异丙苯（动画演示的仍是 1-氯丙烷的路径）。' },
        { label: '叔丁基氯', dE: { TSs: -0.22, Ib: -0.15, TS1: -0.05 }, text: '叔碳正离子稳定、不重排，得到叔丁基苯。' },
        { label: '氯甲烷', dE: { TSs: 0.15, Ib: 0.3 }, text: '甲基正离子极不稳定，进攻苯的更可能是 CH₃–Cl–AlCl₃ 络合物本身（类似 SN2 的进攻），不重排。' },
      ],
    },
    {
      id: 'ar', label: '芳环（Arene）', def: 0,
      options: [
        { label: '苯（本例）', text: '基准。' },
        { label: '异丙苯（产物）', dE: { TS1: -0.08, I: -0.08 }, text: '烷基活化芳环，产物比原料更活泼，容易多烷基化（polyalkylation）；常用大过量芳烃抑制。' },
        { label: '硝基苯', dE: { TS1: 0.4, I: 0.35 }, text: '强钝化芳环不发生傅–克烷基化。' },
        { label: '苯胺', dE: { TS1: 0.5, I: 0.45 }, text: 'NH₂ 与 AlCl₃ 络合成 −NH₂⁺–AlCl₃⁻，变成强钝化基团，反应不能进行。' },
      ],
    },
    {
      id: 't', label: '温度（Temperature）', def: 0,
      options: [
        { label: '较低温度', text: '动力学控制，产物分布由各 σ 络合物的相对稳定性决定。' },
        { label: '较高温度', dE: { P: -0.03 }, text: '傅–克烷基化可逆（脱烷基、烷基迁移），较高温度下产物分布趋向热力学更稳定的异构体（例如二烷基苯中间位异构体比例升高，待核实）。' },
      ],
    },
  ],
  caveats: [
    '存在争议：伯卤代烷与 AlCl₃ 是否生成游离伯碳正离子。主流观点认为不生成，1,2-氢迁移与 C–Cl 离解同步（或在络合物中进行）；本动画按同步迁移绘制。',
    '决速步随体系变化：对能生成稳定碳正离子的卤代烷，芳环进攻（TS1）通常决速；图中各能垒相对高低为示意。',
    '图中 Al 的形式电荷按 Lewis 结构记账（AlCl₄⁻ 中 Al 记为 −1）。',
  ],
};
export default rx;
