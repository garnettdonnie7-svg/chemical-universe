import type { Lobe, LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, merge, tet3, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { AL, AR, MX3, RING, avgPos, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const { dUp, dDn } = RING;
const C1 = AR.C1;
const ring = AR.ring([2, 3, 4, 5, 6]);
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
const e1 = vnorm([0.6, 0.55, 0.58]);
const e2 = vnorm([0.7, -0.3, 0.65]);
const A0: Vec3 = [0.6, 4.8, 0];
const G = AL.grp;
/* acyl unit: back = unit from Ck toward its third partner (Cl or C1); ang = angle of Ok / Cm from back (120 sp2, 90 linear) */
const acyl = (Ck: Vec3, back: Vec3, ang: number, dO: number): Pos => {
  const dM = bent(back, vmul(Z, -1), ang);
  const Cm = vfrom(Ck, dM, 1.48);
  const o: Pos = { Ck, Ok: vfrom(Ck, bent(back, Z, ang), dO), Cm };
  // methyl rotated (roll 60) so that its H stay clear of the AlCl3 bound to Ok in the final complex
  tet3(dM, Y, 60).forEach((d, k) => (o['Hm' + (k + 1)] = vfrom(Cm, d, 1.09)));
  return o;
};
const towardRing = (d: Vec3, dist: number, ang: number, dO: number) => {
  const a = vnorm(d);
  const Ck = vfrom(C1, a, dist);
  return acyl(Ck, vmul(a, -1), ang, dO);
};
const [H1a, H1t, H1c] = AR.H1;
const prod = towardRing(X, 1.49, 120, 1.22);
const aOk = bent(vnorm(vsub(prod.Ck, prod.Ok)), X, 120);
const ClH = vfrom(C1, dDn, 4.6);
const P: Pos[] = [
  merge(ring, { H1: H1a }, acyl(A0, X, 120, 1.19), G(vfrom(A0, X, 1.79), X, 3.0, 0)),
  merge(ring, { H1: H1a }, acyl(A0, X, 116, 1.18), G(vfrom(A0, X, 1.92), X, 2.3, 0.85)),
  merge(ring, { H1: H1a }, acyl(A0, X, 100, 1.14), G(vfrom(A0, X, 2.6), X, 2.2, 0.95)),
  merge(ring, { H1: H1a }, towardRing([0.15, 1, 0], 3.0, 90, 1.12), G([5.6, 3.6, 1.6], vnorm([0.8, 0.2, 0.55]), 2.15, 1)),
  merge(ring, { H1: H1t }, towardRing([0.45, 0.9, 0], 2.1, 104, 1.15), G([5.6, 3.6, 1.6], vnorm([0.8, 0.2, 0.55]), 2.15, 1)),
  merge(ring, { H1: H1c }, towardRing(dUp, 1.52, 120, 1.21), G([5.6, -1.6, 2.2], e1, 2.15, 1)),
  merge(ring, { H1: H1c }, towardRing(dUp, 1.52, 120, 1.21), G(vfrom(H1c, dDn, 2.3), e2, 2.15, 1)),
  merge(ring, { H1: vfrom(C1, dDn, 1.42) }, towardRing([0.8, 0.6, 0], 1.5, 120, 1.22), G(vfrom(C1, dDn, 3.02), e2, 2.5, 0.6)),
  merge(ring, { H1: vfrom(ClH, dDn, -1.27), Cl0: ClH }, prod, MX3(vfrom(prod.Ok, aOk, 3.3), vmul(aOk, -1), 0, AL.ids, 2.12)),
  merge(ring, { H1: vfrom(ClH, dDn, -1.27), Cl0: ClH }, prod, MX3(vfrom(prod.Ok, aOk, 1.92), vmul(aOk, -1), 0.85, AL.ids, 2.12)),
];
const qW = { ...AR.qW, Al: '−' };
const okRing: Record<string, LpMode> = { okA: { away: 'Ck', ang: 60, az: 0, ref: 'C1' }, okB: { away: 'Ck', ang: 60, az: 180, ref: 'C1' } };
const conj: Lobe[] = [...[1, 2, 3, 4, 5, 6].flatMap((k) => pz('C' + k, 1, 0.9, 0.56)), ...pz('Ck', 1, 0.9, 0.56), ...pz('Ok', 1, 0.8, 0.5)];
const ALX = { Al: 'electron-deficient' as const };

const rx: Reaction = {
  id: 'fc-acylation',
  module: 'substitution',
  netCharge: 0,
  equation: 'C₆H₆ + CH₃COCl + AlCl₃ → C₆H₅COCH₃·AlCl₃ + HCl（水解后得到苯乙酮）',
  view: { target: [2.2, 1.4, 0.6], dir: [0.6, 0.35, 0.75], dist: 23 },
  atoms: [...AR.atoms([1, 2, 3, 4, 5, 6]), { id: 'Ck', el: 'C' }, { id: 'Ok', el: 'O' }, { id: 'Cm', el: 'C' }, { id: 'Hm1', el: 'H' }, { id: 'Hm2', el: 'H' }, { id: 'Hm3', el: 'H' }, ...AL.atoms],
  bonds: [
    ...AR.bonds([1, 2, 3, 4, 5, 6]),
    { a: 'Ck', b: 'Ok', o: 2 }, { a: 'Ck', b: 'Cm', o: 1 }, { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
    { a: 'Ck', b: 'Cl0', o: 1 }, { a: 'C1', b: 'Ck', o: 0 }, { a: 'Cl0', b: 'H1', o: 0 }, { a: 'Ok', b: 'Al', o: 0 },
    ...AL.bonds,
  ],
  centers: AR.centers,
  lps: [
    { id: 'okA', atom: 'Ok', away: 'Ck', ang: 60, az: 0, ref: 'Cm' },
    { id: 'okB', atom: 'Ok', away: 'Ck', ang: 60, az: 180, ref: 'Cm' },
    { id: 'cA', atom: 'Cl0', toward: 'Al' },
    { id: 'cB', atom: 'Cl0', tet: ['Ck', 'Al'], k: 0 },
    { id: 'cC', atom: 'Cl0', tet: ['Ck', 'Al'], k: 1 },
    { id: 'cD', atom: 'Cl0', toward: 'Ck', on: 0 },
    ...AL.lps(),
  ],
  orbitals: [
    AR.orb.homo(),
    {
      id: 'lumoAc',
      lobes: [
        { at: 'Ck', toward: 'C1', len: 1.2, w: 0.72, ph: 1 }, { at: 'Ck', away: 'C1', len: 1.2, w: 0.72, ph: -1 },
        { at: 'Ok', par: ['Ck', 'C1'], len: 0.7, w: 0.5, ph: -1 }, { at: 'Ok', par: ['C1', 'Ck'], len: 0.7, w: 0.5, ph: 1 },
      ],
    },
    AR.orb.wh(), AR.orb.ch('H1'), { id: 'conj', lobes: conj },
  ],
  arrows: [
    { id: 'q1', from: { lp: 'cA' }, to: { atom: 'Al' }, side: [0, 0, 1] },
    { id: 'q2', from: { lp: 'okA' }, to: { bond: ['Ck', 'Ok'] }, bend: 0.4 },
    { id: 'q3', from: { bond: ['Ck', 'Cl0'] }, to: { atom: 'Cl0' }, side: [0, -1, 0], bend: 0.5 },
    { id: 'q4', from: { bond: ['C1', 'C2'], off: [0, 0.38, 0] }, to: { atom: 'Ck' }, side: [0.3, 0, 1] },
    { id: 'q5', from: { bond: ['Ck', 'Ok'] }, to: { atom: 'Ok' }, side: [0, 1, 0], bend: 0.45 },
    { id: 'q6', from: { lp: 'cD' }, to: { atom: 'H1' }, side: [0, 0, 1] },
    { id: 'q7', from: { bond: ['C1', 'H1'] }, to: { bond: ['C1', 'C2'], off: [0, -0.25, 0] }, side: [0.4, -0.5, 0.8], bend: 0.45 },
    { id: 'q8', from: { bond: ['Al', 'Cl0'] }, to: { atom: 'Al' }, side: [0, 0, -1], bend: 0.5 },
    { id: 'q9', from: { lp: 'okB' }, to: { atom: 'Al' }, side: [0, 1, 0] },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], arrows: ['q1'], exceptions: ALX, ep: 0,
      text: '苯、乙酰氯（acetyl chloride）与 AlCl₃。AlCl₃ 接受 Cl 的孤对电子。',
    },
    {
      title: 'Cl→Al 配位（TSa‡）', ts: true, pos: avgPos(P[0], P[1], 0.5), bonds: { 'Cl0-Al': 0.5 }, lp: { cA: 0.5 }, q: { Cl0: 'δ+', Al: 'δ−' }, arrows: ['q1'], ep: 0.07,
      text: 'Cl 的孤对电子进入 Al 的空轨道，Cl···Al 键部分形成。Lewis 酸–碱配位的能垒很低（示意）。',
    },
    {
      title: 'Lewis 酸配位（Complexation）', pos: P[1], bonds: { 'Cl0-Al': 1 }, lp: { cA: 0 }, q: { Cl0: '+', Al: '−' }, arrows: ['q2', 'q3'], ep: 0.14,
      text: '生成 CH₃C(O)–Cl⁺–AlCl₃⁻；C–Cl 键被削弱。羰基氧的孤对电子推向 C–O，帮助 Cl 离去。',
    },
    {
      title: '离解（TSb‡）', ts: true, pos: P[2], bonds: { 'Ck-Cl0': 0.5, 'Ck-Ok': 2.5 }, lp: { okA: 0.4, cD: 0.4 }, q: { Ck: 'δ+', Cl0: 'δ−', Al: '−' }, arrows: ['q2', 'q3'], ep: 0.24,
      text: 'C–Cl 键断裂，C–O 之间形成第三个键，CH₃–C–O 逐渐变为直线形。',
    },
    {
      title: '酰基正离子（Acylium ion）', pos: P[3], bonds: { 'Ck-Cl0': 0, 'Ck-Ok': 3 }, lp: { okA: 0, cD: 1 }, lpSpec: { okB: { away: 'Ck', ang: 0 } }, q: { Ok: '+', Al: '−' }, arrows: ['q4', 'q5'], orbs: ['homo', 'lumoAc'], ep: 0.33,
      text: 'CH₃C≡O⁺ 为直线形，正电荷可写在 O 上（C≡O⁺，各原子满足八隅体）或 C 上（C⁺=O）；这种共振稳定使酰基正离子不发生重排。苯的 π 电子随后进攻羰基碳。',
      orb: '酰基正离子的 LUMO 是 C≡O 的 π* 轨道，在碳上系数大，并垂直于 C–C–O 轴。芳环 HOMO 在 C1 上的一叶与它在碳上朝向苯环的一叶同相重叠，所以苯从侧面进攻羰基碳。',
    },
    {
      title: '过渡态 1（TS1‡，决速步）', ts: true, pos: P[4], bonds: { 'C1-Ck': 0.5, 'C1-C2': 1.5, 'Ck-Ok': 2.5 }, lp: { okA: 0.4 }, q: { Ok: 'δ+', '@ring': 'δ+', Al: '−' }, arrows: ['q4', 'q5'], orbs: ['homo', 'lumoAc'], ep: 0.47,
      text: 'C–C 键部分形成，C≡O 中的一个 π 键电子移回 O。',
    },
    {
      title: 'σ 络合物（Wheland 中间体）', pos: P[5], bonds: { 'C1-Ck': 1, 'Ck-Ok': 2, ...AR.wh }, lp: { okA: 1 }, lpSpec: okRing, q: qW, orbs: ['wh'], ep: 0.61,
      text: 'C1 同时连 H 和乙酰基，正电荷离域在 C2、C4、C6。',
      orb: AR.whText,
    },
    {
      title: '去质子化（Deprotonation）', pos: P[6], lpSpec: { cD: { toward: 'H1' }, cB: { tet: ['Al', 'H1'], k: 0 }, cC: { tet: ['Al', 'H1'], k: 1 } }, q: qW, arrows: ['q6', 'q7', 'q8'], orbs: ['ch'], ep: 0.66,
      text: 'AlCl₄⁻ 的一个 Cl 夺取 C1 上的 H，Al–Cl 键的电子对回到 Al。',
      orb: AR.chText,
    },
    {
      title: '过渡态 2（TS2‡）', ts: true, pos: P[7], bonds: { 'C1-H1': 0.5, 'Cl0-H1': 0.5, 'Cl0-Al': 0.5, 'C1-C2': 1.5 }, lp: { cD: 0.4, cA: 0.4 }, q: { '@pd': 'δ+', Cl0: 'δ−', Al: 'δ−' }, arrows: ['q6', 'q7', 'q8'], orbs: ['ch'], ep: 0.72,
      text: 'H 转移到 Cl，芳香性恢复。',
    },
    {
      title: '芳酮 + AlCl₃（Ketone）', pos: P[8], bonds: { 'C1-H1': 0, 'Cl0-H1': 1, 'Cl0-Al': 0, ...AR.kek }, lp: { cD: 0, cA: 1 }, lpSpec: { cB: { tet: ['H1', 'Al'], k: 0 }, cC: { tet: ['H1', 'Al'], k: 1 } }, arrows: ['q9'], orbs: ['conj'], exceptions: ALX, ep: 0.84,
      text: '生成苯乙酮（acetophenone）和 HCl。产物羰基氧是 Lewis 碱，会与 AlCl₃ 配位。',
      orb: '羰基的 π 体系与芳环共轭（图中所有 p 轨道上叶同相，示意共轭），羰基吸电子使芳环钝化，所以产物不会再被酰化（不发生多酰基化）。',
    },
    {
      title: 'O→Al 配位（TSc‡）', ts: true, pos: avgPos(P[8], P[9], 0.5), bonds: { 'Ok-Al': 0.5 }, lp: { okB: 0.5 }, q: { Ok: 'δ+', Al: 'δ−' }, arrows: ['q9'], ep: 0.92,
      text: '羰基氧的孤对电子进入 Al 的空轨道，O···Al 键部分形成。',
    },
    {
      title: '产物–AlCl₃ 络合物（Complex）', pos: P[9], bonds: { 'Ok-Al': 1 }, lp: { okB: 0 }, q: { Ok: '+', Al: '−' }, ep: 1,
      text: '芳酮与 AlCl₃ 形成稳定的 1:1 络合物，消耗掉 Lewis 酸，因此 AlCl₃ 需要至少 1 当量。反应后加水分解络合物，释放苯乙酮。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.4, type: 'R', label: '反应物' },
      { id: 'TSa', x: 0.07, E: 0.46, type: 'TS', label: '‡' },
      { id: 'Ia', x: 0.14, E: 0.32, type: 'I', label: '络合物' },
      { id: 'TSb', x: 0.24, E: 0.62, type: 'TS', label: '‡' },
      { id: 'Ib', x: 0.33, E: 0.5, type: 'I', label: '酰基正离子' },
      { id: 'TS1', x: 0.47, E: 0.85, type: 'TS', label: 'TS1‡' },
      { id: 'I', x: 0.61, E: 0.6, type: 'I', label: 'σ 络合物' },
      { id: 'TS2', x: 0.72, E: 0.66, type: 'TS', label: 'TS2‡' },
      { id: 'Ic', x: 0.84, E: 0.2, type: 'I', label: '酮' },
      { id: 'TSc', x: 0.92, E: 0.25, type: 'TS', label: '‡' },
      { id: 'P', x: 1, E: 0.02, type: 'P', label: '络合物' },
    ],
  },
  factors: [
    {
      id: 'cat', label: 'AlCl₃ 用量（Amount of AlCl₃）', def: 0,
      options: [
        { label: '≥ 1 当量（本例）', text: '产物芳酮的羰基氧与 AlCl₃ 牢固络合（最后一步），消耗 Lewis 酸，所以需要至少 1 当量；反应后用水处理释放产物。' },
        { label: '催化量', dE: { TSb: 0.15, Ib: 0.1 }, text: 'AlCl₃ 被产物络合后不能循环，只有少量原料能转化（图中示意为生成酰基正离子变难）。' },
      ],
    },
    {
      id: 'ar', label: '芳环（Arene）', def: 0,
      options: [
        { label: '苯（本例）', text: '基准。' },
        { label: '苯乙酮（产物）', dE: { TS1: 0.3, I: 0.28 }, text: '酰基与环共轭、强吸电子，产物比原料钝化得多，所以不发生多酰基化（与烷基化相反）。' },
        { label: '苯甲醚', dE: { TS1: -0.2, I: -0.18 }, text: '活化芳环；酰基正离子与 AlCl₃ 络合物体积较大，主要得到对位产物。' },
        { label: '硝基苯', dE: { TS1: 0.42, I: 0.4 }, text: '强钝化芳环不发生傅–克酰基化；硝基苯甚至可以作为这类反应的溶剂。' },
      ],
    },
    {
      id: 'cmp', label: '与烷基化对比', def: 0,
      options: [
        { label: '乙酰氯（本例）', text: '酰基正离子由 C≡O⁺ 共振稳定，不重排。' },
        { label: '伯卤代烷', dE: { TSb: 0.08 }, text: '烷基化时伯碳会发生重排；酰化不重排，所以“先酰化、再还原（Clemmensen 或 Wolff–Kishner 还原）”可以得到直链烷基苯。', jump: 'fc-alkylation' },
      ],
    },
  ],
  caveats: [
    '亲电试剂的形式存在讨论：常写作游离的酰基正离子（acylium ion）；也有观点认为许多条件下反应物种是 RCOCl–AlCl₃ 络合物本身。本动画采用酰基正离子写法。',
    '酰氯也可能先以羰基氧与 AlCl₃ 配位；图中画成以 Cl 配位并离解。',
    '图中 Al 的形式电荷按 Lewis 结构记账（AlCl₄⁻ 中 Al 记为 −1）。',
  ],
};
export default rx;
