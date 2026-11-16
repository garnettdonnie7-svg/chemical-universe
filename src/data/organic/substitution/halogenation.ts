import type { LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { merge, vfrom, vmul, vnorm } from '../../../engine/geom.ts';
import { AR, MX3, RING, avgPos, lp3 } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const { dUp, dDn } = RING;
const C1 = AR.C1;
const ring = AR.ring([2, 3, 4, 5, 6]);
const FX = ['Fe', 'Bx1', 'Bx2', 'Bx3'];
const Fdir = vnorm([0.964, -0.263, 0]);
const e1 = vnorm([0.6, 0.55, 0.58]);
const e2 = vnorm([0.7, -0.3, 0.65]);
const fe = (F: Vec3, a: Vec3, m: number) => MX3(F, a, m, FX, 2.3);
/* Br–Br–FeBr3 stack above C1: dA = C1···Bra, dAB = Br–Br, dF = Brb···Fe, m = FeBr3 pyramidalisation */
const stk = (dA: number, dAB: number, dF: number, m: number): Pos => {
  const Bra = vfrom(C1, dUp, dA);
  const Brb = vfrom(C1, dUp, dA + dAB);
  return merge<Pos>({ Bra, Brb }, fe(vfrom(Brb, Fdir, dF), vmul(Fdir, -1), m));
};
/* FeBr4⁻ (Brb + FeBr3) placed with Brb at a point, Fe along e */
const grp = (Brb: Vec3, e: Vec3, dF: number, m: number): Pos => merge<Pos>({ Brb }, fe(vfrom(Brb, e, dF), vmul(e, -1), m));
const [H1a, H1t, H1c] = AR.H1;
const BrW = vfrom(C1, dUp, 1.97);
const P: Pos[] = [
  merge(ring, { H1: H1a }, stk(4.3, 2.28, 3.3, 0)),
  merge(ring, { H1: H1a }, stk(3.6, 2.36, 2.45, 0.85)),
  merge(ring, { H1: H1a }, stk(3.0, 2.4, 2.42, 0.88)),
  merge(ring, { H1: H1t }, stk(2.35, 2.75, 2.38, 0.95)),
  merge(ring, { H1: H1c, Bra: BrW }, grp([5.4, 0.4, 2.2], e1, 2.33, 1)),
  merge(ring, { H1: H1c, Bra: BrW }, grp(vfrom(H1c, dDn, 2.25), e2, 2.33, 1)),
  merge(ring, { H1: vfrom(C1, dDn, 1.45), Bra: vfrom(C1, [0.8, 0.6, 0], 1.93) }, grp(vfrom(C1, dDn, 3.07), e2, 2.6, 0.6)),
  merge(ring, { H1: vfrom(C1, dDn, 3.29), Bra: vfrom(C1, [1, 0, 0], 1.89) }, grp(vfrom(C1, dDn, 4.7), e2, 4.0, 0)),
];
const awayC: Record<string, LpMode> = {};
[0, 120, 240].forEach((az, i) => (awayC['ba' + (i + 1)] = { away: 'C1', ang: 70.5, az, hint: [0, 0, 1] }));
const qL = { Brb: '+', Fe: '−' };
const qW = { ...AR.qW, Fe: '−' };
const FE_EXC = { Fe: 'metal' as const };

const rx: Reaction = {
  id: 'halogenation',
  module: 'substitution',
  netCharge: 0,
  equation: 'C₆H₆ + Br₂ →(FeBr₃) C₆H₅Br + HBr（FeBr₃ 再生）',
  view: { target: [2.4, 1.6, 0.4], dir: [0.2, 0.3, 1], dist: 23 },
  atoms: [...AR.atoms([1, 2, 3, 4, 5, 6]), { id: 'Bra', el: 'Br' }, { id: 'Brb', el: 'Br' }, { id: 'Fe', el: 'Fe' }, { id: 'Bx1', el: 'Br' }, { id: 'Bx2', el: 'Br' }, { id: 'Bx3', el: 'Br' }],
  bonds: [
    ...AR.bonds([1, 2, 3, 4, 5, 6]),
    { a: 'C1', b: 'Bra', o: 0 }, { a: 'Bra', b: 'Brb', o: 1 }, { a: 'Brb', b: 'Fe', o: 0 }, { a: 'Brb', b: 'H1', o: 0 },
    { a: 'Fe', b: 'Bx1', o: 1 }, { a: 'Fe', b: 'Bx2', o: 1 }, { a: 'Fe', b: 'Bx3', o: 1 },
  ],
  centers: AR.centers,
  lps: [
    ...[0, 120, 240].map((az, i) => ({ id: 'ba' + (i + 1), atom: 'Bra', away: 'Brb', ang: 70.5, az, hint: [0, 0, 1] as Vec3 })),
    { id: 'bA', atom: 'Brb', toward: 'Fe' },
    { id: 'bB', atom: 'Brb', tet: ['Bra', 'Fe'], k: 0 },
    { id: 'bC', atom: 'Brb', tet: ['Bra', 'Fe'], k: 1 },
    { id: 'bD', atom: 'Brb', toward: 'Bra', on: 0 },
    ...lp3('Bx1', 'Fe'), ...lp3('Bx2', 'Fe'), ...lp3('Bx3', 'Fe'),
  ],
  orbitals: [
    AR.orb.homo(),
    {
      id: 'sigBr',
      lobes: [
        { at: 'Bra', away: 'Brb', len: 1.1, w: 0.64, ph: 1 }, { at: 'Bra', toward: 'Brb', len: 0.55, w: 0.38, ph: -1 },
        { at: 'Brb', toward: 'Bra', len: 0.55, w: 0.38, ph: 1 }, { at: 'Brb', away: 'Bra', len: 0.8, w: 0.5, ph: -1 },
      ],
      nodes: [{ between: ['Bra', 'Brb'], f: 0.5, r: 0.75 }],
    },
    AR.orb.wh(), AR.orb.ch('H1'), AR.orb.aro(),
  ],
  arrows: [
    { id: 'h1', from: { lp: 'bA' }, to: { atom: 'Fe' }, side: [0, 0, 1] },
    { id: 'h2', from: { bond: ['C1', 'C2'], off: [0, 0.38, 0] }, to: { atom: 'Bra' }, side: [0.3, 0, 1] },
    { id: 'h3', from: { bond: ['Bra', 'Brb'] }, to: { atom: 'Brb' }, side: [0, 0, 1], bend: 0.5 },
    { id: 'h4', from: { lp: 'bD' }, to: { atom: 'H1' }, side: [0, 0, 1] },
    { id: 'h5', from: { bond: ['C1', 'H1'] }, to: { bond: ['C1', 'C2'], off: [0, -0.25, 0] }, side: [0.4, -0.5, 0.8], bend: 0.45 },
    { id: 'h6', from: { bond: ['Fe', 'Brb'] }, to: { atom: 'Fe' }, side: [0, 0, -1], bend: 0.5 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], arrows: ['h1'], exceptions: FE_EXC, ep: 0,
      text: '苯、Br₂ 与 Lewis 酸 FeBr₃。Br₂ 本身亲电性不足以进攻苯；FeBr₃ 的空轨道接受 Br 的孤对电子（Lewis 酸–碱配位）。',
    },
    {
      title: 'Br→Fe 配位（TSa‡）', ts: true, pos: avgPos(P[0], P[1], 0.5), bonds: { 'Brb-Fe': 0.5 }, lp: { bA: 0.5 }, q: { Brb: 'δ+', Fe: 'δ−' }, arrows: ['h1'], ep: 0.1,
      text: 'Br 的孤对电子进入 Fe 的空轨道，Br···Fe 键部分形成。Lewis 酸–碱配位的能垒很低（示意）。',
    },
    {
      title: 'Lewis 酸活化（Activation）', pos: P[1], bonds: { 'Brb-Fe': 1 }, lp: { bA: 0 }, q: qL, exceptions: FE_EXC, ep: 0.2,
      text: '生成 Br–Br⁺–FeBr₃⁻ 络合物：Br–Br 键被拉长并强烈极化，远离 Fe 的 Br（Bra）成为亲电中心。',
    },
    {
      title: 'π 电子进攻（π attack）', pos: P[2], q: qL, arrows: ['h2', 'h3'], orbs: ['homo', 'sigBr'], exceptions: FE_EXC, ep: 0.3,
      text: '苯 C1=C2 的 π 电子对进攻末端 Br；Br–Br 键的电子对移向与 Fe 相连的 Br，生成 FeBr₄⁻。',
      orb: '配位后 Br–Br 的 σ* 轨道能量降低并向末端 Br 极化（Br 与 Br 之间有节面）。芳环 HOMO 在 C1 上的一叶与 σ* 在 Bra 外侧的大叶同相重叠，电子填入 σ* 使 Br–Br 键断裂。',
    },
    {
      title: '过渡态 1（TS1‡，决速步）', ts: true, pos: P[3], bonds: { 'C1-Bra': 0.5, 'Bra-Brb': 0.5, 'C1-C2': 1.5 }, lp: { bD: 0.4 }, q: { '@ring': 'δ+', Bra: 'δ+', Brb: 'δ−', Fe: '−' }, arrows: ['h2', 'h3'], orbs: ['homo', 'sigBr'], ep: 0.42,
      text: 'C–Br 键部分形成、Br–Br 键部分断裂，芳香性开始丧失。这是决速步（rate-determining step）。',
    },
    {
      title: 'σ 络合物（Wheland 中间体）', pos: P[4], bonds: { 'C1-Bra': 1, 'Bra-Brb': 0, ...AR.wh }, lp: { bD: 1 }, lpSpec: awayC, q: qW, orbs: ['wh'], exceptions: FE_EXC, ep: 0.6,
      text: 'C1 同时连 H 和 Br，正电荷离域在 C2、C4、C6；FeBr₄⁻ 作为抗衡离子。',
      orb: AR.whText,
    },
    {
      title: '去质子化（Deprotonation）', pos: P[5], lpSpec: { bD: { toward: 'H1' }, bB: { tet: ['Fe', 'H1'], k: 0 }, bC: { tet: ['Fe', 'H1'], k: 1 } }, q: qW, arrows: ['h4', 'h5', 'h6'], orbs: ['ch'], exceptions: FE_EXC, ep: 0.66,
      text: 'FeBr₄⁻ 上的一个 Br 用孤对电子夺取 C1 上的 H；C1–H 键的电子对流回环中；Fe–Br 键的电子对回到 Fe，FeBr₃ 再生。',
      orb: AR.chText,
    },
    {
      title: '过渡态 2（TS2‡）', ts: true, pos: P[6], bonds: { 'C1-H1': 0.5, 'Brb-H1': 0.5, 'Brb-Fe': 0.5, 'C1-C2': 1.5 }, lp: { bD: 0.4, bA: 0.4 }, q: { '@pd': 'δ+', Brb: 'δ−', Fe: 'δ−' }, arrows: ['h4', 'h5', 'h6'], orbs: ['ch'], ep: 0.76,
      text: 'H 从碳转移到 Br，同时 Br 离开 Fe。此步能垒低。',
    },
    {
      title: '产物（Products）', pos: P[7], bonds: { 'C1-H1': 0, 'Brb-H1': 1, 'Brb-Fe': 0, ...AR.kek }, lp: { bD: 0, bA: 1 }, orbs: ['aro'], exceptions: FE_EXC, ep: 1,
      text: '得到溴苯（bromobenzene）、HBr，并再生 FeBr₃（真正的催化剂）。',
      orb: AR.aroText,
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.35, type: 'R', label: '反应物' },
      { id: 'TSa', x: 0.1, E: 0.42, type: 'TS', label: '‡' },
      { id: 'Ia', x: 0.2, E: 0.3, type: 'I', label: '络合物' },
      { id: 'TS1', x: 0.42, E: 0.86, type: 'TS', label: 'TS1‡' },
      { id: 'I', x: 0.6, E: 0.56, type: 'I', label: 'σ 络合物' },
      { id: 'TS2', x: 0.76, E: 0.63, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.2, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'x', label: '卤素（Halogen）', def: 1,
      options: [
        { label: 'Cl₂ / FeCl₃', dE: { TS1: -0.05, P: -0.08 }, text: 'Cl₂ 是更强的亲电试剂，氯化比溴化快，选择性略低。' },
        { label: 'Br₂ / FeBr₃（本例）', text: '溴化：FeBr₃ 使 Br–Br 键极化，末端 Br 作为亲电中心。' },
        { label: 'I₂', dE: { TS1: 0.35, P: 0.3 }, text: 'I₂ 亲电性太弱，且生成的 HI 能把产物还原、使反应可逆；碘化通常需要氧化剂（如 HNO₃、H₂O₂）或 ICl 提供更强的亲电碘物种。' },
      ],
    },
    {
      id: 'cat', label: 'Lewis 酸（Lewis acid）', def: 0,
      options: [
        { label: 'FeBr₃（本例）', text: 'Lewis 酸接受 Br 的孤对电子，生成 Br–Br⁺–FeBr₃⁻，大大增强亲电性。' },
        { label: '无', dE: { TS1: 0.35, Ia: 0.1 }, text: '没有 Lewis 酸时，Br₂ 与苯在暗处基本不发生取代。（光照下苯与 Cl₂ 可发生自由基加成生成六氯环己烷，属于另一类反应。）' },
      ],
    },
    {
      id: 'sub', label: '芳环（Arene）', def: 0,
      options: [
        { label: '苯（本例）', text: '苯需要 Lewis 酸催化。' },
        { label: '苯酚 / 苯甲醚', dE: { TS1: -0.3, I: -0.2 }, text: '强活化芳环不需要 Lewis 酸即可溴化（苯酚与溴水直接生成 2,4,6-三溴苯酚），邻对位定位。' },
        { label: '硝基苯', dE: { TS1: 0.28, I: 0.25 }, text: '强钝化芳环反应很慢，需要更剧烈的条件，主要得到间位产物。' },
      ],
    },
  ],
  caveats: [
    '亲电试剂的真实形式：常写作 Br–Br⁺–FeBr₃⁻ 极化络合物，也有教材简写为“Br⁺”；溶液中并不存在游离 Br⁺。本动画采用络合物写法。',
    'FeBr₃ 常由铁屑与 Br₂ 原位生成。',
    '图中 Fe 的形式电荷只按 Lewis 结构记账（FeBr₄⁻ 中 Fe 记为 −1），不代表真实电荷分布。',
    '图中由同一个 Br 原子先接受 Br–Br 键电子、再夺取 H；FeBr₄⁻ 中四个 Br 等价，实际可由任意一个完成。',
  ],
};
export default rx;
