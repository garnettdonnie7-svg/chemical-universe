import type { Lobe, LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, merge, tet3, vadd, vfrom, vlen, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { AR, MX3, RING, lp3, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const { dUp, Cp, rh } = RING;
const C1 = AR.C1;
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
/* tunables */
const AL_DIR = vnorm([0.4, -1, 0.1]);
const AL_FREE = 3.2;
const H_TS = 0.3;
const PROD_DIR: Vec3 = [1, 0, 0];
/*
 * Phenyl acetate drawn with the ring in the xz plane (normal +y). The phenolic O (Oe) sits on C2, so the acyl group can
 * return to the ortho carbon C1 (the substitution site of the EAS kit). AlCl₃ binds Oe from below; acylium attacks C1
 * from above; a Cl of the O–AlCl₃⁻ unit then removes H1 (below C1).
 */
const ring = AR.ring([3, 4, 5, 6]);
const Oe = vfrom(Cp(2), rh(2), 1.37);
/* pick which MX3 ligand slot becomes Cx1: the one closest to H1 (below C1) in the bound complex */
const ALID = (() => {
  const t = MX3(vfrom(Oe, AL_DIR, 1.78), vmul(AL_DIR, -1), 1, ['Al', 'a', 'b', 'c'], 2.12);
  const H = AR.H1[2];
  const d = (k: string) => vlen(vsub(t[k], H));
  const order = ['a', 'b', 'c'].sort((x, y) => d(x) - d(y));
  const map: Record<string, string> = { [order[0]]: 'Cx1', [order[1]]: 'Cx2', [order[2]]: 'Cx3' };
  return ['Al', map.a, map.b, map.c];
})();
const alAt = (d: number, m: number): Pos => MX3(vfrom(Oe, AL_DIR, d), vmul(AL_DIR, -1), m, ALID, 2.12);
/* acyl unit: back = unit from Ck toward its partner (Oe or C1); ang = angle of Ok / Cm from back (120 sp2, 90 linear) */
const acyl = (Ck: Vec3, back: Vec3, ang: number, dO: number): Pos => {
  const dM = bent(back, vmul(Z, -1), ang);
  const Cm = vfrom(Ck, dM, 1.48);
  const o: Pos = { Ck, Ok: vfrom(Ck, bent(back, Z, ang), dO), Cm };
  tet3(dM, Y, 60).forEach((d, k) => (o['Hm' + (k + 1)] = vfrom(Cm, d, 1.09)));
  return o;
};
/* ester: acyl on Oe pointing up and out */
const dEst = bent(vnorm(vsub(Cp(2), Oe)), Y, 117);
const onOe = (dist: number, ang: number, dO: number) => acyl(vfrom(Oe, dEst, dist), vmul(dEst, -1), ang, dO);
const towardRing = (d: Vec3, dist: number, ang: number, dO: number) => {
  const a = vnorm(d);
  return acyl(vfrom(C1, a, dist), vmul(a, -1), ang, dO);
};
const [H1a, H1t, H1c] = AR.H1;
/* Cl of the Al unit nearest to H1 (Cx1) */
const P: Pos[] = [];
P.push(merge(ring, { Oe, H1: H1a }, onOe(1.36, 120, 1.2), alAt(AL_FREE, 0)));
P.push(merge(ring, { Oe, H1: H1a }, onOe(1.37, 120, 1.2), alAt(2.35, 0.5)));
P.push(merge(ring, { Oe, H1: H1a }, onOe(1.42, 116, 1.19), alAt(1.86, 1)));
P.push(merge(ring, { Oe, H1: H1a }, onOe(2.1, 100, 1.14), alAt(1.8, 1)));
/* free acylium above the C1–C2 edge */
P.push(merge(ring, { Oe, H1: H1a }, towardRing([0.1, 1, 0.45], 3.1, 90, 1.12), alAt(1.78, 1)));
P.push(merge(ring, { Oe, H1: H1t }, towardRing([0.45, 0.9, 0.1], 2.1, 104, 1.15), alAt(1.78, 1)));
P.push(merge(ring, { Oe, H1: H1c }, towardRing(dUp, 1.52, 120, 1.21), alAt(1.78, 1)));
/* deprotonation: H1 moves toward Cx1 */
const S = alAt(1.78, 1);
const toCl = vnorm(vsub(S.Cx1, H1c));
P.push(merge(ring, { Oe }, { H1: vlerp(H1c, S.Cx1, H_TS) }, towardRing([0.8, 0.6, 0], 1.5, 120, 1.22), alAt(1.76, 0.9)));
/* product: aryloxy–AlCl₂ (ortho acyl, in the ring plane) + HCl leaving */
const prod = towardRing(PROD_DIR, 1.49, 120, 1.22);
const fin = alAt(1.75, 0.85);
/* HCl drifts away below the ring, H pointing away from the aluminium */
const outCl = vnorm(vsub(S.Cx1, S.Al));
const ClH = vadd(vfrom(S.Cx1, outCl, 1.6), [0.6, -0.8, -0.6]);
P.push(merge(ring, { Oe }, prod, fin, { Cx1: ClH, H1: vfrom(ClH, vnorm(vadd(outCl, [0.5, 0, -0.5])), 1.27) }));
void toCl;

const qW = { ...AR.qW, Al: '−' };
const okRing: Record<string, LpMode> = { okA: { away: 'Ck', ang: 60, az: 0, ref: 'C1' }, okB: { away: 'Ck', ang: 60, az: 180, ref: 'C1' } };
const conj: Lobe[] = [...[1, 2, 3, 4, 5, 6].flatMap((k) => pz('C' + k, 1, 0.9, 0.56)), ...pz('Ck', 1, 0.9, 0.56), ...pz('Ok', 1, 0.8, 0.5)];
const ALX = { Al: 'electron-deficient' as const };
const oeSpec: Record<string, LpMode> = { oe1: { tet: ['C2', 'Al'], k: 0 }, oeN: { tet: ['C2', 'Al'], k: 1 } };

const rx: Reaction = {
  id: 'fries',
  module: 'rearrangement',
  netCharge: 0,
  equation: '乙酸苯酯 + AlCl₃ → 邻（或对）羟基苯乙酮（铝盐，水解后得到酚）+ HCl',
  view: { target: [1.4, 0.8, 1.2], dir: [0.55, 0.45, 0.75], dist: 22 },
  atoms: [
    ...AR.atoms([3, 4, 5, 6]), { id: 'H1', el: 'H' }, { id: 'Oe', el: 'O' },
    { id: 'Ck', el: 'C' }, { id: 'Ok', el: 'O' }, { id: 'Cm', el: 'C' }, { id: 'Hm1', el: 'H' }, { id: 'Hm2', el: 'H' }, { id: 'Hm3', el: 'H' },
    { id: 'Al', el: 'Al' }, { id: 'Cx1', el: 'Cl' }, { id: 'Cx2', el: 'Cl' }, { id: 'Cx3', el: 'Cl' },
  ],
  bonds: [
    ...AR.bonds([3, 4, 5, 6]), { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'Oe', o: 1 },
    { a: 'Ck', b: 'Ok', o: 2 }, { a: 'Ck', b: 'Cm', o: 1 }, { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
    { a: 'Ck', b: 'Oe', o: 1 }, { a: 'C1', b: 'Ck', o: 0 }, { a: 'Oe', b: 'Al', o: 0 },
    { a: 'Al', b: 'Cx1', o: 1 }, { a: 'Al', b: 'Cx2', o: 1 }, { a: 'Al', b: 'Cx3', o: 1 }, { a: 'Cx1', b: 'H1', o: 0 },
  ],
  centers: AR.centers,
  lps: [
    { id: 'okA', atom: 'Ok', away: 'Ck', ang: 60, az: 0, ref: 'Cm' }, { id: 'okB', atom: 'Ok', away: 'Ck', ang: 60, az: 180, ref: 'Cm' },
    { id: 'oe1', atom: 'Oe', tet: ['C2', 'Ck'], k: 0 }, { id: 'oe2', atom: 'Oe', toward: 'Al' }, { id: 'oeN', atom: 'Oe', toward: 'Ck', on: 0 },
    ...lp3('Cx1', 'Al'), ...lp3('Cx2', 'Al'), ...lp3('Cx3', 'Al'), { id: 'cxN', atom: 'Cx1', toward: 'Al', on: 0 },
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
    { id: 'c1', from: { lp: 'oe2' }, to: { atom: 'Al' }, side: [1, 0, 0] },
    { id: 'h1', from: { lp: 'okA' }, to: { bond: ['Ck', 'Ok'] }, bend: 0.4 },
    { id: 'h2', from: { bond: ['Ck', 'Oe'] }, to: { atom: 'Oe' }, side: [-1, 0, 0], bend: 0.5 },
    { id: 's1', from: { bond: ['C1', 'C2'], off: [0, 0.38, 0] }, to: { atom: 'Ck' }, side: [0.3, 0, 1] },
    { id: 's2', from: { bond: ['Ck', 'Ok'] }, to: { atom: 'Ok' }, side: [0, 1, 0], bend: 0.45 },
    { id: 'd1', from: { lp: 'Cx1L1' }, to: { atom: 'H1' }, side: [1, 0, 0] },
    { id: 'd2', from: { bond: ['C1', 'H1'] }, to: { bond: ['C1', 'C2'], off: [0, -0.25, 0] }, side: [0.4, -0.5, 0.8], bend: 0.45 },
    { id: 'd3', from: { bond: ['Al', 'Cx1'] }, to: { atom: 'Cx1' }, side: [0, 0, -1], bend: 0.5 },
  ],
  keyframes: [
    {
      title: '乙酸苯酯 + AlCl₃（Reactants）', pos: P[0], arrows: ['c1'], exceptions: ALX, ep: 0,
      text: 'AlCl₃ 与酯中和芳环相连的 O 配位（也可先与羰基 O 配位，待核实），削弱 O–C(酰基) 键。',
    },
    {
      title: 'O→Al 配位（TSa‡）', ts: true, pos: P[1], bonds: { 'Oe-Al': 0.5 }, lp: { oe2: 0.5 }, q: { Oe: 'δ+', Al: 'δ−' }, arrows: ['c1'], ep: 0.07,
      text: 'Lewis 酸–碱配位，能垒很低（示意）。',
    },
    {
      title: 'Lewis 酸配位（Complexation）', pos: P[2], bonds: { 'Oe-Al': 1 }, lp: { oe2: 0 }, q: { Oe: '+', Al: '−' }, arrows: ['h1', 'h2'], ep: 0.15,
      text: '羰基 O 的孤对电子推向 C–O，O–C(酰基) 键异裂，放出酰基正离子，留下芳氧基–AlCl₃⁻。',
    },
    {
      title: '离解（TSb‡）', ts: true, pos: P[3], bonds: { 'Ck-Oe': 0.5, 'Ck-Ok': 2.5 }, lp: { okA: 0.4, oeN: 0.5 }, q: { Ck: 'δ+', Oe: 'δ−', Al: '−' }, arrows: ['h1', 'h2'], ep: 0.25,
      text: 'C–O 键断裂，CH₃–C–O 逐渐变为直线形。',
    },
    {
      title: '酰基正离子 + 芳氧基铝（Acylium ion）', pos: P[4], bonds: { 'Ck-Oe': 0, 'Ck-Ok': 3 }, lp: { okA: 0, oeN: 1 }, lpSpec: { okB: { away: 'Ck', ang: 0 }, ...oeSpec }, q: { Ok: '+', Al: '−' }, arrows: ['s1', 's2'], orbs: ['homo', 'lumoAc'], ep: 0.36,
      text: 'O–AlCl₃⁻ 是强给电子基，使邻、对位活化。酰基正离子随后进攻芳环（这里画成进攻邻位 C1）。',
      orb: '酰基正离子的 LUMO（C≡O 的 π*，碳上系数大）与芳环 HOMO 在 C1 上的一叶同相重叠。',
    },
    {
      title: '过渡态 1（TS1‡，C–C 成键，决速步）', ts: true, pos: P[5], bonds: { 'C1-Ck': 0.5, 'C1-C2': 1.5, 'Ck-Ok': 2.5 }, lp: { okA: 0.4 }, lpSpec: oeSpec, q: { Ok: 'δ+', '@ring': 'δ+', Al: '−' }, arrows: ['s1', 's2'], orbs: ['homo', 'lumoAc'], ep: 0.5,
      text: '芳香亲电取代：C–C 键部分形成。',
    },
    {
      title: 'σ 络合物（Wheland 中间体）', pos: P[6], bonds: { 'C1-Ck': 1, 'Ck-Ok': 2, ...AR.wh }, lp: { okA: 1 }, lpSpec: { ...okRing, ...oeSpec, Cx1L1: { toward: 'H1' } }, q: qW, arrows: ['d1', 'd2', 'd3'], orbs: ['wh'], ep: 0.64,
      text: '正电荷离域在 C2、C4、C6；C2 上的 O 用孤对电子进一步稳定正电荷（这正是 O 为邻、对位定位基的原因）。Al 上的一个 Cl 夺取 C1–H。',
      orb: AR.whText,
    },
    {
      title: '过渡态 2（TS2‡，去质子）', ts: true, pos: P[7], bonds: { 'C1-H1': 0.5, 'Cx1-H1': 0.5, 'Al-Cx1': 0.5, 'C1-C2': 1.5 }, lp: { Cx1L1: 0.5, cxN: 0.5 }, lpSpec: { ...okRing, ...oeSpec, Cx1L1: { toward: 'H1' } }, q: { '@pd': 'δ+', Cx1: 'δ−', Al: 'δ−' }, arrows: ['d1', 'd2', 'd3'], orbs: ['ch'], ep: 0.76,
      text: 'H 转移到 Cl，芳香性恢复，放出 HCl。',
    },
    {
      title: '邻乙酰基苯酚的铝盐 + HCl', pos: P[8], bonds: { 'C1-H1': 0, 'Cx1-H1': 1, 'Al-Cx1': 0, ...AR.kek }, lp: { Cx1L1: 0, cxN: 1 }, lpSpec: { ...okRing, ...oeSpec, cxN: { away: 'H1', ang: 70.5, az: 0, hint: [0, 0, 1] }, Cx1L2: { away: 'H1', ang: 70.5, az: 120, hint: [0, 0, 1] }, Cx1L3: { away: 'H1', ang: 70.5, az: 240, hint: [0, 0, 1] } }, orbs: ['conj'], exceptions: ALX, ep: 1,
      text: '得到 2-乙酰基苯氧基–AlCl₂（羰基 O 还可与 Al 螯合）。加水分解后得到邻羟基苯乙酮。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.4, type: 'R', label: '酯 + AlCl₃' },
      { id: 'TSa', x: 0.07, E: 0.46, type: 'TS', label: '‡' },
      { id: 'Ia', x: 0.15, E: 0.32, type: 'I', label: '络合物' },
      { id: 'TSb', x: 0.25, E: 0.64, type: 'TS', label: '‡' },
      { id: 'Ib', x: 0.36, E: 0.55, type: 'I', label: '酰基正离子' },
      { id: 'TS1', x: 0.5, E: 0.86, type: 'TS', label: 'TS1‡（决速）' },
      { id: 'I', x: 0.64, E: 0.6, type: 'I', label: 'σ 络合物' },
      { id: 'TS2', x: 0.76, E: 0.66, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.15, type: 'P', label: '芳酮铝盐 + HCl' },
    ],
  },
  factors: [
    {
      id: 'temp', label: '温度与位置（Temperature）', def: 1,
      options: [
        { label: '低温：对位为主', dE: { TS1: -0.04 }, text: '较低温度下以对位产物为主（动力学控制，示意）。' },
        { label: '高温：邻位为主（本例）', text: '较高温度下以邻位产物为主：邻乙酰基酚氧基与 Al 形成螯合物而更稳定（热力学控制，示意）。' },
      ],
    },
    {
      id: 'mech', label: '分子内还是分子间（存在争议）', def: 0,
      options: [
        { label: '酰基正离子（本例）', text: '主流写法：生成酰基正离子后再进攻芳环。交叉实验中可观察到酰基在不同分子之间交换，说明至少部分是分子间的。' },
        { label: '分子内（溶剂笼中离子对）', text: '另一种观点认为酰基正离子不离开芳氧基铝，在离子对或溶剂笼中直接迁移到邻位（比例随条件变化，待核实）。' },
      ],
    },
    {
      id: 'rel', label: '相关反应（Related）', def: 0,
      options: [
        { label: 'Fries（本例）', text: '芳香亲电取代，亲电试剂由酯原位产生。' },
        { label: '傅–克酰基化', text: '由酰氯和 AlCl₃ 直接产生酰基正离子。', jump: 'fc-acylation' },
        { label: '光-Fries 重排', text: '光照下 O–C(酰基) 键均裂生成自由基对，在溶剂笼中重新结合到邻、对位（自由基机理）。' },
      ],
    },
  ],
  caveats: [
    '水解后处理（释放苯酚）没有画出；AlCl₃ 一般需要过量，产物与 Al 络合。',
    '图中 Al 的形式电荷按 Lewis 结构记账（O–AlCl₃⁻ 中 Al 记为 −1）。',
  ],
};
export default rx;
