import type { BondDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, lerp, merge, tet3, vadd, vfrom, vlerp, vmul, vnorm } from '../../../engine/geom.ts';
import { AR, RING, SNAR_LUMO, lp3, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const { rh, Cp } = RING;
const C1 = Cp(1);
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
const ringA = AR.ring([2, 3, 4, 5, 6]);
/* the next PhI molecule (ring B, atoms D1..D6, IB), lower right */
const OB: Vec3 = [0.6, -4.8, 0.8];
const ringB: Pos = {};
for (let k = 1; k <= 6; k++) ringB['D' + k] = vadd(Cp(k), OB);
for (let k = 2; k <= 6; k++) ringB['HD' + k] = vadd(vfrom(Cp(k), rh(k), 1.08), OB);
ringB.IB = vadd(vfrom(Cp(1), X, 2.1), OB);
const tt = tet3(X, Y, 0);
/* enolate / ketone unit attached through Ce; dCf = Ce->Cf; m: 0 planar enolate, 1 sp3 at Ce (bonded to C1 along -x) */
const enol = (Ce: Vec3, dCf: Vec3, m: number, dCO: number): Pos => {
  const Cf = vfrom(Ce, dCf, lerp(1.36, 1.51, m));
  const He = [bent(dCf, Z, 120), bent(dCf, vmul(Z, -1), 120)];
  const o: Pos = { Ce, Cf, He1: vfrom(Ce, vlerp(He[0], tt[1], m), 1.09), He2: vfrom(Ce, vlerp(He[1], tt[2], m), 1.09) };
  const back = vmul(vnorm(dCf), -1);
  o.Of = vfrom(Cf, bent(back, Z, 120), dCO);
  const dG = bent(back, vmul(Z, -1), 120);
  o.Cg = vfrom(Cf, dG, 1.51);
  tet3(dG, X, 0).forEach((d, k) => (o['Hg' + (k + 1)] = vfrom(o.Cg, d, 1.09)));
  return o;
};
// departing I⁻ moves down and back, away from the enolate that approaches C1 from +x
const IA = [vfrom(C1, X, 2.1), vfrom(C1, vnorm([1, -0.2, -0.3]), 2.75), vfrom(C1, vnorm([0.5, -0.5, -0.7]), 4.4)];
const P: Pos[] = [
  merge(ringA, { I: IA[0] }, enol([6.2, -1.0, 2.4], Y, 0, 1.3), ringB),
  merge(ringA, { I: IA[1] }, enol([5.8, -0.8, 2.0], Y, 0, 1.3), ringB),
  merge(ringA, { I: IA[2] }, enol(vfrom(C1, X, 3.0), Y, 0, 1.3), ringB),
  merge(ringA, { I: IA[2] }, enol(vfrom(C1, X, 2.25), vnorm([0.15, 1, 0]), 0.4, 1.31), ringB),
  merge(ringA, { I: IA[2] }, enol(vfrom(C1, X, 1.51), tt[0], 1, 1.33), ringB),
  merge(ringA, { I: IA[2] }, enol(vfrom(C1, X, 1.51), tt[0], 1, 1.27), ringB),
  merge(ringA, { I: IA[2] }, enol(vfrom(C1, X, 1.51), tt[0], 1, 1.22), ringB),
];
const ringBbonds: BondDef[] = [
  ...[1, 2, 3, 4, 5, 6].map((k, i) => ({ a: 'D' + k, b: 'D' + ((k % 6) + 1), o: [2, 1, 2, 1, 2, 1][i], ref: '@rB' })),
  ...[2, 3, 4, 5, 6].map((k) => ({ a: 'D' + k, b: 'HD' + k, o: 1 })),
  { a: 'D1', b: 'IB', o: 1 },
];

const rx: Reaction = {
  id: 'srn1',
  module: 'substitution',
  netCharge: -2,
  equation: 'PhI + CH₂=C(O⁻)CH₃ →(hν, 液氨) PhCH₂COCH₃ + I⁻（链增长循环；右下为下一个 PhI）',
  view: { target: [2.2, -1.0, 0.8], dir: [0.55, 0.45, 1], dist: 22 },
  atoms: [
    ...AR.atoms([2, 3, 4, 5, 6]),
    { id: 'I', el: 'I' }, { id: 'Ce', el: 'C' }, { id: 'Cf', el: 'C' }, { id: 'Of', el: 'O' }, { id: 'Cg', el: 'C' }, { id: 'He1', el: 'H' }, { id: 'He2', el: 'H' },
    { id: 'Hg1', el: 'H' }, { id: 'Hg2', el: 'H' }, { id: 'Hg3', el: 'H' },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ id: 'D' + k, el: 'C' })),
    ...[2, 3, 4, 5, 6].map((k) => ({ id: 'HD' + k, el: 'H' })),
    { id: 'IB', el: 'I' },
  ],
  bonds: [
    ...AR.bonds([2, 3, 4, 5, 6]),
    { a: 'C1', b: 'I', o: 1 }, { a: 'C1', b: 'Ce', o: 0 }, { a: 'Ce', b: 'Cf', o: 2 }, { a: 'Cf', b: 'Of', o: 1 }, { a: 'Cf', b: 'Cg', o: 1 },
    { a: 'Ce', b: 'He1', o: 1 }, { a: 'Ce', b: 'He2', o: 1 }, { a: 'Cg', b: 'Hg1', o: 1 }, { a: 'Cg', b: 'Hg2', o: 1 }, { a: 'Cg', b: 'Hg3', o: 1 },
    ...ringBbonds,
  ],
  centers: { ring: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'], rA: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'], rB: ['D1', 'D2', 'D3', 'D4', 'D5', 'D6'] },
  lps: [
    ...lp3('I', 'C1', [0, 1, 0]),
    { id: 'IL4', atom: 'I', toward: 'C1', on: 0 },
    ...lp3('IB', 'D1', [0, 1, 0]),
    { id: 'o1', atom: 'Of', away: 'Cf', ang: 60, az: 0, ref: 'Ce' },
    { id: 'o2', atom: 'Of', away: 'Cf', ang: 60, az: 180, ref: 'Ce' },
    { id: 'o3', atom: 'Of', away: 'Cf', ang: 90, az: 90, ref: 'Ce' },
    { id: 'rA', atom: 'C1', away: 'C4', ang: 0, e: 1, on: 0 },
    { id: 'rF', atom: 'Cf', perp: ['Ce', 'Of'], e: 1, on: 0 },
  ],
  orbitals: [
    {
      id: 'pistar',
      lobes: [
        ...SNAR_LUMO.flatMap((c, i) => pz('C' + (i + 1), -Math.sign(c) as 1 | -1, 0.5 + 0.3 * Math.abs(c), 0.42 + 0.12 * Math.abs(c))),
        { at: 'C1', toward: 'I', len: 0.5, w: 0.36, ph: 1 }, { at: 'I', toward: 'C1', len: 0.7, w: 0.5, ph: -1 },
      ],
      nodes: [{ between: ['C1', 'I'], f: 0.42, r: 0.65 }],
    },
    {
      id: 'somo',
      lobes: [
        { at: 'C1', away: 'C4', len: 1.15, w: 0.66, ph: 1 }, { at: 'Ce', toward: 'C1', len: 1.05, w: 0.62, ph: 1 }, { at: 'Ce', away: 'C1', len: 0.8, w: 0.5, ph: -1 },
        { at: 'Of', par: ['C1', 'Ce'], len: 0.6, w: 0.42, ph: 1 }, { at: 'Of', par: ['Ce', 'C1'], len: 0.6, w: 0.42, ph: -1 },
      ],
    },
    {
      id: 'ketyl',
      lobes: [
        { at: 'Cf', perp: ['Ce', 'Of'], len: 1.0, w: 0.6, ph: 1 }, { at: 'Cf', perp: ['Of', 'Ce'], len: 1.0, w: 0.6, ph: -1 },
        { at: 'Of', perp: ['Cf', 'Ce'], len: 0.75, w: 0.5, ph: -1 }, { at: 'Of', perp: ['Ce', 'Cf'], len: 0.75, w: 0.5, ph: 1 },
      ],
      nodes: [{ between: ['Cf', 'Of'], f: 0.5, r: 0.55 }],
    },
    AR.orb.aro(),
  ],
  arrows: [
    { id: 'f1', from: { bond: ['C1', 'I'] }, to: { atom: 'I' }, side: [0, 1, 0], bend: 0.5 },
    // the extra π* electron moves into σ*(C–I): drawn from the ring π system to the C–I bond
    { id: 'f2', from: { bond: ['C1', 'C2'], off: [0, 0.4, 0] }, to: { bond: ['C1', 'I'] }, half: true, side: [0, 1, 0] },
    { id: 'f3', from: { lp: 'rA' }, to: { bond: ['C1', 'Ce'] }, half: true, side: [0, 1, 0] },
    { id: 'f4', from: { bond: ['Ce', 'Cf'] }, to: { bond: ['C1', 'Ce'] }, half: true, side: [0, 0, 1], bend: 0.4 },
    { id: 'f5', from: { bond: ['Ce', 'Cf'] }, to: { atom: 'Cf' }, half: true, side: [0, 0, -1], bend: 0.4 },
    // ketyl electron goes into the π* of the next PhI (drawn to its ipso carbon, above the ring)
    { id: 'f6', from: { lp: 'rF' }, to: { atom: 'D1', off: [0, 0.6, 0] }, half: true, side: [1, 0, 0] },
    { id: 'f7', from: { lp: 'o3' }, to: { bond: ['Cf', 'Of'] }, bend: 0.4 },
  ],
  keyframes: [
    {
      title: 'ArI 自由基负离子（ArI•⁻）', pos: P[0], q: { '@rA': '•−', Of: '−' }, arrows: ['f1', 'f2'], orbs: ['pistar'], ep: 0,
      text: '链已由光诱导电子转移引发：ArI 得到一个电子成为自由基负离子 ArI•⁻（多出的电子在 π* 中，环中心的“•−”表示它离域在环上）。烯醇负离子 CH₂=C(O⁻)CH₃ 是亲核试剂；右下方是下一个 PhI 分子。',
      orb: '多出的电子先进入芳环 π*（C1、C4 系数大，示意），再转入 C–I σ*（C 与 I 之间有节面），导致 C–I 键断裂。',
    },
    {
      title: 'C–I 断裂（TS1‡）', ts: true, pos: P[1], bonds: { 'C1-I': 0.5 }, lp: { IL4: 0.4, rA: 0.4 }, q: { '@rA': 'δ−', I: 'δ−', Of: '−' }, arrows: ['f1', 'f2'], orbs: ['pistar'], ep: 0.16,
      text: 'C–I 键断裂：成键电子对随 I⁻ 离去，π* 中的那个电子留在 C1 上。',
    },
    {
      title: '芳基自由基（Ar•）', pos: P[2], bonds: { 'C1-I': 0 }, lp: { IL4: 1, rA: 1 }, q: { C1: '•', I: '−', Of: '−' }, arrows: ['f3', 'f4', 'f5'], orbs: ['somo'], radicals: ['C1'], exceptions: { C1: 'radical' }, ep: 0.3,
      text: '苯基自由基是 σ 自由基：未成对电子在环平面内的 sp² 轨道上。它与烯醇负离子的 CH₂ 碳结合（单电子转移用鱼钩箭头表示）。',
      orb: 'Ar• 的 SOMO（环平面内 sp² 轨道）与烯醇负离子 HOMO 在 CH₂ 碳上的大叶重叠；烯醇负离子的 HOMO 主要分布在 C 端与 O 上，所以在碳上成键。',
    },
    {
      title: 'C–C 成键（TS2‡）', ts: true, pos: P[3], bonds: { 'C1-Ce': 0.5, 'Ce-Cf': 1.5 }, lp: { rA: 0.4, rF: 0.4 }, q: { C1: 'δ•', Cf: 'δ•', I: '−', Of: '−' }, arrows: ['f3', 'f4', 'f5'], orbs: ['somo'], ep: 0.46,
      text: 'Ar–C 键部分形成，C=C 的一个 π 电子与 Ar• 成对，另一个移到羰基碳上。',
    },
    {
      title: '产物自由基负离子（[ArNu]•⁻）', pos: P[4], bonds: { 'C1-Ce': 1, 'Ce-Cf': 1 }, lp: { rA: 0, rF: 1 }, q: { Cf: '•', Of: '−', I: '−' }, arrows: ['f6', 'f7'], orbs: ['ketyl'], radicals: ['Cf'], exceptions: { Cf: 'radical' }, ep: 0.62,
      text: '得到产物酮的自由基负离子（羰游基, ketyl）。它把多出的电子交给下一个 PhI，自己变成中性产物，同时生成新的 ArI•⁻，链继续传递。',
      orb: '羰游基的 SOMO 是 C=O 的 π*（C 与 O 之间有节面），能量较高，电子容易转移给 PhI 的 π*。',
    },
    {
      title: '电子转移（TS3‡）', ts: true, pos: P[5], bonds: { 'Cf-Of': 1.5 }, lp: { rF: 0.4, o3: 0.5 }, q: { Of: 'δ−', '@rB': 'δ−', I: '−' }, arrows: ['f6', 'f7'], orbs: ['ketyl'], ep: 0.76,
      text: '电子从羰游基转移到下一个 PhI。',
    },
    {
      title: '产物与新的链载体（Products）', pos: P[6], bonds: { 'Cf-Of': 2 }, lp: { rF: 0, o3: 0 }, q: { '@rB': '•−', I: '−' }, ep: 1,
      text: '得到苯丙酮（PhCH₂COCH₃）、I⁻，以及新的 PhI•⁻（右下）；后者重新进入第一步，形成链反应（chain reaction）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: 'ArI•⁻' },
      { id: 'TS1', x: 0.16, E: 0.62, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.3, E: 0.42, type: 'I', label: 'Ar•' },
      { id: 'TS2', x: 0.46, E: 0.52, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.62, E: 0.22, type: 'I', label: '[ArNu]•⁻' },
      { id: 'TS3', x: 0.76, E: 0.3, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'init', label: '引发（Initiation）', def: 0,
      options: [
        { label: '光照（本例）', text: '光照促使烯醇负离子把一个电子转移给 ArI（光诱导电子转移），生成最初的 ArI•⁻，链反应开始。' },
        { label: '暗处、无引发', dE: { R: 0.35 }, text: '没有引发步骤时 ArI•⁻ 几乎不能生成（图中示意为起点能量很高），反应基本不发生。' },
        { label: '加入自由基捕获剂', dE: { TS2: 0.3 }, text: 'TEMPO、二叔丁基硝氧等捕获剂与 Ar• 快速结合，打断链增长；这种抑制现象是判断 SRN1 机理的常用证据。' },
      ],
    },
    {
      id: 'lg', label: '离去基团（Leaving group）', def: 0,
      options: [
        { label: 'I（本例）', text: 'ArI•⁻ 断裂最快。' },
        { label: 'Br', dE: { TS1: 0.07 }, text: 'ArBr•⁻ 断裂较慢。' },
        { label: 'Cl', dE: { TS1: 0.14 }, text: 'ArCl•⁻ 断裂更慢，反应较难。' },
      ],
    },
    {
      id: 'ewg', label: '环上的吸电子基', def: 0,
      options: [
        { label: '无（本例）', text: 'SRN1 不需要吸电子基活化，这是它与 SNAr 的重要区别。' },
        { label: '对位 NO₂', dE: { TS1: 0.15, I1: 0.05 }, text: '硝基使额外电子停留在 π* 中、不易转入 σ*(C–X)，自由基负离子断裂变慢；这类底物更倾向于加成–消除 SNAr。', jump: 'snar' },
      ],
    },
  ],
  caveats: [
    '本动画只画链增长循环。链引发（光诱导电子转移的具体方式）和链终止（自由基偶联、夺氢等）未画出；引发细节存在争议。',
    '对部分 ArX，电子转移与 C–X 断裂可能协同发生（解离型电子转移），不经过可检测的 ArX•⁻；存在争议。',
    '传播循环中各步都很快，表观速率由链长（引发与终止）决定；图中“决速步”标记只针对所画的循环，待核实。',
    'SRN1 由 Bunnett 等提出并系统研究；常用溶剂为液氨或 DMSO。',
  ],
};
export default rx;
