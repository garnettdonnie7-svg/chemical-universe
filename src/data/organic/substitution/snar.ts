import type { Reaction, Vec3, LpDef } from '../../../engine/types.ts';
import { bent, merge, tet3, vadd, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { RING, pz } from '../helpers.ts';

const { rh, Cp, tan, ringBonds, dUp, dDn } = RING;
const C1 = Cp(1);
const Y: Vec3 = [0, 1, 0];
const ring: Record<string, Vec3> = {};
for (let k = 1; k <= 6; k++) ring['C' + k] = Cp(k);
[3, 5, 6].forEach((k) => (ring['H' + k] = vfrom(Cp(k), rh(k), 1.08)));
const nitroAt = (k: number, tag: string) => {
  const N = vfrom(Cp(k), rh(k), 1.47);
  const r = rh(k);
  const t = tan(k);
  return {
    ['N' + tag]: N,
    ['O' + tag + 'a']: vfrom(N, vadd(vmul(r, 0.462), vmul(t, 0.887)), 1.22),
    ['O' + tag + 'b']: vfrom(N, vadd(vmul(r, 0.462), vmul(t, -0.887)), 1.22),
  };
};
Object.assign(ring, nitroAt(2, '2'), nitroAt(4, '4'));
const HINT: Vec3 = [0.6, 0, -0.8];
const meo = (Om: Vec3, ang: number, hint?: Vec3) => {
  const back = vnorm(vsub(C1, Om));
  const u = bent(back, hint ?? HINT, ang);
  const Cm = vfrom(Om, u, 1.42);
  const o: Record<string, Vec3> = { Om, Cm };
  tet3(u, Y).forEach((d, k) => (o['Hm' + (k + 1)] = vfrom(Cm, d, 1.09)));
  return o;
};
const P = [
  merge(ring, meo(vadd(C1, [0.3, 4.6, 0]), 110), { Cl: vfrom(C1, [1, 0, 0], 1.74) }),
  merge(ring, meo(vfrom(C1, [0.12, 1, 0], 3.0), 110), { Cl: vfrom(C1, [1, 0, 0], 1.74) }),
  merge(ring, meo(vfrom(C1, [0.42, 0.91, 0], 1.95), 111), { Cl: vfrom(C1, [0.88, -0.47, 0], 1.76) }),
  merge(ring, meo(vfrom(C1, dUp, 1.42), 112), { Cl: vfrom(C1, dDn, 1.8) }),
  merge(ring, meo(vfrom(C1, dUp, 1.42), 112), { Cl: vfrom(C1, dDn, 1.8) }),
  merge(ring, meo(vfrom(C1, [0.8, 0.6, 0], 1.38), 114), { Cl: vfrom(C1, [0.62, -0.78, 0], 2.35) }),
  merge(ring, meo(vfrom(C1, [1, 0, 0], 1.36), 118, [0, 0, -1]), { Cl: vfrom(C1, [0.5, -0.87, 0], 4.3) }),
];
const nq = { N2: '+', O2b: '−', N4: '+', O4b: '−' };
const lpNO = (O: string, N: string, ref: string, three: boolean): LpDef[] => {
  const L: LpDef[] = [
    { id: O + '1', atom: O, away: N, ang: 60, az: 0, ref },
    { id: O + '2', atom: O, away: N, ang: 60, az: 180, ref },
  ];
  if (three) L.push({ id: O + '3', atom: O, away: N, ang: 90, az: 90, ref });
  return L;
};
const LUMO = [2, -1, -1, 2, -1, -1];
const nitroP = ['N2', 'O2a', 'O2b', 'N4', 'O4a', 'O4b'];
const kekule = { 'C1-C2': 2, 'C2-C3': 1, 'C3-C4': 2, 'C4-C5': 1, 'C5-C6': 2 };

const rx: Reaction = {
  id: 'snar',
  module: 'substitution',
  netCharge: -1,
  equation: '1-Cl-2,4-(NO₂)₂C₆H₃ + CH₃O⁻ → 2,4-(NO₂)₂C₆H₃OCH₃ + Cl⁻（DMSO 或 CH₃OH 中）',
  view: { target: [0.6, 0.2, 0.3], dir: [0.6, 0.85, 0.75], dist: 19 },
  atoms: [1, 2, 3, 4, 5, 6].map((k) => ({ id: 'C' + k, el: 'C' })).concat([
    { id: 'H3', el: 'H' }, { id: 'H5', el: 'H' }, { id: 'H6', el: 'H' }, { id: 'Cl', el: 'Cl' },
    { id: 'N2', el: 'N' }, { id: 'O2a', el: 'O' }, { id: 'O2b', el: 'O' }, { id: 'N4', el: 'N' }, { id: 'O4a', el: 'O' }, { id: 'O4b', el: 'O' },
    { id: 'Om', el: 'O' }, { id: 'Cm', el: 'C' }, { id: 'Hm1', el: 'H' }, { id: 'Hm2', el: 'H' }, { id: 'Hm3', el: 'H' },
  ]),
  bonds: ringBonds([2, 1, 2, 1, 2, 1]).concat([
    { a: 'C3', b: 'H3', o: 1 }, { a: 'C5', b: 'H5', o: 1 }, { a: 'C6', b: 'H6', o: 1 }, { a: 'C1', b: 'Cl', o: 1 }, { a: 'C1', b: 'Om', o: 0 },
    { a: 'Om', b: 'Cm', o: 1 }, { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
    { a: 'C2', b: 'N2', o: 1 }, { a: 'N2', b: 'O2a', o: 2 }, { a: 'N2', b: 'O2b', o: 1 }, { a: 'C4', b: 'N4', o: 1 }, { a: 'N4', b: 'O4a', o: 2 }, { a: 'N4', b: 'O4b', o: 1 },
  ]),
  centers: { ring: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'], md: ['C2', 'C3', 'C4', 'C5', 'C6'] },
  lps: [
    { id: 'm1', atom: 'Om', toward: 'C1' }, { id: 'm2', atom: 'Om', tet: ['C1', 'Cm'], k: 0 }, { id: 'm3', atom: 'Om', tet: ['C1', 'Cm'], k: 1 },
    { id: 'cl1', atom: 'Cl', away: 'C1', ang: 70.5, az: 0, hint: [0, 0, 1] }, { id: 'cl2', atom: 'Cl', away: 'C1', ang: 70.5, az: 120, hint: [0, 0, 1] },
    { id: 'cl3', atom: 'Cl', away: 'C1', ang: 70.5, az: 240, hint: [0, 0, 1] }, { id: 'cl4', atom: 'Cl', toward: 'C1', on: 0 },
    { id: 'c2L', atom: 'C2', dir: [0, 1, 0], on: 0 },
    ...lpNO('O2a', 'N2', 'C2', false), ...lpNO('O2b', 'N2', 'C2', true), ...lpNO('O4a', 'N4', 'C4', false), ...lpNO('O4b', 'N4', 'C4', true),
  ],
  orbitals: [
    { id: 'nu', lobes: [{ at: 'Om', toward: 'C1', len: 1.2, w: 0.62, ph: -1 }, { at: 'Om', away: 'C1', len: 0.4, w: 0.32, ph: 1 }] },
    {
      id: 'lumo',
      lobes: LUMO.flatMap((c, i) => pz('C' + (i + 1), -Math.sign(c) as 1 | -1, 0.5 + 0.3 * Math.abs(c), 0.42 + 0.12 * Math.abs(c))),
      nodes: [{ at: '@ring', normal: [-0.5, 0, 0.866], r: 1.6 }, { at: '@ring', normal: [-0.5, 0, -0.866], r: 1.6 }],
    },
    { id: 'mc', lobes: [2, 3, 4, 5, 6].flatMap((k) => pz('C' + k, 1, 0.92, 0.58)).concat(nitroP.flatMap((a) => pz(a, 1, 0.62, 0.44))) },
    {
      id: 'el',
      lobes: [
        { at: 'C1', toward: 'Cl', len: 0.55, w: 0.38, ph: 1 }, { at: 'C1', away: 'Cl', len: 0.9, w: 0.55, ph: -1 },
        { at: 'Cl', toward: 'C1', len: 0.75, w: 0.5, ph: -1 }, { at: 'Cl', away: 'C1', len: 1.0, w: 0.62, ph: 1 },
        ...pz('C2', -1, 0.85, 0.55), ...pz('C6', -1, 0.85, 0.55),
      ],
      nodes: [{ between: ['C1', 'Cl'], f: 0.45, r: 0.75 }],
    },
    { id: 'aro', lobes: [1, 2, 3, 4, 5, 6].flatMap((k) => pz('C' + k, 1, 0.92, 0.58)) },
  ],
  arrows: [
    { id: 's1', from: { lp: 'm1' }, to: { atom: 'C1' }, side: [1, 0, 0] },
    { id: 's2', from: { bond: ['C1', 'C2'], off: [0, 0.32, 0] }, to: { atom: 'C2', off: [0, 0.55, 0] }, side: [0.3, 0.5, 1], bend: 0.45 },
    { id: 's3', from: { lp: 'c2L' }, to: { bond: ['C1', 'C2'], off: [0, 0.3, 0] }, side: [0.3, 0.5, 1], bend: 0.45 },
    { id: 's4', from: { bond: ['C1', 'Cl'] }, to: { atom: 'Cl' }, side: [1, 0, 0], bend: 0.5 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], q: { ...nq, Om: '−' }, ep: 0,
      text: '1-氯-2,4-二硝基苯与甲氧负离子（methoxide, CH₃O⁻）。两个硝基是强吸电子基（electron-withdrawing group），使芳环缺电子。',
    },
    {
      title: '亲核加成（Nucleophilic addition）', pos: P[1], q: { ...nq, Om: '−' }, arrows: ['s1', 's2'], orbs: ['nu', 'lumo'], ep: 0.13,
      text: 'CH₃O⁻ 的孤对电子从环平面上方进攻连 Cl 的碳（ipso 碳）；C1=C2 的 π 电子对推向 C2，进入环的 π 体系。',
      orb: 'CH₃O⁻ 的 HOMO（O 的孤对电子）与缺电子芳环的 LUMO（π*）同相重叠。两个硝基降低 π* 能量，且 π* 在 C1（ipso）和 C4（连对位硝基）上系数较大。进攻方向垂直于环平面，而不是沿 C–Cl 键轴从背面（背面被环本身挡住）。灰色圆盘为该 π* 轨道垂直于环的两个节面。',
    },
    {
      title: '过渡态 1（TS1‡，决速步）', ts: true, pos: P[2], bonds: { 'C1-Om': 0.5, 'C1-C2': 1.5 }, lp: { m1: 0.4 }, q: { ...nq, Om: 'δ−', '@ring': 'δ−' }, arrows: ['s1', 's2'], orbs: ['nu', 'lumo'], ep: 0.27,
      text: 'C–O 键部分形成，芳香性开始丧失。对 ArCl 而言，加成通常是决速步（rate-determining step）。',
    },
    {
      title: 'Meisenheimer 络合物（Meisenheimer complex）', pos: P[3], bonds: { 'C1-Om': 1, 'C1-C2': 1, 'C2-C3': 1.5, 'C3-C4': 1.5, 'C4-C5': 1.5, 'C5-C6': 1.5 }, lp: { m1: 0 },
      q: { ...nq, '@md': '−', C2: 'δ−', C4: 'δ−', C6: 'δ−' }, orbs: ['mc'], ep: 0.5,
      text: 'C1 变为 sp³，同时连 OCH₃ 与 Cl；负电荷离域在 C2、C4、C6（邻、对位），并通过共振进入 2-位与 4-位硝基的氧上。在更强活化的体系（如三硝基芳烃）中，这类络合物可以分离得到。',
      orb: 'C1 脱离共轭后，C2–C6 五个 p 轨道与两个硝基的 π 轨道相连，负电荷可离域到硝基氧上。这正是邻、对位硝基能活化而间位硝基不能的原因。p 轨道画成上叶同相，只表示连续重叠。',
    },
    {
      title: '消除开始（Elimination）', pos: P[4], bonds: { 'C2-C3': 1, 'C3-C4': 2, 'C4-C5': 1, 'C5-C6': 2 }, lp: { c2L: 1 }, q: { ...nq, C2: '−' }, arrows: ['s3', 's4'], orbs: ['el'], ep: 0.57,
      text: '用其中一个共振式（C2 碳负离子）来书写电子流动：C2 的孤对电子推回形成 C1=C2 π 键，C–Cl 键的电子对移向 Cl。',
      orb: 'C1–Cl 键几乎垂直于环平面，其 σ* 轨道与 C2、C6 的 p 轨道取向接近平行，离域的 π 电子可以填入 σ*（C–Cl），使 C–Cl 键断裂、芳香性恢复。',
    },
    {
      title: '过渡态 2（TS2‡）', ts: true, pos: P[5], bonds: { 'C1-Cl': 0.5, 'C1-C2': 1.5 }, lp: { cl4: 0.4, c2L: 0.4 }, q: { ...nq, C2: 'δ−', Cl: 'δ−' }, arrows: ['s3', 's4'], orbs: ['el'], ep: 0.7,
      text: 'C–Cl 键部分断裂，芳香性逐步恢复；能垒低于 TS1。',
    },
    {
      title: '产物（Products）', pos: P[6], bonds: { 'C1-Cl': 0, ...kekule }, lp: { cl4: 1, c2L: 0 }, q: { ...nq, Cl: '−' }, orbs: ['aro'], ep: 1,
      text: '得到 2,4-二硝基苯甲醚（2,4-dinitroanisole）与 Cl⁻。速率 = k[ArCl][CH₃O⁻]。芳碳是平面的，不存在 SN2 式的背面进攻与构型翻转。',
      orb: '六个 p 轨道重新形成连续的芳香 π 体系。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.35, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.27, E: 0.82, type: 'TS', label: 'TS1‡' },
      { id: 'I', x: 0.5, E: 0.5, type: 'I', label: 'Meisenheimer' },
      { id: 'TS2', x: 0.7, E: 0.62, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.05, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'lg', label: '离去基团（Leaving group）', def: 1,
      options: [
        { label: 'F', dE: { TS1: -0.1, I: -0.1, TS2: 0.07 }, text: 'F 电负性最大，强吸电子诱导使 ipso 碳更缺电子，并稳定 TS1 与 Meisenheimer 中间体；C–F 键虽最强，但断裂发生在 TS2，不在决速步。所以 SNAr 中 ArF 反应最快（element effect），与 SN2 的离去基团顺序相反。' },
        { label: 'Cl', text: 'ArCl：加成决速，C–Cl 断裂在较快的第二步。' },
        { label: 'Br', dE: { TS1: 0.01, I: 0.01, TS2: -0.03 }, text: 'ArBr 与 ArCl 速率相近，说明 C–X 键强弱对总速率影响很小。' },
        { label: 'I', dE: { TS1: 0.03, I: 0.03, TS2: -0.05 }, text: 'I 的吸电子诱导最弱，加成略慢；它离去最容易，但这一步本来就不决速。' },
      ],
    },
    {
      id: 'ewg', label: '吸电子基（Activating groups）', def: 0,
      options: [
        { label: '2,4-(NO₂)₂（本例）', text: '邻、对位两个硝基都能通过共振容纳负电荷，强活化。' },
        { label: '4-NO₂', dE: { TS1: 0.12, I: 0.13, TS2: 0.06 }, text: '只有对位硝基：负电荷仍能离域到硝基氧上，但稳定作用减弱，反应变慢（通常需要加热）。' },
        { label: '3-NO₂（间位）', dE: { TS1: 0.3, I: 0.32, TS2: 0.12 }, text: '间位硝基：负电荷只出现在 C2、C4、C6，不能共振进入间位硝基，只剩诱导稳定，活化很弱。' },
        { label: '无（氯苯）', dE: { TS1: 0.46, I: 0.46, TS2: 0.2 }, text: '未活化的氯苯在常规条件下基本不发生加成–消除 SNAr。在 NaNH₂/液氨等极强碱条件下，反应改走苯炔机理（消除–加成）。', jump: 'benzyne' },
      ],
    },
    {
      id: 'sol', label: '溶剂（Solvent）', def: 0,
      options: [
        { label: 'DMSO（极性非质子）', text: '极性非质子溶剂不以氢键溶剂化 CH₃O⁻，亲核试剂活性高。' },
        { label: 'CH₃OH（质子溶剂）', dE: { TS1: 0.07, I: 0.03 }, text: '甲醇以氢键溶剂化 CH₃O⁻，降低其能量和亲核性，TS1 相对升高，反应变慢。' },
      ],
    },
  ],
  caveats: [
    '存在争议：动力学同位素效应和计算研究表明，部分 SNAr 反应（尤其活化较弱、离去基团较好的体系）可能经协同机理（concerted SNAr）一步完成，Meisenheimer 结构只是过渡态而不是中间体。本动画按主流教材的两步加成–消除机理表示。',
    'Meisenheimer 中间体相对反应物的能量随底物、亲核试剂和溶剂变化很大，图中位置仅为示意。',
    '真实分子中 2-位硝基会因空阻部分扭出环平面，图中为清楚起见画成共平面。',
  ],
};
export default rx;
