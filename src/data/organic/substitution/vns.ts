import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, merge, tet3, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { AR, RING, SNAR_LUMO, lp3, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const { Cp } = RING;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
const ring = AR.ring([2, 3, 5, 6]);
const C4 = Cp(4);
const C1 = Cp(1);
const dUp4 = vnorm([-0.577, 0.816, 0]);
const dDn4 = vnorm([-0.577, -0.816, 0]);
const hint = vnorm([0.577, 0.816, 0]);
const N = vfrom(C1, X, 1.47);
const nitro: Pos = { N, Oa: vfrom(N, [0.462, 0, 0.887], 1.22), Ob: vfrom(N, [0.462, 0, -0.887], 1.22) };
const tA = tet3(dUp4, hint, 0);
const iH = tA[1][2] > tA[2][2] ? 1 : 2;
const iS = 3 - iH;
/* methylsulfonyl group: S along dS from its carbon; SO2_ROLL turns it about the C–S bond (chosen to keep the O away from ring H) */
const SO2_ROLL = 60;
const so2 = (S: Vec3, dS: Vec3): Pos => {
  const t = tet3(dS, Y, SO2_ROLL);
  const o: Pos = { S, Os1: vfrom(S, t[0], 1.44), Os2: vfrom(S, t[1], 1.44), Cs: vfrom(S, t[2], 1.77) };
  tet3(t[2], [1, 1, 1], 0).forEach((d, k) => (o['Hs' + (k + 1)] = vfrom(o.Cs, d, 1.09)));
  return o;
};
/* ⁻CHCl–SO2CH3 (Ca) approaching / bonded to C4 along -u */
const carb = (Ca: Vec3, u: Vec3, ClD = 1.79): Pos => {
  const t = tet3(u, hint, 0);
  return merge({ Ca, Ha: vfrom(Ca, t[iH], 1.09), Cl: vfrom(Ca, t[0], ClD) }, so2(vfrom(Ca, t[iS], 1.78), t[iS]));
};
/* methoxide O at position O, its methyl bent away from T */
const meo = (O: Vec3, T: Vec3): Pos => {
  const back = vnorm(vsub(T, O));
  const u = bent(back, [0, 0, 1], 110);
  const Cm = vfrom(O, u, 1.42);
  const o: Pos = { Om: O, Cm };
  tet3(u, Y, 0).forEach((d, k) => (o['Hm' + (k + 1)] = vfrom(Cm, d, 1.09)));
  return o;
};
const H4a = vfrom(C4, [-1, 0, 0], 1.08);
const H4c = vfrom(C4, dDn4, 1.1);
const CaW = vfrom(C4, dUp4, 1.55);
const park: Vec3 = [-2.6, -4.6, 1.4];
const Pf = vfrom(C4, [-1, 0, 0], 1.42);
const prod = merge<Pos>({ Ca: Pf, Ha: vfrom(Pf, bent(X, Z, 120), 1.08) }, so2(vfrom(Pf, bent(X, vmul(Z, -1), 120), 1.74), bent(X, vmul(Z, -1), 120)));
const P: Pos[] = [
  merge(ring, nitro, { H4: H4a }, carb(vfrom(C4, [-0.15, 1, 0], 3.6), vnorm([-0.15, 1, 0])), meo(park, H4c)),
  merge(ring, nitro, { H4: vfrom(C4, vnorm([-0.86, -0.5, 0]), 1.09) }, carb(vfrom(C4, [-0.4, 0.92, 0], 2.2), vnorm([-0.4, 0.92, 0])), meo(park, H4c)),
  merge(ring, nitro, { H4: H4c }, carb(CaW, dUp4), meo(park, H4c)),
  merge(ring, nitro, { H4: H4c }, carb(CaW, dUp4), meo(vfrom(H4c, dDn4, 2.2), H4c)),
  merge(ring, nitro, { H4: vfrom(C4, dDn4, 1.4) }, carb(vfrom(C4, dUp4, 1.48), dUp4, 2.3), meo(vfrom(C4, dDn4, 2.65), C4)),
  merge(ring, nitro, { H4: vfrom(C4, dDn4, 3.44), Cl: vfrom(CaW, tA[0], 3.8) }, prod, meo(vfrom(C4, dDn4, 4.4), C4)),
];
const nq = { N: '+', Ob: '−' };

const rx: Reaction = {
  id: 'vns',
  module: 'substitution',
  netCharge: -2,
  equation: 'PhNO₂ + ⁻CHCl–SO₂CH₃ + CH₃O⁻ → 4-O₂N–C₆H₄–C⁻H–SO₂CH₃ + CH₃OH + Cl⁻（酸化后得 ArCH₂SO₂CH₃）',
  view: { target: [-1.4, 0.2, 0.4], dir: [-0.2, 0.3, 1], dist: 20 },
  atoms: [
    ...AR.atoms([2, 3, 5, 6]),
    { id: 'H4', el: 'H' }, { id: 'N', el: 'N' }, { id: 'Oa', el: 'O' }, { id: 'Ob', el: 'O' }, { id: 'Ca', el: 'C' }, { id: 'Ha', el: 'H' }, { id: 'Cl', el: 'Cl' }, { id: 'S', el: 'S' },
    { id: 'Os1', el: 'O' }, { id: 'Os2', el: 'O' }, { id: 'Cs', el: 'C' }, { id: 'Hs1', el: 'H' }, { id: 'Hs2', el: 'H' }, { id: 'Hs3', el: 'H' },
    { id: 'Om', el: 'O' }, { id: 'Cm', el: 'C' }, { id: 'Hm1', el: 'H' }, { id: 'Hm2', el: 'H' }, { id: 'Hm3', el: 'H' },
  ],
  bonds: [
    ...AR.bonds([2, 3, 5, 6]),
    { a: 'C4', b: 'H4', o: 1 }, { a: 'C1', b: 'N', o: 1 }, { a: 'N', b: 'Oa', o: 2 }, { a: 'N', b: 'Ob', o: 1 }, { a: 'C4', b: 'Ca', o: 0 }, { a: 'Ca', b: 'Ha', o: 1 }, { a: 'Ca', b: 'Cl', o: 1 },
    { a: 'Ca', b: 'S', o: 1 }, { a: 'S', b: 'Os1', o: 2 }, { a: 'S', b: 'Os2', o: 2 }, { a: 'S', b: 'Cs', o: 1 }, { a: 'Cs', b: 'Hs1', o: 1 }, { a: 'Cs', b: 'Hs2', o: 1 }, { a: 'Cs', b: 'Hs3', o: 1 },
    { a: 'Om', b: 'Cm', o: 1 }, { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 }, { a: 'Om', b: 'H4', o: 0 },
  ],
  centers: { ring: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'], md: ['C1', 'C2', 'C3', 'C5', 'C6'], bz: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Ca'] },
  lps: [
    { id: 'caL', atom: 'Ca', toward: 'C4' },
    { id: 'mA', atom: 'Om', toward: 'H4' },
    { id: 'mB', atom: 'Om', tet: ['H4', 'Cm'], k: 0 },
    { id: 'mC', atom: 'Om', tet: ['H4', 'Cm'], k: 1 },
    { id: 'Oa1', atom: 'Oa', away: 'N', ang: 60, az: 0, ref: 'C1' },
    { id: 'Oa2', atom: 'Oa', away: 'N', ang: 60, az: 180, ref: 'C1' },
    { id: 'Ob1', atom: 'Ob', away: 'N', ang: 60, az: 0, ref: 'C1' },
    { id: 'Ob2', atom: 'Ob', away: 'N', ang: 60, az: 180, ref: 'C1' },
    { id: 'Ob3', atom: 'Ob', away: 'N', ang: 90, az: 90, ref: 'C1' },
    { id: 's11', atom: 'Os1', away: 'S', ang: 60, az: 0, hint: Y },
    { id: 's12', atom: 'Os1', away: 'S', ang: 60, az: 180, hint: Y },
    { id: 's21', atom: 'Os2', away: 'S', ang: 60, az: 0, hint: Y },
    { id: 's22', atom: 'Os2', away: 'S', ang: 60, az: 180, hint: Y },
    ...lp3('Cl', 'Ca', [0, 0, 1]),
    { id: 'ClL4', atom: 'Cl', toward: 'Ca', on: 0 },
  ],
  orbitals: [
    { id: 'nu', lobes: [{ at: 'Ca', toward: 'C4', len: 1.1, w: 0.6, ph: -1 }] },
    {
      id: 'lumo',
      lobes: SNAR_LUMO.flatMap((c, i) => pz('C' + (i + 1), -Math.sign(c) as 1 | -1, 0.5 + 0.3 * Math.abs(c), 0.42 + 0.12 * Math.abs(c))),
      nodes: [{ at: '@ring', normal: [-0.5, 0, 0.866], r: 1.6 }, { at: '@ring', normal: [-0.5, 0, -0.866], r: 1.6 }],
    },
    { id: 'mc', lobes: ['C1', 'C2', 'C3', 'C5', 'C6', 'N', 'Oa', 'Ob'].flatMap((a) => pz(a, 1, a[0] === 'C' ? 0.9 : 0.62, a[0] === 'C' ? 0.56 : 0.44)) },
    {
      id: 'e2',
      lobes: [
        { between: ['C4', 'H4'], w: 0.5, ph: 1 }, { at: 'Ca', away: 'Cl', len: 0.8, w: 0.5, ph: 1 }, { at: 'Ca', toward: 'Cl', len: 0.45, w: 0.32, ph: -1 },
        { at: 'Cl', toward: 'Ca', len: 0.6, w: 0.42, ph: 1 }, { at: 'Cl', away: 'Ca', len: 0.85, w: 0.52, ph: -1 },
      ],
      nodes: [{ between: ['Ca', 'Cl'], f: 0.45, r: 0.6 }],
    },
    { id: 'bz', lobes: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Ca', 'N', 'Oa', 'Ob'].flatMap((a) => pz(a, 1, a[0] === 'C' ? 0.85 : 0.6, a[0] === 'C' ? 0.54 : 0.42)) },
  ],
  arrows: [
    { id: 'v1', from: { lp: 'caL' }, to: { atom: 'C4' }, side: [0, 0, 1] },
    { id: 'v2', from: { bond: ['C3', 'C4'], off: [0, 0.35, 0] }, to: { atom: 'C3', off: [0, 0.5, 0] }, side: [0, 0.5, 1], bend: 0.4 },
    { id: 'v3', from: { lp: 'mA' }, to: { atom: 'H4' }, side: [0, 0, 1] },
    { id: 'v4', from: { bond: ['C4', 'H4'] }, to: { bond: ['C4', 'Ca'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'v5', from: { bond: ['Ca', 'Cl'] }, to: { atom: 'Cl' }, side: [0, 0, 1], bend: 0.5 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], q: { ...nq, Ca: '−', Om: '−' }, arrows: ['v1', 'v2'], orbs: ['nu', 'lumo'], ep: 0,
      text: '硝基苯与 α-氯代砜碳负离子 ⁻CHCl–SO₂CH₃（由第一当量碱生成）。碳负离子上同时带有离去基团 Cl。',
      orb: '碳负离子的 HOMO 与硝基苯的 LUMO（π*，在 C4（对位）和 C1 上系数较大，示意）重叠；进攻发生在连 H 的对位碳上。',
    },
    {
      title: '加成（TS1‡）', ts: true, pos: P[1], bonds: { 'C4-Ca': 0.5, 'C3-C4': 1.5 }, lp: { caL: 0.4 }, q: { ...nq, Ca: 'δ−', '@ring': 'δ−', Om: '−' }, arrows: ['v1', 'v2'], orbs: ['nu', 'lumo'], ep: 0.22,
      text: 'C–C 键部分形成，芳香性开始丧失。',
    },
    {
      title: 'σᴴ 加合物（σH adduct）', pos: P[2], bonds: { 'C4-Ca': 1, 'C3-C4': 1, 'C1-C2': 1.5, 'C2-C3': 1.5, 'C5-C6': 1.5, 'C6-C1': 1.5 }, lp: { caL: 0 }, q: { ...nq, '@md': '−', C3: 'δ−', C5: 'δ−', C1: 'δ−', Om: '−' }, orbs: ['mc'], ep: 0.42,
      text: 'C4 变为 sp³，同时连 H 和 CHCl(SO₂CH₃)；负电荷离域在环上并进入硝基（类似 Meisenheimer 络合物）。',
      orb: 'C4 脱离共轭后，其余五个环碳与硝基组成离域 π 体系，负电荷可分布到硝基氧上（p 轨道上叶同相，只表示连续重叠）。',
    },
    {
      title: 'β-消除 HCl（β-Elimination）', pos: P[3], q: { ...nq, '@md': '−', Om: '−' }, arrows: ['v3', 'v4', 'v5'], orbs: ['e2'], ep: 0.5,
      text: '第二当量碱（此处以 CH₃O⁻ 示意）夺取 C4 上的 H，C4–H 键的电子对形成 C4=Cα 键，同时 Cl⁻ 离去。离去基团 Cl 原本在亲核试剂上，现在“替代”环上的 H 离开，这就是“替代亲核取代”名称的由来。',
      orb: 'C4–H 键与 Cα–Cl 键处于反式共平面（antiperiplanar），σ(C–H) 与 σ*(C–Cl) 在 Cα 一侧同相重叠，有利于 E2 型消除。',
    },
    {
      title: '消除（TS2‡，决速步）', ts: true, pos: P[4], bonds: { 'C4-H4': 0.5, 'Om-H4': 0.5, 'Ca-Cl': 0.5, 'C4-Ca': 1.5 }, lp: { mA: 0.4, ClL4: 0.4 }, q: { ...nq, '@md': '−', Cl: 'δ−', Om: 'δ−' }, arrows: ['v3', 'v4', 'v5'], orbs: ['e2'], ep: 0.62,
      text: 'C–H 与 C–Cl 同时断裂。图中把这一步画成决速步（待核实）。',
    },
    {
      title: '硝基苄基负离子（Products）', pos: P[5],
      bonds: { 'C4-H4': 0, 'Om-H4': 1, 'Ca-Cl': 0, 'C4-Ca': 1.33, 'C3-C4': 1.5, 'C4-C5': 1.5, 'C1-C2': 1.5, 'C2-C3': 1.5, 'C5-C6': 1.5, 'C6-C1': 1.5 },
      lp: { mA: 0, ClL4: 1 }, q: { ...nq, '@bz': '−', Ca: 'δ−', C3: 'δ−', C5: 'δ−', Cl: '−' }, orbs: ['bz'], ep: 1,
      text: '得到对硝基苄基砜的碳负离子（负电荷离域在苄位碳、环和硝基上）、CH₃OH 和 Cl⁻。酸化后得到 4-O₂N–C₆H₄–CH₂SO₂CH₃：净结果是 CH₂SO₂CH₃ 取代了环上的 H。',
      orb: '苄位碳、苯环和硝基组成一个大的离域 π 体系（示意），负电荷被硝基强烈稳定。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.4, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.22, E: 0.62, type: 'TS', label: 'TS1‡' },
      { id: 'I', x: 0.42, E: 0.3, type: 'I', label: 'σᴴ 加合物' },
      { id: 'TS2', x: 0.62, E: 0.68, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'base', label: '碱的用量（Base）', def: 0,
      options: [
        { label: '≥ 2 当量（本例）', text: '第一当量碱生成碳负离子，第二当量碱完成 β-消除。' },
        { label: '1 当量', dE: { TS2: 0.25 }, text: '碱不足时 σᴴ 加合物难以消除，加成可逆地回到原料（图中示意为 TS2 升高）。' },
      ],
    },
    {
      id: 'lg', label: '碳负离子上的离去基团', def: 0,
      options: [
        { label: 'Cl（本例）', text: 'Cl 在亲核碳上，加成后与环上的 H 一起以 HCl 形式消除。' },
        { label: '无（⁻CH₂SO₂CH₃）', dE: { TS2: 0.45 }, text: '没有离去基团时 σᴴ 加合物不能通过消除芳构化，需要外加氧化剂（氧化亲核取代氢, ONSH）。' },
        { label: 'OPh', dE: { TS2: 0.06 }, text: 'PhO 也可作离去基团，但离去较慢。' },
      ],
    },
    {
      id: 'pos', label: '加成位置（Position）', def: 0,
      options: [
        { label: '对位（本例）', text: '对位加成：负电荷可共振到硝基上。' },
        { label: '邻位', dE: { TS1: 0.02, I: 0.02 }, text: '邻位同样被硝基活化；体积大的碳负离子更偏向对位（待核实）。' },
        { label: '间位', dE: { TS1: 0.3, I: 0.32 }, text: '间位加成时负电荷不能离域到硝基上，基本不发生。' },
      ],
    },
  ],
  caveats: [
    '实际 VNS 常用 t-BuOK/DMF 或 NaOH/DMSO 作碱，碳负离子多为 ⁻CHCl–SO₂Ph；此处用 CH₃O⁻ 与甲基砜示意，以减少原子数。',
    'β-消除是 E2 型协同过程还是先去质子（E1cB 型）尚有讨论；哪一步决速也随条件变化（待核实）。',
    '在 4-氯硝基苯等底物中，VNS 取代 H 往往比 SNAr 取代 Cl 更快（待核实）。VNS 由 Mąkosza 系统研究。',
  ],
};
export default rx;
