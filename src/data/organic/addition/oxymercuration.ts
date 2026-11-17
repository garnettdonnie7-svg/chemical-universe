import type { Factor, FactorResult, LpDef, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { basis, fill2, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { SUBST, alkenePair, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];

/** 1-hexene: C1 (=CH2, left) = C2 (origin); butyl chain B1–B4 on the front slot of C2, H2 at the back */
function skel(L: number, m1: number, f1: number, m2: number, f2: number) {
  const g = alkenePair(L, m1, f1, m2, f2);
  const p: Pos = { C1: g.Ca, C2: g.Cb };
  p.H1a = vfrom(g.Ca, g.a1, 1.09);
  p.H1b = vfrom(g.Ca, g.a2, 1.09);
  p.H2 = vfrom(g.Cb, g.b1, 1.09);
  // all-anti zigzag in the plane of the C2–B1 bond and +x, so the chain keeps its shape while C2 rehybridises
  const d1 = g.b2;
  const px = vnorm(vsub(X, vmul(d1, vdot(X, d1))));
  const d2 = vnorm(vadd(vmul(d1, 0.334), vmul(px, 0.943)));
  const C = ['C2', 'B1', 'B2', 'B3', 'B4'];
  [d1, d2, d1, d2].forEach((d, k) => (p[C[k + 1]] = vfrom(p[C[k]], d, 1.53)));
  let h = 0;
  for (let k = 1; k <= 3; k++) fill2(p[C[k]], p[C[k - 1]], p[C[k + 1]]).forEach((d) => (p['Bh' + ++h] = vfrom(p[C[k]], d, 1.09)));
  tet3(d2, Y, 60).forEach((d) => (p['Bh' + ++h] = vfrom(p.B4, d, 1.09)));
  return { p, g };
}
const HEX_ATOMS = [
  { id: 'C1', el: 'C' }, { id: 'C2', el: 'C' }, ...['H1a', 'H1b', 'H2'].map((id) => ({ id, el: 'H' })), ...SUBST.atoms('B', 'Bu'),
];
const hexBonds = (o12: number) => [
  { a: 'C1', b: 'C2', o: o12, ref: 'B1' }, { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, ...SUBST.bonds('C2', 'B', 'Bu'),
];

/**
 * Planar acetate: O1 bonded to a partner lying along -u from O1; v = in-plane hint.
 * ids = [O1, C, O2, CH3, H, H, H]; d1 / d2 = C–O1 / C–O2 lengths.
 */
function acetate(O1: Vec3, u: Vec3, v: Vec3, ids: string[], d1: number, d2: number): Pos {
  const [U, V, W] = basis(u, v);
  const L = (a: number, b: number): Vec3 => vadd(vmul(U, a), vmul(V, b));
  const C = vfrom(O1, L(0.5, 0.866), d1);
  const o: Pos = { [ids[0]]: O1, [ids[1]]: C, [ids[2]]: vfrom(C, L(-0.5, 0.866), d2) };
  const Me = vfrom(C, U, 1.51);
  o[ids[3]] = Me;
  tet3(U, W, 0).forEach((d, k) => (o[ids[4 + k]] = vfrom(Me, d, 1.09)));
  return o;
}
const ACO_HG = ['Om1', 'Cm', 'Om2', 'Cm3', 'Hm1', 'Hm2', 'Hm3'];
const ACO_FREE = ['Oc1', 'Cc', 'Oc2', 'Cc3', 'Hc1', 'Hc2', 'Hc3'];
const acAtoms = (ids: string[]) => ids.map((id) => ({ id, el: id[0] === 'O' ? 'O' : id[0] === 'C' ? 'C' : 'H' }));
const acBonds = (ids: string[]) => [
  { a: ids[1], b: ids[0], o: 1 }, { a: ids[1], b: ids[2], o: 2 }, { a: ids[1], b: ids[3], o: 1 },
  { a: ids[3], b: ids[4], o: 1 }, { a: ids[3], b: ids[5], o: 1 }, { a: ids[3], b: ids[6], o: 1 },
];
const carbonylLps = (O: string, C: string, ref: string): LpDef[] => [
  { id: O + 'a', atom: O, away: C, ang: 60, az: 0, ref }, { id: O + 'b', atom: O, away: C, ang: 60, az: 180, ref },
];
/** Hg with its acetate pointing along u */
const HgOAc = (Hg: Vec3, u: Vec3): Pos => ({ Hg, ...acetate(vfrom(Hg, u, 2.05), u, X, ACO_HG, 1.28, 1.23) });

/* ================= stage 1: oxymercuration ================= */
const s0 = skel(1.34, 0, 1, 0, 1);
const s1 = skel(1.39, 0.25, 1, 0.2, 1);
const s2 = skel(1.46, 0.45, 1, 0.35, 1);
const s3 = skel(1.5, 0.85, 1, 0, -1);
const s4 = skel(1.53, 1, 1, 1, -1);
const mid = (s: { p: Pos }) => vlerp(s.p.C1, s.p.C2, 0.5);
/* mercurinium: C1–Hg 2.25, C2–Hg 2.55 (C2 carries more positive charge) */
const HgI: Vec3 = [-1.223, 2.238, 0];
const uI = vnorm(vsub(HgI, mid(s2)));
const HgP = vfrom(s4.p.C1, s4.g.aX, 2.1);
/* the transferred proton Hw1 points down-back, away from the butyl chain, towards the acetate */
const NZ: Vec3 = [0, 0, -1];
const water = (O: Vec3, T: Vec3): Pos => {
  const t = tet3(vnorm(vsub(O, T)), NZ, 0);
  return { Ow: O, Hw1: vfrom(O, t[0], 0.97), Hw2: vfrom(O, t[2], 0.97) };
};
const OwP = vfrom(s4.p.C2, s4.g.bX, 1.45);
const tO = tet3(s4.g.bX, NZ, 0);
const t0 = tO[0];
const oxonium: Pos = { Ow: OwP, Hw1: vfrom(OwP, t0, 0.98), Hw2: vfrom(OwP, tO[2], 0.98) };
const AcO = (d: number, dH?: number): Pos => {
  const o = acetate(vfrom(OwP, t0, d), t0, Z, ACO_FREE, dH ? 1.32 : 1.26, dH ? 1.21 : 1.26);
  return dH ? { ...o, Hw1: vfrom(OwP, t0, dH) } : o;
};
const W0 = vadd(s0.p.C2, [0.35, -3.3, 0.2]);
const OXY_P: Pos[] = [
  { ...s0.p, ...HgOAc(vadd(mid(s0), [-0.2, 3.4, 0]), Y), ...water(W0, s0.p.C2), ...AcO(5.2) },
  { ...s1.p, ...HgOAc(vadd(mid(s1), [-0.3, 2.75, 0]), Y), ...water(W0, s1.p.C2), ...AcO(5.2) },
  { ...s2.p, ...HgOAc(HgI, uI), ...water(vadd(s2.p.C2, [0.3, -3.0, 0.1]), s2.p.C2), ...AcO(5.0) },
  {
    ...s3.p, ...HgOAc(vfrom(s3.p.C1, vnorm(vlerp(vnorm(vsub(HgI, s2.p.C1)), s4.g.aX, 0.7)), 2.2), vnorm(vlerp(uI, s4.g.aX, 0.7))),
    ...water(vfrom(s3.p.C2, s3.g.bX, 2.05), s3.p.C2), ...AcO(4.6),
  },
  { ...s4.p, ...HgOAc(HgP, s4.g.aX), ...oxonium, ...AcO(2.62) },
  { ...s4.p, ...HgOAc(HgP, s4.g.aX), ...oxonium, ...AcO(2.45), Hw1: vfrom(OwP, t0, 1.22) },
  { ...s4.p, ...HgOAc(HgP, s4.g.aX), ...oxonium, ...AcO(3.7, 2.72) },
];
const OW_B = { owB: { opp: ['Hw1', 'Hw2', 'C2'] } };

const OXY: Partial<ReactionBody> = {
  netCharge: 0,
  equation: 'CH₂=CH(CH₂)₃CH₃ + ⁺HgOAc + H₂O + AcO⁻ → AcOHg–CH₂CH(OH)(CH₂)₃CH₃ + AcOH',
  view: { target: [-0.4, 0.6, 0.6], dir: [-0.35, -0.1, 1], dist: 20 },
  atoms: [...HEX_ATOMS, { id: 'Hg', el: 'Hg' }, ...acAtoms(ACO_HG), { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' }, ...acAtoms(ACO_FREE)],
  bonds: [
    ...hexBonds(2), { a: 'Hg', b: 'Om1', o: 1 }, ...acBonds(ACO_HG), { a: 'C1', b: 'Hg', o: 0 }, { a: 'C2', b: 'Hg', o: 0 },
    { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'C2', b: 'Ow', o: 0 }, ...acBonds(ACO_FREE), { a: 'Oc1', b: 'Hw1', o: 0 },
  ],
  centers: { merc: ['C1', 'C2', 'Hg'] },
  lps: [
    { id: 'om1a', atom: 'Om1', tet: ['Hg', 'Cm'], k: 0 }, { id: 'om1b', atom: 'Om1', tet: ['Hg', 'Cm'], k: 1 }, ...carbonylLps('Om2', 'Cm', 'Cm3'),
    { id: 'owA', atom: 'Ow', toward: 'C2' }, { id: 'owB', atom: 'Ow', opp: ['Hw1', 'Hw2', 'C2'] }, { id: 'owH', atom: 'Ow', toward: 'Hw1', on: 0 },
    { id: 'ocA', atom: 'Oc1', toward: 'Hw1' }, { id: 'ocB', atom: 'Oc1', tet: ['Cc', 'Hw1'], k: 0 }, { id: 'ocC', atom: 'Oc1', tet: ['Cc', 'Hw1'], k: 1 }, ...carbonylLps('Oc2', 'Cc', 'Cc3'),
  ],
  orbitals: [
    { id: 'piHg', lobes: [...pz('C1', 1, 0.95, 0.62), ...pz('C2', 1, 0.95, 0.62), { at: 'Hg', dir: [0, -1, 0], len: 1.0, w: 0.75, ph: 1 }] },
    {
      id: 'merc',
      lobes: [
        { at: 'C2', away: 'Hg', len: 1.15, w: 0.68, ph: 1 }, { at: 'C1', away: 'Hg', len: 0.7, w: 0.45, ph: 1 }, { at: 'Hg', toward: 'C2', len: 0.8, w: 0.55, ph: -1 },
        { at: 'Ow', toward: 'C2', len: 0.95, w: 0.56, ph: 1 },
      ],
    },
  ],
  arrows: [
    { id: 'm1', from: { bond: ['C1', 'C2'] }, to: { atom: 'Hg' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'w1', from: { lp: 'owA' }, to: { atom: 'C2' }, side: [1, 0, 0] },
    { id: 'w2', from: { bond: ['C2', 'Hg'] }, to: { bond: ['C1', 'Hg'] }, side: [1, 0, 0], bend: 0.5 },
    { id: 'd1', from: { lp: 'ocA' }, to: { atom: 'Hw1' }, side: [0, -1, 0] },
    { id: 'd2', from: { bond: ['Ow', 'Hw1'] }, to: { atom: 'Ow' }, side: [0, -1, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: OXY_P[0], q: { Hg: '+', Oc1: '−' }, arrows: ['m1'], orbs: ['piHg'], ep: 0,
      text: 'Hg(OAc)₂ 在含水 THF 中部分离解为 ⁺HgOAc 和 AcO⁻（预平衡，图中从离解后开始）。⁺HgOAc 是软的亲电试剂，与烯烃 π 电子作用。',
      orb: 'π 键（HOMO）与 Hg 的空 6s 轨道（LUMO，图中画成指向双键的一叶）同相重叠，形成三中心两电子键。',
    },
    {
      title: '过渡态 1（TS1‡）', ts: true, pos: OXY_P[1], bonds: { 'C1-C2': 1.5, 'C1-Hg': 0.25, 'C2-Hg': 0.25 }, q: { Hg: 'δ+', C2: 'δ+', Oc1: '−' }, arrows: ['m1'], orbs: ['piHg'], ep: 0.18,
      text: 'π 电子流向 Hg，两个碳同时与 Hg 作用。',
    },
    {
      title: '汞鎓离子（Mercurinium ion）', pos: OXY_P[2], bonds: { 'C1-C2': 1, 'C1-Hg': 0.5, 'C2-Hg': 0.5 }, q: { '@merc': '+', C2: 'δ+', Oc1: '−' }, orbs: ['merc'], arrows: ['w1', 'w2'], ep: 0.34,
      text: '生成桥连的汞鎓离子：π 电子对分布在 C1、C2、Hg 三个原子上（三中心两电子键，图中两根 C–Hg 半键）。正电荷较多地分布在取代较多的 C2 上，但没有游离的碳正离子，所以不发生重排。',
      orb: '开环轨道 σ*(C–Hg) 在 C2 上的系数较大，水的孤对电子从 Hg 的对面对准 C2 的大叶。',
    },
    {
      title: '过渡态 2（TS2‡，决速步，水从背面进攻 C2）', ts: true, pos: OXY_P[3], bonds: { 'C1-Hg': 0.75, 'C2-Hg': 0.25, 'C2-Ow': 0.5 }, lp: { owA: 0.5 }, lpSpec: OW_B, q: { C2: 'δ+', Ow: 'δ+', Oc1: '−' }, orbs: ['merc'], arrows: ['w1', 'w2'], ep: 0.5,
      text: '水进攻取代较多的 C2（Markovnikov 方向），方向与 Hg 相反（反式加成）；C2–Hg 作用转移到 C1 上，变成 C1–Hg σ 键。',
      orb: '水的孤对电子（HOMO）与 σ*(C2–Hg) 在 C2 背面的大叶同相重叠。',
    },
    {
      title: '氧鎓离子（Oxonium ion）', pos: OXY_P[4], bonds: { 'C1-Hg': 1, 'C2-Hg': 0, 'C2-Ow': 1 }, lp: { owA: 0 }, lpSpec: OW_B, q: { Ow: '+', Oc1: '−' }, arrows: ['d1', 'd2'], ep: 0.64,
      text: 'Hg 在 C1 上方、OH₂⁺ 在 C2 下方（反式）。乙酸根作为碱夺取 O 上的质子。',
    },
    {
      title: '过渡态 3（TS3‡，质子转移）', ts: true, pos: OXY_P[5], bonds: { 'Ow-Hw1': 0.5, 'Oc1-Hw1': 0.5 }, lp: { ocA: 0.5, owH: 0.5 }, lpSpec: OW_B, q: { Ow: 'δ+', Oc1: 'δ−' }, arrows: ['d1', 'd2'], ep: 0.78,
      text: '质子转移。',
    },
    {
      title: '有机汞醇（Organomercury alcohol）', pos: OXY_P[6], bonds: { 'Ow-Hw1': 0, 'Oc1-Hw1': 1 }, lp: { ocA: 0, owH: 1 }, lpSpec: { owB: { tet: ['C2', 'Hw2'], k: 0 }, owH: { tet: ['C2', 'Hw2'], k: 1 } }, ep: 1,
      text: '得到 1-(乙酰氧汞基)-2-己醇 + 乙酸。下一步用 NaBH₄ 把 C–Hg 换成 C–H（切换“阶段”查看）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.35, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.18, E: 0.6, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.34, E: 0.45, type: 'I', label: '汞鎓离子' },
      { id: 'TS2', x: 0.5, E: 0.72, type: 'TS', label: 'TS2‡（决速）' },
      { id: 'I2', x: 0.64, E: 0.3, type: 'I', label: '氧鎓离子' },
      { id: 'TS3', x: 0.78, E: 0.36, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.15, type: 'P', label: '有机汞醇' },
    ],
  },
  caveats: [
    '汞鎓离子的桥连程度、以及第一步与第二步哪一步是决速步，随底物和溶剂而变；图中按“亲核开环较慢”示意（待核实）。',
    'Hg 用元素 Hg 表示，其 5d¹⁰ 电子与 C–Hg 键的相对论效应未画出。',
  ],
};

/* ================= stage 2: demercuration (radical chain, propagation steps) ================= */
const d0 = skel(1.49, 0.25, 1, 1, -1);
const d1 = skel(1.51, 0.6, 1, 1, -1);
const d2 = skel(1.53, 1, 1, 1, -1);
const radical = (s: ReturnType<typeof skel>): Pos => {
  const O = vfrom(s.p.C2, s.g.bX, 1.43);
  const t = tet3(s.g.bX, X, 0);
  return { ...s.p, Ow: O, Ho: vfrom(O, t[0], 0.97) };
};
/* R′–Hg–H above C1; R′ (a methyl standing for another 2-hydroxyhexyl group) points up */
const dH = d1.g.aX;
const rHg = (Hh: Vec3, dHHg: number, dHgC: number, back = 0): Pos => {
  const Hg = vadd(vfrom(Hh, dH, dHHg), [back, 0, 0]);
  const Cr = vfrom(Hg, dH, dHgC);
  const o: Pos = { Hh, Hg, Cr };
  tet3(dH, Z, 0).forEach((d, k) => (o['Hr' + (k + 1)] = vfrom(Cr, d, 1.09)));
  return o;
};
const C1P = d2.p.C1;
const HhP = vfrom(C1P, d2.g.aX, 1.09);
const DEM_P: Pos[] = [
  { ...radical(d0), ...rHg(vfrom(d0.p.C1, dH, 2.7), 1.7, 2.1) },
  { ...radical(d1), ...rHg(vfrom(d1.p.C1, dH, 1.55), 1.95, 2.12) },
  { ...radical(d2), ...rHg(HhP, 3.0, 2.15) },
  { ...radical(d2), ...rHg(HhP, 3.3, 2.65) },
  { ...radical(d2), ...rHg(HhP, 3.5, 3.8) },
];

const DEMERC: Partial<ReactionBody> = {
  netCharge: 0,
  equation: '链增长：R• + R′HgH → RH + R′Hg•；R′Hg• → R′• + Hg(0)（RH = 2-己醇）',
  view: { target: [-0.5, 1.6, 0.6], dir: [-0.45, 0.4, 1], dist: 20 },
  atoms: [
    ...HEX_ATOMS, { id: 'Ow', el: 'O' }, { id: 'Ho', el: 'H' },
    { id: 'Hh', el: 'H' }, { id: 'Hg', el: 'Hg' }, { id: 'Cr', el: 'C', lab: 'R′' }, { id: 'Hr1', el: 'H' }, { id: 'Hr2', el: 'H' }, { id: 'Hr3', el: 'H' },
  ],
  bonds: [
    ...hexBonds(1), { a: 'C2', b: 'Ow', o: 1 }, { a: 'Ow', b: 'Ho', o: 1 },
    { a: 'Hg', b: 'Hh', o: 1 }, { a: 'C1', b: 'Hh', o: 0 }, { a: 'Hg', b: 'Cr', o: 1 }, { a: 'Cr', b: 'Hr1', o: 1 }, { a: 'Cr', b: 'Hr2', o: 1 }, { a: 'Cr', b: 'Hr3', o: 1 },
  ],
  centers: {},
  lps: [
    { id: 'owB', atom: 'Ow', tet: ['C2', 'Ho'], k: 0 }, { id: 'owH', atom: 'Ow', tet: ['C2', 'Ho'], k: 1 },
    { id: 'c1R', atom: 'C1', e: 1, dir: [0, 1, 0] },
    { id: 'hgR', atom: 'Hg', e: 1, toward: 'Hh', on: 0 },
    { id: 'hgL', atom: 'Hg', away: 'Cr', on: 0 },
    { id: 'crR', atom: 'Cr', e: 1, toward: 'Hg', on: 0 },
  ],
  orbitals: [
    { id: 'somo', lobes: [...pz('C1', 1, 1.0, 0.62), { between: ['Hg', 'Hh'], w: 0.5, ph: 1 }] },
    { id: 'hgc', lobes: [{ between: ['Hg', 'Cr'], w: 0.55, ph: 1 }] },
  ],
  arrows: [
    { id: 'h1', half: true, from: { lp: 'c1R' }, to: { bond: ['C1', 'Hh'] }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'h2', half: true, from: { bond: ['Hg', 'Hh'] }, to: { bond: ['C1', 'Hh'] }, side: [1, 0, 0], bend: 0.5 },
    { id: 'h3', half: true, from: { bond: ['Hg', 'Hh'] }, to: { atom: 'Hg' }, side: [1, 0, 0], bend: 0.6 },
    { id: 'h4', half: true, from: { bond: ['Hg', 'Cr'] }, to: { atom: 'Cr' }, side: [1, 0, 0], bend: 0.5 },
    { id: 'h5', half: true, from: { bond: ['Hg', 'Cr'] }, to: { atom: 'Hg' }, side: [-1, 0, 0], bend: 0.5 },
  ],
  keyframes: [
    {
      title: '碳自由基 + R′HgH（Alkyl radical + R′HgH）', pos: DEM_P[0], radicals: ['C1'], exceptions: { C1: 'radical' }, arrows: ['h1', 'h2', 'h3'], orbs: ['somo'], ep: 0,
      text: 'NaBH₄ 先把 RHg–OAc 换成 RHg–H（图中略去）。RHgH 很不稳定，引发产生的碳自由基 R• 从另一分子 R′HgH 上夺取氢原子。R′ 用一个 CH₃ 代表（实际是同一种 2-羟基己基）。',
      orb: 'C1 的 SOMO（单占 p 轨道）与很弱的 Hg–H σ 键作用，H 原子从 Hg 转移到 C1。',
    },
    {
      title: '过渡态 1（TS1‡，夺氢）', ts: true, pos: DEM_P[1], bonds: { 'C1-Hh': 0.5, 'Hg-Hh': 0.5 }, lp: { c1R: 0.5, hgR: 0.5 }, arrows: ['h1', 'h2', 'h3'], orbs: ['somo'], ep: 0.25,
      text: '单电子转移用鱼钩箭头：C1 的单电子与 Hg–H 键中的一个电子配对成 C1–H 键，另一个电子留在 Hg 上。',
    },
    {
      title: '2-己醇 + R′Hg•（Alkane C–H formed）', pos: DEM_P[2], bonds: { 'C1-Hh': 1, 'Hg-Hh': 0 }, lp: { c1R: 0, hgR: 1 }, lpSpec: { hgR: { away: 'Cr' } }, radicals: ['Hg'], arrows: ['h4', 'h5'], orbs: ['hgc'], ep: 0.5,
      text: 'C1 得到 H，生成 2-己醇（OH 位置不变，整体为 Markovnikov 水合产物）。剩下的 R′Hg• 是汞自由基。',
      orb: 'R′–Hg 键很弱，R′Hg• 很容易发生 C–Hg 均裂。',
    },
    {
      title: '过渡态 2（TS2‡，C–Hg 均裂）', ts: true, pos: DEM_P[3], bonds: { 'Hg-Cr': 0.5 }, lp: { hgR: 0.5, hgL: 0.5, crR: 0.5 }, lpSpec: { hgR: { away: 'Cr' } }, arrows: ['h4', 'h5'], orbs: ['hgc'], ep: 0.68,
      text: 'C–Hg 键均裂：一个电子给 R′，一个电子给 Hg。',
    },
    {
      title: 'Hg(0) + R′•（链传递）', pos: DEM_P[4], bonds: { 'Hg-Cr': 0 }, lp: { hgR: 0, hgL: 1, crR: 1 }, radicals: ['Cr'], exceptions: { Cr: 'radical' }, ep: 1,
      text: '析出单质汞（灰色沉淀），生成新的碳自由基 R′•，它再去夺取下一分子 R′HgH 的氢，链反应继续。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.55, type: 'R', label: 'R• + R′HgH' },
      { id: 'TS1', x: 0.25, E: 0.68, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.5, E: 0.38, type: 'I', label: 'RH + R′Hg•' },
      { id: 'TS2', x: 0.68, E: 0.48, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.25, type: 'P', label: 'Hg + R′•' },
    ],
  },
  caveats: [
    '脱汞经自由基链机理（存在争议：链引发方式、RHgH 是否全部经自由基途径分解，文献看法不完全一致）。另一种观点认为部分产物经 RHgH 的非自由基途径直接生成；本页按主流教材画自由基链增长两步。',
    '图中 R′ 用 CH₃ 代替另一分子 2-羟基己基，只是为了减少原子数。',
    '因为经过平面（或快速翻转）的碳自由基，C–Hg 碳原来的构型在脱汞时不保留；用 NaBD₄ 时 D 进入该碳且立体化学混乱，这是自由基机理的证据之一。',
  ],
};

const factors: Factor[] = [
  {
    id: 'stage', label: '阶段（Stage）', def: 0,
    options: [
      { label: '羟汞化（Hg(OAc)₂ / H₂O）', variant: 'oxy', text: '第一阶段：经汞鎓离子，水按 Markovnikov 方向反式加成。' },
      { label: '脱汞（NaBH₄）', variant: 'demerc', text: '第二阶段：C–Hg 被 C–H 取代，经碳自由基（存在争议，见下方说明）。' },
    ],
  },
  {
    id: 'sub', label: '底物（Substrate）', def: 0,
    options: [
      { label: '1-己烯（本例）', text: '单取代烯烃，OH 加到 C2，最终得到 2-己醇。' },
      { label: '3,3-二甲基-1-丁烯', dE: { TS2: 0.04 }, text: '汞鎓离子中没有游离碳正离子，不发生甲基迁移，最终得到未重排的 3,3-二甲基-2-丁醇（酸催化水合则得到重排产物）。', jump: 'acid-hydration' },
    ],
  },
  {
    id: 'nuc', label: '溶剂 / 亲核试剂（Nucleophile）', def: 0,
    options: [
      { label: 'H₂O / THF（本例）', text: '得到醇。' },
      { label: 'ROH（烷氧汞化）', dE: { TS2: 0.03 }, text: '醇作为亲核试剂开环，脱汞后得到醚（Markovnikov 方向），常用 Hg(O₂CCF₃)₂。' },
    ],
  },
  {
    id: 'hsrc', label: '脱汞试剂（Hydride source）', def: 0,
    options: [
      { label: 'NaBH₄（本例）', text: 'C–Hg 变为 C–H。' },
      { label: 'NaBD₄', text: 'D 进入原来连 Hg 的碳；该碳若为手性中心，构型会混乱，支持自由基中间体。' },
    ],
  },
];
/* factor energy shifts belong to the oxymercuration profile only */
function evalFactors(sel: Record<string, number>): FactorResult {
  const demerc = (sel.stage ?? 0) === 1;
  const dE: Record<string, number> = {};
  const lines: { f: string; t: string }[] = [];
  const jumps: string[] = [];
  factors.forEach((F) => {
    if (F.id === 'hsrc' && !demerc) return;
    if ((F.id === 'sub' || F.id === 'nuc') && demerc) return;
    const o = F.options[sel[F.id] ?? F.def ?? 0];
    for (const k in o.dE ?? {}) dE[k] = (dE[k] ?? 0) + o.dE![k];
    if (o.text) lines.push({ f: F.label.replace(/（.*$/, ''), t: o.text });
    if (o.jump) jumps.push(o.jump);
  });
  return { dE, lines, jumps };
}

const rx: Reaction = {
  id: 'oxymercuration',
  module: 'addition',
  ...(OXY as ReactionBody),
  factors,
  evalFactors,
  variantFactor: 'stage',
  variants: { oxy: OXY, demerc: DEMERC },
};
export default rx;
