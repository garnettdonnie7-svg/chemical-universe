import type { Factor, FactorResult, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { basis, fill2, tet3, vadd, vdot, vfrom, vmul, vnorm } from '../../../engine/geom.ts';
import { CYHEX_ATOMS, cyclohexene, cyhexBonds, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];

/**
 * 1-methylcyclohexene: the cyclohexene builder with H1 replaced by a methyl (Cm, Hm1–3) on the front slot of C1.
 * H (from B–H) adds to C1 and B to C2, both from +y (syn addition).
 */
function ring(L: number, m1: number, m2: number) {
  const r = cyclohexene(L, m1, 1, m2, 1);
  const p: Pos = { ...r.p };
  delete p.H1;
  p.Cm = vfrom(r.g.Ca, r.g.a2, 1.51);
  tet3(r.g.a2, Y, 60).forEach((d, k) => (p['Hm' + (k + 1)] = vfrom(p.Cm, d, 1.09)));
  return { p, g: r.g };
}
const RING_ATOMS = [...CYHEX_ATOMS.filter((a) => a.id !== 'H1'), { id: 'Cm', el: 'C' }, { id: 'Hm1', el: 'H' }, { id: 'Hm2', el: 'H' }, { id: 'Hm3', el: 'H' }];
const ringBonds = (o12: number) => [
  ...cyhexBonds(o12).filter((b) => b.b !== 'H1'), { a: 'C1', b: 'Cm', o: 1 }, { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
];
/** BH2 hydrogens: trigonal in the plane of (B→partner, w) when tri, otherwise the two free tetrahedral slots */
const bh2tri = (B: Vec3, toPartner: Vec3, w: Vec3): Pos => {
  const [U, V] = basis(vmul(toPartner, -1), w);
  return { Hb2: vfrom(B, vadd(vmul(U, 0.5), vmul(V, 0.866)), 1.19), Hb3: vfrom(B, vadd(vmul(U, 0.5), vmul(V, -0.866)), 1.19) };
};
const bh2tet = (B: Vec3, n1: Vec3, n2: Vec3, side: Vec3): Pos => {
  const [u, v] = fill2(B, n1, n2);
  const [a, b] = vdot(u, side) >= vdot(v, side) ? [u, v] : [v, u]; // Hb2 on the same side as in the trigonal frames
  return { Hb2: vfrom(B, a, 1.21), Hb3: vfrom(B, b, 1.21) };
};

/* ================= stage 1: hydroboration (one concerted four-centre step) ================= */
const h0 = ring(1.34, 0, 0);
const h1 = ring(1.42, 0.35, 0.35);
const h2 = ring(1.53, 1, 1);
const B0: Vec3 = [0.1, 2.9, 0];
const BTS: Vec3 = [-0.05, 2.0, 0];
const HbTS: Vec3 = [-1.25, 1.44, 0];
const BP = vfrom(h2.p.C2, h2.g.bX, 1.57);
const HB_P: Pos[] = [
  { ...h0.p, B: B0, Hb1: vadd(B0, [-1.19, 0, 0]), ...bh2tri(B0, [-1, 0, 0], Z) },
  { ...h1.p, B: BTS, Hb1: HbTS, ...bh2tet(BTS, h1.p.C2, HbTS, Z) },
  { ...h2.p, B: BP, Hb1: vfrom(h2.p.C1, h2.g.aX, 1.09), ...bh2tri(BP, vmul(h2.g.bX, -1), Z) },
];
const HB: Partial<ReactionBody> = {
  netCharge: 0,
  equation: '1-甲基环己烯 + BH₃ → (trans-2-甲基环己基)BH₂（顺式加成，B 在取代较少的碳上）',
  view: { target: [-0.7, 1, -1], dir: [-0.3, 0.45, 1], dist: 16 },
  atoms: [...RING_ATOMS, { id: 'B', el: 'B' }, { id: 'Hb1', el: 'H' }, { id: 'Hb2', el: 'H' }, { id: 'Hb3', el: 'H' }],
  bonds: [...ringBonds(2), { a: 'B', b: 'Hb1', o: 1 }, { a: 'B', b: 'Hb2', o: 1 }, { a: 'B', b: 'Hb3', o: 1 }, { a: 'C2', b: 'B', o: 0 }, { a: 'C1', b: 'Hb1', o: 0 }],
  centers: {},
  lps: [],
  orbitals: [{ id: 'piB', lobes: [...pz('C1', 1, 0.95, 0.62), ...pz('C2', 1, 0.95, 0.62), ...pz('B', -1, 1.0, 0.62)] }],
  arrows: [
    { id: 'a1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C2', 'B'] }, side: [1, 0, 0], bend: 0.4 },
    { id: 'a2', from: { bond: ['B', 'Hb1'] }, to: { bond: ['C1', 'Hb1'] }, side: [-1, 0, 0], bend: 0.5 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: HB_P[0], exceptions: { B: 'electron-deficient' }, arrows: ['a1', 'a2'], orbs: ['piB'], ep: 0,
      text: 'BH₃（实际以 BH₃·THF 形式加入）的 B 只有 6 个价电子，有一个空 p 轨道，是 Lewis 酸。它从环的一面接近 C=C。',
      orb: 'π 键（HOMO）与 B 的空 p 轨道（LUMO）同相重叠；同时 B–H 键的电子流向 C1，这一步是协同的。',
    },
    {
      title: '四中心过渡态（Four-centre TS‡）', ts: true, pos: HB_P[1], bonds: { 'C1-C2': 1.5, 'C2-B': 0.5, 'C1-Hb1': 0.5, 'B-Hb1': 0.5 }, q: { C1: 'δ+', B: 'δ−' }, arrows: ['a1', 'a2'], orbs: ['piB'], ep: 0.4,
      text: 'C2–B 与 C1–H 键在同一过渡态中形成，所以 H 与 B 从同一面加上（顺式加成），不经碳正离子、不重排。C2–B 键形成得比 C1–H 键早一些，C1 上出现部分正电荷，而 C1 连有甲基，能更好地容纳它。',
    },
    {
      title: '烷基硼烷（Alkylborane）', pos: HB_P[2], bonds: { 'C1-C2': 1, 'C2-B': 1, 'C1-Hb1': 1, 'B-Hb1': 0 }, exceptions: { B: 'electron-deficient' }, ep: 1,
      text: 'B 加在取代较少的 C2 上（空间位阻小，且 C1 能稳定部分正电荷）：这就是“反 Markovnikov”方向。新加上的 H 与 B 在环的同一面，因此甲基与 B 在两面（反式）。实际上 BH₃ 会继续与烯烃反应，生成二烷基硼烷。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '烯烃 + BH₃' },
      { id: 'TS1', x: 0.4, E: 0.85, type: 'TS', label: '四中心 TS‡' },
      { id: 'P', x: 1, E: 0.15, type: 'P', label: '烷基硼烷' },
    ],
  },
  caveats: [
    '实际反应常先形成烯烃–BH₃ 的 π 络合物，再经四中心过渡态；图中合为一步。BH₃ 以 THF 络合物形式存在，需先解离。',
    '对 1-甲基环己烯，BH₃ 一般只加成两次（位阻），生成二烷基硼烷；图中只画一次加成。',
  ],
};

/* ================= stage 2: oxidation with H2O2 / NaOH ================= */
/* local frame at C2: U = C2→B (out of the ring face), V in-plane, W = U × V */
const [U, V, W] = basis(h2.g.bX, [1, 0, 0]);
const L = (u: number, v: number, w = 0): Vec3 => vadd(h2.p.C2, vadd(vadd(vmul(U, u), vmul(V, v)), vmul(W, w)));
const HpOf = (Ob: Vec3): Vec3 => vfrom(Ob, vnorm(vadd(vmul(V, 0.35), vmul(W, 0.94))), 0.97);
const ringP = h2.p;
const Hc1 = vfrom(ringP.C1, h2.g.aX, 1.09);
const OX_FRAMES = (() => {
  const P: Pos[] = [];
  const B0x = L(1.57, 0);
  // R: alkylborane (trigonal, p orbital along V) + HOO⁻ approaching along V
  let Oa = L(1.95, 2.9);
  let Ob = vfrom(Oa, U, 1.47);
  P.push({ ...ringP, Hb1: Hc1, B: B0x, ...bh2tri(B0x, vmul(U, -1), W), Oa, Ob, Hp: HpOf(Ob) });
  // TS1: Oa adds to B
  const B1 = L(1.6, 0);
  Oa = L(1.95, 2.0);
  Ob = vfrom(Oa, U, 1.47);
  P.push({ ...ringP, Hb1: Hc1, B: B1, ...bh2tet(B1, ringP.C2, Oa, W), Oa, Ob, Hp: HpOf(Ob) });
  // I1: boronate; O–O antiperiplanar to the migrating C2–B bond
  const B2 = L(1.62, 0);
  Oa = L(2.11, 1.42);
  Ob = vfrom(Oa, U, 1.47);
  P.push({ ...ringP, Hb1: Hc1, B: B2, ...bh2tet(B2, ringP.C2, Oa, W), Oa, Ob, Hp: HpOf(Ob) });
  // TS2: C2 bridges B and Oa (1,2-shift), HO⁻ leaving
  const B3 = L(1.65, -0.72);
  Oa = L(1.65, 0.72);
  Ob = vfrom(Oa, U, 1.95);
  P.push({ ...ringP, Hb1: Hc1, B: B3, ...bh2tet(B3, ringP.C2, Oa, W), Oa, Ob, Hp: HpOf(Ob) });
  // I2: borinate ester H2B–O–R + HO⁻
  const Oa4 = L(1.43, 0);
  const B4 = L(2.11, -1.18);
  const pDir = vnorm(vadd(vmul(U, 0.866), vmul(V, 0.5)));
  Ob = L(4.6, 1.2);
  P.push({ ...ringP, Hb1: Hc1, Oa: Oa4, B: B4, ...bh2tri(B4, vnorm(vadd(vmul(U, -0.5), vmul(V, 0.866))), W), Ob, Hp: HpOf(Ob) });
  // TS3: HO⁻ adds to B
  Ob = vfrom(B4, pDir, 2.0);
  P.push({ ...P[4], Ob, Hp: HpOf(Ob), ...bh2tet(B4, Oa4, Ob, W) });
  // I3: tetracoordinate borate
  const Ob6 = vfrom(B4, pDir, 1.48);
  P.push({ ...P[4], Ob: Ob6, Hp: HpOf(Ob6), ...bh2tet(B4, Oa4, Ob6, W) });
  // TS4 / P: B–OR breaks, H2B–OH leaves as a unit
  const away = vnorm(vadd(vmul(U, 0.5), vmul(V, -0.866)));
  const shift = (d: number): Pos => {
    const o: Pos = {};
    for (const k of ['B', 'Ob', 'Hp', 'Hb2', 'Hb3']) o[k] = vfrom(P[6][k], away, d);
    return o;
  };
  P.push({ ...P[6], ...shift(0.6) });
  P.push({ ...P[6], ...shift(1.8) });
  return P;
})();
const OA_RO = { oaN: { away: 'C2', ang: 70.5, az: 0, hint: [1, 0, 0] as Vec3 }, oa2: { away: 'C2', ang: 70.5, az: 120, hint: [1, 0, 0] as Vec3 }, oa3: { away: 'C2', ang: 70.5, az: 240, hint: [1, 0, 0] as Vec3 } };
const OA_EST = { oa2: { tet: ['C2', 'B'] as [string, string], k: 0 as const }, oa3: { tet: ['C2', 'B'] as [string, string], k: 1 as const } };
const OB_HO = { ob1: { tet: ['Hp', 'B'] as [string, string], k: 0 as const }, ob2: { tet: ['Hp', 'B'] as [string, string], k: 1 as const }, obN: { toward: 'B' } };

const OX: Partial<ReactionBody> = {
  netCharge: -1,
  equation: 'R–BH₂ + HOO⁻ → R–O–BH₂ + HO⁻；R–O–BH₂ + HO⁻ → RO⁻ + H₂B–OH（RO⁻ 随后被水质子化为 trans-2-甲基环己醇）',
  view: { target: [0, 1.5, -0.5], dir: [0.4, 0.75, 1], dist: 18 },
  atoms: [...RING_ATOMS, { id: 'Hb1', el: 'H' }, { id: 'B', el: 'B' }, { id: 'Hb2', el: 'H' }, { id: 'Hb3', el: 'H' }, { id: 'Oa', el: 'O' }, { id: 'Ob', el: 'O' }, { id: 'Hp', el: 'H' }],
  bonds: [
    ...ringBonds(1), { a: 'C1', b: 'Hb1', o: 1 }, { a: 'C2', b: 'B', o: 1 }, { a: 'B', b: 'Hb2', o: 1 }, { a: 'B', b: 'Hb3', o: 1 },
    { a: 'Oa', b: 'Ob', o: 1 }, { a: 'Ob', b: 'Hp', o: 1 }, { a: 'B', b: 'Oa', o: 0 }, { a: 'C2', b: 'Oa', o: 0 }, { a: 'B', b: 'Ob', o: 0 },
  ],
  centers: {},
  lps: [
    { id: 'oaN', atom: 'Oa', toward: 'B' }, { id: 'oa2', atom: 'Oa', tet: ['Ob', 'B'], k: 0 }, { id: 'oa3', atom: 'Oa', tet: ['Ob', 'B'], k: 1 },
    { id: 'ob1', atom: 'Ob', tet: ['Oa', 'Hp'], k: 0 }, { id: 'ob2', atom: 'Ob', tet: ['Oa', 'Hp'], k: 1 }, { id: 'obN', atom: 'Ob', toward: 'Oa', on: 0 },
  ],
  orbitals: [
    { id: 'pB', lobes: [{ at: 'B', toward: 'Oa', len: 1.0, w: 0.6, ph: 1 }, { at: 'B', away: 'Oa', len: 1.0, w: 0.6, ph: -1 }, { at: 'Oa', toward: 'B', len: 0.9, w: 0.55, ph: 1 }] },
    {
      id: 'mig',
      lobes: [{ between: ['C2', 'B'], w: 0.55, ph: 1 }, { at: 'Oa', away: 'Ob', len: 0.95, w: 0.58, ph: 1 }, { at: 'Ob', away: 'Oa', len: 0.8, w: 0.5, ph: -1 }],
      nodes: [{ between: ['Oa', 'Ob'], f: 0.5, r: 0.7 }],
    },
  ],
  arrows: [
    { id: 'o1', from: { lp: 'oaN' }, to: { atom: 'B' }, side: [1, 0, 0] },
    { id: 'o2', from: { bond: ['C2', 'B'] }, to: { bond: ['C2', 'Oa'] }, side: [-1, 0, 0], bend: 0.5 },
    { id: 'o3', from: { bond: ['Oa', 'Ob'] }, to: { atom: 'Ob' }, side: [1, 0, 0], bend: 0.5 },
    { id: 'o4', from: { lp: 'obN' }, to: { atom: 'B' }, side: [1, 0, 0] },
    { id: 'o5', from: { bond: ['B', 'Oa'] }, to: { atom: 'Oa' }, side: [-1, 0, 0], bend: 0.5 },
  ],
  keyframes: [
    {
      title: '烷基硼烷 + HOO⁻（Alkylborane + hydroperoxide）', pos: OX_FRAMES[0], q: { Oa: '−' }, exceptions: { B: 'electron-deficient' }, arrows: ['o1'], orbs: ['pB'], ep: 0,
      text: 'NaOH 使 H₂O₂ 去质子化，生成 HOO⁻。它是比 HO⁻ 更好的亲核试剂（α 效应），进攻 B 的空 p 轨道。',
      orb: 'HOO⁻ 末端氧的孤对电子（HOMO）与 B 的空 p 轨道（LUMO）同相重叠。',
    },
    {
      title: '过渡态 1（TS1‡）', ts: true, pos: OX_FRAMES[1], bonds: { 'B-Oa': 0.5 }, lp: { oaN: 0.5 }, q: { Oa: 'δ−', B: 'δ−' }, arrows: ['o1'], orbs: ['pB'], ep: 0.12,
      text: 'O–B 键形成，B 由平面三角形变为四面体。',
    },
    {
      title: '硼酸根加合物（Boronate）', pos: OX_FRAMES[2], bonds: { 'B-Oa': 1 }, lp: { oaN: 0 }, q: { B: '−' }, orbs: ['mig'], arrows: ['o2', 'o3'], ep: 0.25,
      text: 'B 带形式负电荷。O–O 键与要迁移的 C2–B 键处于反式共平面。',
      orb: '富电子的 C2–B σ 键（HOMO）与 σ*(O–O)（LUMO）在 Oa 端的大叶同相重叠：C2 带着成键电子对从 B 迁移到 O。',
    },
    {
      title: '过渡态 2（TS2‡，1,2-迁移，决速步）', ts: true, pos: OX_FRAMES[3], bonds: { 'C2-B': 0.5, 'C2-Oa': 0.5, 'Oa-Ob': 0.5 }, lp: { obN: 0.5 }, lpSpec: { ...OA_EST, obN: { toward: 'Oa' } }, q: { B: 'δ−', Ob: 'δ−' }, orbs: ['mig'], arrows: ['o2', 'o3'], ep: 0.42,
      text: 'C2 同时与 B 和 O 相连（三元环过渡态），HO⁻ 离去。迁移时 C2 不脱离分子，C–O 键在原来 C–B 键的位置形成：构型保持。',
    },
    {
      title: '硼酸酯 + HO⁻（Borinate ester）', pos: OX_FRAMES[4], bonds: { 'C2-B': 0, 'C2-Oa': 1, 'Oa-Ob': 0 }, lp: { obN: 1 }, lpSpec: { ...OA_EST, ...OB_HO }, q: { Ob: '−' }, exceptions: { B: 'electron-deficient' }, arrows: ['o4'], ep: 0.58,
      text: '得到 R–O–BH₂。B 又只有 6 个价电子，HO⁻ 进攻 B。实际体系中其余 B–H 键也会这样被氧化，最终生成 B(OR)₃，再水解。',
    },
    {
      title: '过渡态 3（TS3‡）', ts: true, pos: OX_FRAMES[5], bonds: { 'B-Ob': 0.5 }, lp: { obN: 0.5 }, lpSpec: { ...OA_EST, ...OB_HO }, q: { Ob: 'δ−', B: 'δ−' }, arrows: ['o4'], ep: 0.68,
      text: 'HO⁻ 加到 B 上。',
    },
    {
      title: '四配位硼酸根（Tetracoordinate borate）', pos: OX_FRAMES[6], bonds: { 'B-Ob': 1 }, lp: { obN: 0 }, lpSpec: { ...OA_EST, ...OB_HO }, q: { B: '−' }, arrows: ['o5'], ep: 0.78,
      text: 'B 再次带负电荷；B–OR 键断裂，烷氧负离子离去。',
    },
    {
      title: '过渡态 4（TS4‡）', ts: true, pos: OX_FRAMES[7], bonds: { 'B-Oa': 0.5 }, lp: { oaN: 0.5 }, lpSpec: { ...OA_EST, ...OB_HO, oaN: { toward: 'B' } }, q: { Oa: 'δ−', B: 'δ−' }, arrows: ['o5'], ep: 0.88,
      text: 'B–O 键异裂，电子对留在 O 上。',
    },
    {
      title: '烷氧负离子（Alkoxide）', pos: OX_FRAMES[8], bonds: { 'B-Oa': 0 }, lp: { oaN: 1 }, lpSpec: { ...OA_RO, ...OB_HO }, q: { Oa: '−' }, exceptions: { B: 'electron-deficient' }, ep: 1,
      text: 'RO⁻ 被水质子化得到 trans-2-甲基环己醇（外消旋）：OH 与新加上的 H 同面，与甲基反式；OH 在取代较少的碳上。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.55, type: 'R', label: 'RBH₂ + HOO⁻' },
      { id: 'TS1', x: 0.12, E: 0.62, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.25, E: 0.45, type: 'I', label: '硼酸根' },
      { id: 'TS2', x: 0.42, E: 0.75, type: 'TS', label: 'TS2‡（迁移，决速）' },
      { id: 'I2', x: 0.58, E: 0.15, type: 'I', label: '硼酸酯' },
      { id: 'TS3', x: 0.68, E: 0.24, type: 'TS', label: 'TS3‡' },
      { id: 'I3', x: 0.78, E: 0.12, type: 'I', label: '四配位硼酸根' },
      { id: 'TS4', x: 0.88, E: 0.3, type: 'TS', label: 'TS4‡' },
      { id: 'P', x: 1, E: 0.2, type: 'P', label: 'RO⁻' },
    ],
  },
  caveats: [
    '图中只画一个 B–C 键的氧化；实际上每个 B–H、B–C 键都依次被 HOO⁻ 处理，最后生成硼酸盐和醇。',
    '1,2-迁移是否为决速步、以及硼酸酯水解的具体次序，随条件而变（待核实）。',
  ],
};

const factors: Factor[] = [
  {
    id: 'stage', label: '阶段（Stage）', def: 0,
    options: [
      { label: '硼氢化（BH₃·THF）', variant: 'hb', text: '第一阶段：顺式、反 Markovnikov 加成，不经碳正离子。' },
      { label: '氧化（H₂O₂ / NaOH）', variant: 'ox', text: '第二阶段：C–B 变为 C–O，构型保持。' },
    ],
  },
  {
    id: 'sub', label: '底物（Substrate）', def: 0,
    options: [
      { label: '1-甲基环己烯（本例）', text: '得到 trans-2-甲基环己醇（外消旋）。' },
      { label: '丙烯', dE: { TS1: 0.03 }, text: '得到 1-丙醇；单取代烯烃中 B 加到末端碳的比例约 94%（BH₃，示意，待核实）。' },
      { label: '苯乙烯', text: '苯基能稳定 α 碳上的部分正电荷，BH₃ 加到 α 碳的比例明显增加（约两成，待核实）；改用 9-BBN 可几乎只得到 2-苯基乙醇。' },
    ],
  },
  {
    id: 'reag', label: '硼烷（Borane）', def: 0,
    options: [
      { label: 'BH₃·THF（本例）', text: '体积小，区域选择性已较好。' },
      { label: '9-BBN 或二(仲异戊基)硼烷', dE: { TS1: 0.06 }, text: '体积大的二烷基硼烷对空间位阻更敏感，B 几乎只加到取代较少的碳上（区域选择性更高），反应稍慢。' },
    ],
  },
  {
    id: 'alt', label: '对比：其他水合方法', def: 0,
    options: [
      { label: '硼氢化–氧化（本例）', text: '反 Markovnikov，顺式，不重排。' },
      { label: '酸催化水合', text: 'Markovnikov，经碳正离子，可能重排；1-甲基环己烯得到 1-甲基环己醇。', jump: 'acid-hydration' },
      { label: '羟汞化–脱汞', text: 'Markovnikov，不重排；同样得到 1-甲基环己醇。', jump: 'oxymercuration' },
    ],
  },
];
function evalFactors(sel: Record<string, number>): FactorResult {
  const ox = (sel.stage ?? 0) === 1;
  const dE: Record<string, number> = {};
  const lines: { f: string; t: string }[] = [];
  const jumps: string[] = [];
  factors.forEach((F) => {
    const o = F.options[sel[F.id] ?? F.def ?? 0];
    if (!ox) for (const k in o.dE ?? {}) dE[k] = (dE[k] ?? 0) + o.dE![k];
    if (o.text) lines.push({ f: F.label.replace(/（.*$/, ''), t: o.text });
    if (o.jump) jumps.push(o.jump);
  });
  return { dE, lines, jumps };
}

const rx: Reaction = {
  id: 'hydroboration',
  module: 'addition',
  ...(HB as ReactionBody),
  factors,
  evalFactors,
  variantFactor: 'stage',
  variants: { hb: HB, ox: OX },
};
export default rx;
