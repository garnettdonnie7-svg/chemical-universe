import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill1, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
/*
 * Benzil: C1 at the origin (its plane xz, π along y: HO⁻ adds from +y), C2 at +x (its plane xy, π along z).
 * The phenyl on C1 (P1) sits on the +z side, so it can migrate onto the +z lobe of C2's π*.
 */
const C1: Vec3 = [0, 0, 0];
const C2: Vec3 = [1.54, 0, 0];
const sO1 = vnorm([-0.5, 0, -0.866]);
const sP1 = vnorm([-0.5, 0, 0.866]);
const sO2 = vnorm([0.5, 0.866, 0]);
const sP2 = vnorm([0.5, -0.866, 0]);
/** bend a trigonal direction s away from a fourth group along axis a by sp3 character m */
const td = (s: Vec3, a: Vec3, m: number) => vnorm(vlerp(s, vsub(vmul(s, 0.943), vmul(a, 1 / 3)), m));
function phenyl(A: Vec3, d: Vec3, hint: Vec3, pre: string): Pos {
  const v = vnorm(vsub(hint, vmul(d, vdot(hint, d))));
  const Ci = vfrom(A, d, 1.49);
  const Cr = vfrom(Ci, d, 1.39);
  const o: Pos = {};
  for (let k = 0; k < 6; k++) {
    const th = k * 60 * D2R;
    const r = vnorm(vadd(vmul(d, -Math.cos(th)), vmul(v, Math.sin(th))));
    o[pre + 'C' + (k + 1)] = vfrom(Cr, r, 1.39);
    if (k) o[pre + 'H' + (k + 1)] = vfrom(Cr, r, 2.47);
  }
  return o;
}
/** phenyl whose ipso carbon is placed explicitly (for the bridging migration TS) */
function phenylAt(Ci: Vec3, d: Vec3, hint: Vec3, pre: string): Pos {
  return phenyl(vfrom(Ci, d, -1.49), d, hint, pre);
}
/** m1: sp3 character of C1 (HO⁻ added); t: phenyl migration (0 on C1, 1 on C2); m2: sp3 character of C2 */
function skel(o: { m1: number; t: number; m2: number; dOh: number; dO1: number; dO2: number }): Pos {
  const p: Pos = { C1, C2 };
  /* C1: before migration HO⁻ (+y) makes it tetrahedral; after migration it is the planar carboxylic acid */
  const dOhStart = vnorm([-0.3, 0.95, 0]);
  const dO1a = td(sO1, Y, o.m1);
  const dP1a = td(sP1, Y, o.m1);
  /* after the phenyl has left C1, O1 and Oh flatten into the plane perpendicular to the old C1–P1 direction */
  const flat = (d: Vec3) => vnorm(vsub(d, vmul(dP1a, vdot(d, dP1a) * o.t)));
  p.O1 = vfrom(C1, flat(dO1a), o.dO1);
  p.Oh = vfrom(C1, flat(dOhStart), o.dOh);
  /* C2: becomes tetrahedral as P1 arrives on +z */
  const dO2 = td(sO2, Z, o.m2);
  const dP2 = td(sP2, Z, o.m2);
  p.O2 = vfrom(C2, dO2, o.dO2);
  Object.assign(p, phenyl(C2, dP2, Z, 'Q'));
  const ipsoA = vfrom(C1, dP1a, 1.49);
  const ipsoB = vfrom(C2, fill1(C2, C1, vfrom(C2, dO2, 1), vfrom(C2, dP2, 1)), 1.52);
  const bridge = vadd(vlerp(C1, C2, 0.5), [0, -0.25, 1.55]);
  const ipso = o.t <= 0.5 ? vlerp(ipsoA, bridge, o.t * 2) : vlerp(bridge, ipsoB, (o.t - 0.5) * 2);
  const dirIn = o.t <= 0.5 ? dP1a : vnorm(vsub(ipsoB, C2));
  const dI = vnorm(vlerp(dP1a, vnorm(vsub(ipsoB, C2)), o.t));
  void dirIn;
  Object.assign(p, phenylAt(ipso, dI, [1, 1, 0], 'P'));
  return p;
}
const s0 = skel({ m1: 0, t: 0, m2: 0, dOh: 3.0, dO1: 1.22, dO2: 1.22 });
const HhOut = (p: Pos) => vfrom(p.Oh, vnorm([0.3, 0.95, 0.1]), 0.97);
const F: Pos[] = [];
F.push({ ...s0, Hh: HhOut(s0) });
const s1 = skel({ m1: 0.5, t: 0, m2: 0, dOh: 2.0, dO1: 1.28, dO2: 1.22 });
F.push({ ...s1, Hh: HhOut(s1) });
const s2 = skel({ m1: 1, t: 0, m2: 0, dOh: 1.43, dO1: 1.36, dO2: 1.22 });
F.push({ ...s2, Hh: HhOut(s2) });
const s3 = skel({ m1: 1, t: 0.5, m2: 0.5, dOh: 1.36, dO1: 1.28, dO2: 1.3 });
F.push({ ...s3, Hh: HhOut(s3) });
const s4 = skel({ m1: 1, t: 1, m2: 1, dOh: 1.33, dO1: 1.22, dO2: 1.4 });
/* the acid O–H turns toward the alkoxide O2 (intramolecular hydrogen bond) */
const toO2 = vnorm(vsub(s4.O2, s4.Oh));
const Hh4 = vfrom(s4.Oh, bent(vnorm(vsub(C1, s4.Oh)), toO2, 108), 0.98);
F.push({ ...s4, Hh: Hh4 });
F.push({ ...s4, Hh: vlerp(s4.Oh, s4.O2, 0.5) });
const s6 = skel({ m1: 1, t: 1, m2: 1, dOh: 1.26, dO1: 1.26, dO2: 1.43 });
F.push({ ...s6, Hh: vfrom(s6.O2, vnorm(vsub(Hh4, s6.O2)), 0.97) });

const phAtoms = (pre: string) => [...[1, 2, 3, 4, 5, 6].map((k) => ({ id: pre + 'C' + k, el: 'C' })), ...[2, 3, 4, 5, 6].map((k) => ({ id: pre + 'H' + k, el: 'H' }))];
const phBonds = (pre: string, at: string) => [
  { a: at, b: pre + 'C1', o: 1 }, ...[1, 2, 3, 4, 5, 6].map((k) => ({ a: pre + 'C' + k, b: pre + 'C' + ((k % 6) + 1), o: k % 2 ? 2 : 1, ref: '@' + pre })),
  ...[2, 3, 4, 5, 6].map((k) => ({ a: pre + 'C' + k, b: pre + 'H' + k, o: 1 })),
];
const rx: Reaction = {
  id: 'benzilic-acid',
  module: 'rearrangement',
  netCharge: -1,
  equation: 'PhCO–COPh + HO⁻ → Ph₂C(OH)–COO⁻（二苯乙醇酸根），酸化得二苯乙醇酸',
  view: { target: [0.8, 0.2, 0.8], dir: [0.3, 0.55, 1], dist: 20 },
  atoms: [
    { id: 'C1', el: 'C' }, { id: 'C2', el: 'C' }, { id: 'O1', el: 'O' }, { id: 'O2', el: 'O' }, { id: 'Oh', el: 'O' }, { id: 'Hh', el: 'H' },
    ...phAtoms('P'), ...phAtoms('Q'),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C1', b: 'O1', o: 2 }, { a: 'C2', b: 'O2', o: 2 }, { a: 'Oh', b: 'Hh', o: 1 }, { a: 'C1', b: 'Oh', o: 0 }, { a: 'O2', b: 'Hh', o: 0 },
    ...phBonds('P', 'C1'), { a: 'C2', b: 'PC1', o: 0 }, ...phBonds('Q', 'C2'),
  ],
  centers: { P: ['PC1', 'PC2', 'PC3', 'PC4', 'PC5', 'PC6'], Q: ['QC1', 'QC2', 'QC3', 'QC4', 'QC5', 'QC6'] },
  lps: [
    { id: 'o11', atom: 'O1', away: 'C1', ang: 60, az: 0, ref: 'C2' }, { id: 'o12', atom: 'O1', away: 'C1', ang: 60, az: 180, ref: 'C2' }, { id: 'o13', atom: 'O1', dir: [0, -1, 0], on: 0 },
    { id: 'o21', atom: 'O2', away: 'C2', ang: 60, az: 0, ref: 'C1' }, { id: 'o22', atom: 'O2', away: 'C2', ang: 60, az: 180, ref: 'C1' }, { id: 'o23', atom: 'O2', dir: [0, 0, -1], on: 0 },
    { id: 'ohA', atom: 'Oh', toward: 'C1' }, { id: 'ohB', atom: 'Oh', away: 'Hh', ang: 70.5, az: 120, hint: [1, 0, 0] }, { id: 'ohC', atom: 'Oh', away: 'Hh', ang: 70.5, az: 240, hint: [1, 0, 0] }, { id: 'ohH', atom: 'Oh', toward: 'Hh', on: 0 },
  ],
  orbitals: [
    {
      id: 'add',
      lobes: [
        { at: 'C1', dir: [0, 1, 0], len: 1.1, w: 0.66, ph: 1 }, { at: 'C1', dir: [0, -1, 0], len: 1.1, w: 0.66, ph: -1 },
        { at: 'O1', dir: [0, 1, 0], len: 0.55, w: 0.42, ph: -1 }, { at: 'O1', dir: [0, -1, 0], len: 0.55, w: 0.42, ph: 1 }, { at: 'Oh', toward: 'C1', len: 0.9, w: 0.55, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'O1'], f: 0.55, r: 0.6 }],
    },
    {
      id: 'mig',
      lobes: [
        { between: ['C1', 'PC1'], w: 0.5, ph: 1 }, { at: 'C2', dir: [0, 0, 1], len: 1.05, w: 0.64, ph: 1 }, { at: 'C2', dir: [0, 0, -1], len: 1.05, w: 0.64, ph: -1 },
        { at: 'O2', dir: [0, 0, 1], len: 0.55, w: 0.42, ph: -1 }, { at: 'O2', dir: [0, 0, -1], len: 0.55, w: 0.42, ph: 1 },
      ],
      nodes: [{ between: ['C2', 'O2'], f: 0.55, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'ohA' }, to: { atom: 'C1' }, side: [-1, 0, 0] },
    { id: 'a2', from: { bond: ['C1', 'O1'] }, to: { atom: 'O1' }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'm1', from: { lp: 'o13' }, to: { bond: ['C1', 'O1'] }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'm2', from: { bond: ['C1', 'PC1'] }, to: { bond: ['C2', 'PC1'] }, side: [0, 1, 0], bend: 0.5 },
    { id: 'm3', from: { bond: ['C2', 'O2'] }, to: { atom: 'O2' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'p1', from: { lp: 'o23' }, to: { atom: 'Hh' }, side: [0, 1, 0] },
    { id: 'p2', from: { bond: ['Oh', 'Hh'] }, to: { atom: 'Oh' }, side: [0, 1, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '二苯乙二酮 + HO⁻（Reactants）', pos: F[0], q: { Oh: '−' }, arrows: ['a1', 'a2'], orbs: ['add'], ep: 0,
      text: '二苯乙二酮（苯偶酰）是 1,2-二酮。HO⁻ 进攻其中一个羰基碳（两个等价）。',
      orb: 'HO⁻ 的孤对电子（HOMO）与 C1=O 的 π*（LUMO）在碳上的大叶同相重叠。',
    },
    {
      title: '过渡态 1（TS1‡，加成）', ts: true, pos: F[1], bonds: { 'C1-Oh': 0.5, 'C1-O1': 1.5 }, lp: { ohA: 0.5, o13: 0.5 }, q: { Oh: 'δ−', O1: 'δ−' }, arrows: ['a1', 'a2'], orbs: ['add'], ep: 0.15,
      text: '可逆加成。',
    },
    {
      title: '四面体烷氧负离子（Tetrahedral alkoxide）', pos: F[2], bonds: { 'C1-Oh': 1, 'C1-O1': 1 }, lp: { ohA: 0, o13: 1 }, q: { O1: '−' }, arrows: ['m1', 'm2', 'm3'], orbs: ['mig'], ep: 0.3,
      text: 'O⁻ 的电子推回形成 C=O，迫使 C1 上的苯基带着电子对迁移到相邻的羰基碳 C2 上（1,2-迁移）。',
      orb: 'C1–Ph σ 键与 C2=O 的 π*（沿 z）平行：苯基沿这一方向迁移到 C2 的 π* 大叶上，C2=O 的 π 电子推到 O2 上。',
    },
    {
      title: '过渡态 2（TS2‡，苯基 1,2-迁移，决速步）', ts: true, pos: F[3], bonds: { 'C1-PC1': 0.5, 'C2-PC1': 0.5, 'C1-O1': 1.5, 'C2-O2': 1.5 }, lp: { o13: 0.5, o23: 0.5 }, q: { O1: 'δ−', O2: 'δ−' }, arrows: ['m1', 'm2', 'm3'], orbs: ['mig'], ep: 0.5,
      text: '苯基桥连两个碳。迁移是决速步：反应对 [苯偶酰][HO⁻] 都是一级。',
    },
    {
      title: '羧酸 + 烷氧负离子', pos: F[4], bonds: { 'C1-PC1': 0, 'C2-PC1': 1, 'C1-O1': 2, 'C2-O2': 1 }, lp: { o13: 0, o23: 1 }, lpSpec: { o23: { toward: 'Hh' }, ohB: { tet: ['C1', 'Hh'], k: 0 }, ohC: { tet: ['C1', 'Hh'], k: 1 } }, q: { O2: '−' }, arrows: ['p1', 'p2'], ep: 0.68,
      text: 'C1 变成羧基（COOH），C2 带着两个苯基和 O⁻。羧酸比醇酸性强得多，质子立即转移。',
    },
    {
      title: '过渡态 3（TS3‡，质子转移）', ts: true, pos: F[5], bonds: { 'Oh-Hh': 0.5, 'O2-Hh': 0.5 }, lp: { o23: 0.5, ohH: 0.5 }, lpSpec: { o23: { toward: 'Hh' }, ohB: { tet: ['C1', 'Hh'], k: 0 }, ohC: { tet: ['C1', 'Hh'], k: 1 } }, q: { Oh: 'δ−', O2: 'δ−' }, arrows: ['p1', 'p2'], ep: 0.8,
      text: '质子从 COOH 转移到 O⁻（图中画成分子内转移，实际也可经溶剂）。',
    },
    {
      title: '二苯乙醇酸根（Benzilate）', pos: F[6], bonds: { 'Oh-Hh': 0, 'O2-Hh': 1 }, lp: { o23: 0, ohH: 1 }, lpSpec: { ohB: { away: 'C1', ang: 60, az: 0, ref: 'O1' }, ohC: { away: 'C1', ang: 60, az: 180, ref: 'O1' }, ohH: { away: 'C1', ang: 90, az: 90, ref: 'O1' } }, q: { Oh: '−' }, ep: 1,
      text: '得到稳定的羧酸根，这一步不可逆、推动整个反应。酸化后得二苯乙醇酸（α-羟基酸）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: '苯偶酰 + HO⁻' },
      { id: 'TS1', x: 0.15, E: 0.58, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.3, E: 0.48, type: 'I', label: '四面体中间体' },
      { id: 'TS2', x: 0.5, E: 0.8, type: 'TS', label: 'TS2‡（迁移，决速）' },
      { id: 'I2', x: 0.68, E: 0.35, type: 'I', label: '酸 + 烷氧负离子' },
      { id: 'TS3', x: 0.8, E: 0.4, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '羧酸根' },
    ],
  },
  factors: [
    {
      id: 'nu', label: '亲核试剂（Nucleophile）', def: 0,
      options: [
        { label: 'HO⁻（本例）', text: '得到 α-羟基羧酸根。' },
        { label: 'RO⁻（醇盐）', text: '得到 α-羟基酯（二苯乙醇酸酯重排）；易被氧化的醇盐会与之竞争还原（待核实）。' },
      ],
    },
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '二芳基二酮（本例）', text: '芳基迁移能力强。' },
        { label: '有 α-H 的脂肪族 1,2-二酮', dE: { TS2: 0.1 }, text: '会与烯醇化、羟醛反应竞争，收率较低（示意）。' },
        { label: '环状 1,2-二酮', text: '迁移导致缩环（如环己二酮 → 1-羟基环戊烷甲酸）。', jump: 'favorskii' },
      ],
    },
  ],
  caveats: ['最后的质子转移画成分子内的；在水溶液中通常经溶剂完成。'],
};
export default rx;
