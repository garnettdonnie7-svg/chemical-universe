import type { Factor, FactorResult, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, fill2, tet3, vadd, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
const ang = (deg: number): Vec3 => [Math.cos(deg * D2R), Math.sin(deg * D2R), 0];
/** in-plane direction s bent toward the tetrahedral position (fourth group on +z) by sp3 character m */
const tdz = (s: Vec3, m: number) => vnorm(vlerp(s, vsub(vmul(s, 0.943), vmul(Z, 1 / 3)), m));

/** butyl chain from C2 along d, all-anti zigzag kept in the plane of d and the molecular plane normal's complement */
function butyl(p: Pos, C2: Vec3, d: Vec3) {
  const inPlane = vnorm(vsub(Y, vmul(d, d[1])));
  const d2 = vnorm(vadd(vmul(d, 0.334), vmul(inPlane, -0.943)));
  const C = ['C2', 'B1', 'B2', 'B3', 'B4'];
  p.C2 = C2;
  [d, d2, d, d2].forEach((dd, k) => (p[C[k + 1]] = vfrom(p[C[k]], dd, 1.53)));
  let h = 0;
  for (let k = 1; k <= 3; k++) fill2(p[C[k]], p[C[k - 1]], p[C[k + 1]]).forEach((u) => (p['Bh' + ++h] = vfrom(p[C[k]], u, 1.09)));
  tet3(d2, Z, 60).forEach((u) => (p['Bh' + ++h] = vfrom(p.B4, u, 1.09)));
}
const BU_ATOMS = [...['B1', 'B2', 'B3', 'B4'].map((id) => ({ id, el: 'C' })), ...[1, 2, 3, 4, 5, 6, 7, 8, 9].map((k) => ({ id: 'Bh' + k, el: 'H' }))];
const buBonds = () => [
  { a: 'C2', b: 'B1', o: 1 }, { a: 'B1', b: 'B2', o: 1 }, { a: 'B2', b: 'B3', o: 1 }, { a: 'B3', b: 'B4', o: 1 },
  { a: 'B1', b: 'Bh1', o: 1 }, { a: 'B1', b: 'Bh2', o: 1 }, { a: 'B2', b: 'Bh3', o: 1 }, { a: 'B2', b: 'Bh4', o: 1 },
  { a: 'B3', b: 'Bh5', o: 1 }, { a: 'B3', b: 'Bh6', o: 1 }, { a: 'B4', b: 'Bh7', o: 1 }, { a: 'B4', b: 'Bh8', o: 1 }, { a: 'B4', b: 'Bh9', o: 1 },
];
/** hexyne / hexenyl skeleton in the xy plane: C1 (left), C2 (origin); a1 = direction of H1 on C1, a2 = direction of the butyl chain */
function skel(L: number, a1: number, a2: number, m2 = 0): Pos {
  const p: Pos = { C1: [-L, 0, 0] };
  p.H1 = vfrom(p.C1, ang(a1), 1.08);
  butyl(p, [0, 0, 0], tdz(ang(a2), m2));
  return p;
}

/* ================= stage 1: hydroboration with a bulky dialkylborane R2BH ================= */
/** R2B unit on B: trigonal, with its partner along toPartner; the two R carbons (methyls labelled R) in the plane of toPartner and w */
const r2b = (B: Vec3, toPartner: Vec3, w: Vec3): Pos => {
  const [U, V] = basis(vmul(toPartner, -1), w);
  const o: Pos = { B };
  (['Ra', 'Rb'] as const).forEach((R, i) => {
    const d = vnorm(vadd(vmul(U, 0.5), vmul(V, i ? -0.866 : 0.866)));
    o[R] = vfrom(B, d, 1.58);
    tet3(d, Y, 0).forEach((h, k) => (o[R + 'h' + (k + 1)] = vfrom(o[R], h, 1.09)));
  });
  return o;
};
const r2bTet = (B: Vec3, n1: Vec3, n2: Vec3): Pos => {
  const [u, v] = fill2(B, n1, n2);
  const pick = u[2] >= v[2] ? [u, v] : [v, u];
  const o: Pos = { B };
  (['Ra', 'Rb'] as const).forEach((R, i) => {
    o[R] = vfrom(B, pick[i], 1.6);
    tet3(pick[i], Y, 0).forEach((h, k) => (o[R + 'h' + (k + 1)] = vfrom(o[R], h, 1.09)));
  });
  return o;
};
const B0: Vec3 = [-1.15, 2.9, 0];
const BTS: Vec3 = [-1.25, 1.95, 0];
const HbTS: Vec3 = [0.15, 1.5, 0];
const s0 = skel(1.2, 180, 0);
const s1 = skel(1.27, 200, -20);
const s2 = skel(1.34, 240, -60);
const BP = vfrom(s2.C1, ang(120), 1.55);
const HB_P: Pos[] = [
  { ...s0, ...r2b(B0, [1, 0, 0], Z), Hb: vfrom(B0, [1, 0, 0], 1.2) },
  { ...s1, ...r2bTet(BTS, s1.C1, HbTS), Hb: HbTS },
  { ...s2, ...r2b(BP, vnorm(vsub(s2.C1, BP)), Z), Hb: vfrom([0, 0, 0], ang(60), 1.08) },
];
const R_ATOMS = ['Ra', 'Rb'].flatMap((R) => [{ id: R, el: 'C', lab: 'R' }, ...[1, 2, 3].map((k) => ({ id: R + 'h' + k, el: 'H' }))]);
const rBonds = () => ['Ra', 'Rb'].flatMap((R) => [{ a: 'B', b: R, o: 1 }, ...[1, 2, 3].map((k) => ({ a: R, b: R + 'h' + k, o: 1 }))]);

const HB: Partial<ReactionBody> = {
  netCharge: 0,
  equation: 'BuC≡CH + R₂BH（9-BBN）→ (E)-BuCH=CH–BR₂（顺式加成，B 在末端碳）',
  view: { target: [0.5, 0.8, 0], dir: [0.2, 0.35, 1], dist: 18 },
  atoms: [{ id: 'C1', el: 'C' }, { id: 'C2', el: 'C' }, { id: 'H1', el: 'H' }, ...BU_ATOMS, { id: 'B', el: 'B' }, { id: 'Hb', el: 'H' }, ...R_ATOMS],
  bonds: [{ a: 'C1', b: 'C2', o: 3 }, { a: 'C1', b: 'H1', o: 1 }, ...buBonds(), { a: 'B', b: 'Hb', o: 1 }, ...rBonds(), { a: 'C1', b: 'B', o: 0 }, { a: 'C2', b: 'Hb', o: 0 }],
  centers: {},
  lps: [],
  orbitals: [
    {
      id: 'piB',
      lobes: [
        { at: 'C1', dir: [0, 1, 0], len: 0.9, w: 0.58, ph: 1 }, { at: 'C1', dir: [0, -1, 0], len: 0.9, w: 0.58, ph: -1 },
        { at: 'C2', dir: [0, 1, 0], len: 0.9, w: 0.58, ph: 1 }, { at: 'C2', dir: [0, -1, 0], len: 0.9, w: 0.58, ph: -1 },
        { at: 'B', dir: [0, -1, 0], len: 1.0, w: 0.6, ph: 1 }, { at: 'B', dir: [0, 1, 0], len: 1.0, w: 0.6, ph: -1 },
      ],
    },
  ],
  arrows: [
    { id: 'a1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C1', 'B'] }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'a2', from: { bond: ['B', 'Hb'] }, to: { bond: ['C2', 'Hb'] }, side: [1, 0, 0], bend: 0.5 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: HB_P[0], exceptions: { B: 'electron-deficient' }, arrows: ['a1', 'a2'], orbs: ['piB'], ep: 0,
      text: '1-己炔与体积大的二烷基硼烷 R₂BH（9-BBN；图中两个 R 只画成一个碳，标为 R）。B 的空 p 轨道接受一个 π 键的电子。',
      orb: '炔的一个 π 键（HOMO）与 B 的空 p 轨道（LUMO）同相重叠；同时 B–H 的电子流向 C2。',
    },
    {
      title: '四中心过渡态（Four-centre TS‡）', ts: true, pos: HB_P[1], bonds: { 'C1-C2': 2.5, 'C1-B': 0.5, 'C2-Hb': 0.5, 'B-Hb': 0.5 }, q: { C2: 'δ+', B: 'δ−' }, arrows: ['a1', 'a2'], orbs: ['piB'], ep: 0.4,
      text: 'B 加到位阻小的末端碳 C1，H 加到 C2，在同一过渡态中完成：顺式加成。',
    },
    {
      title: '(E)-烯基硼烷（Alkenylborane）', pos: HB_P[2], bonds: { 'C1-C2': 2, 'C1-B': 1, 'C2-Hb': 1, 'B-Hb': 0 }, exceptions: { B: 'electron-deficient' }, ep: 1,
      text: 'B 与 H 在双键同侧（顺式加成），因此 B 与丁基反式：(E)-烯基硼烷。R₂BH 体积大，产物不再与第二分子硼烷加成；用 BH₃ 时会对 C=C 再加成一次。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '炔 + R₂BH' },
      { id: 'TS1', x: 0.4, E: 0.82, type: 'TS', label: '四中心 TS‡' },
      { id: 'P', x: 1, E: 0.18, type: 'P', label: '烯基硼烷' },
    ],
  },
  caveats: [
    '9-BBN 实际是双环[3.3.1]壬烷骨架，图中只画与 B 相连的两个碳（标 R）。',
    '随后的 H₂O₂ / NaOH 氧化与烷基硼烷的氧化相同（HOO⁻ 加到 B、烯基 1,2-迁移、构型保持），图中未重复画出，见硼氢化–氧化。',
  ],
};

/* ================= stage 2: base-catalysed enol → aldehyde ================= */
/* enol: C1 carries OH where B was (retention), H1; C2 carries H (Hb) and the butyl chain */
const sE = skel(1.34, 240, -60);
const sP = skel(1.51, 240, -60, 1);
const OE = vfrom(sE.C1, ang(120), 1.36);
const dHo = ang(-169);
const water = (O: Vec3, toH: Vec3, ids: [string, string]): Pos => {
  const t = tet3(vmul(toH, -1), Z, 0);
  return { [ids[0]]: O, [ids[1]]: vfrom(O, t[0], 0.97) };
};
/* HO⁻ approaches the enol O–H along its axis */
const OhA = vfrom(OE, dHo, 2.62);
const C2up = vfrom([0, 0, 0], Z, 1.0);
const OhB = vfrom([0, 0, 0], vnorm([0.15, 0.25, 1]), 2.75);
const toC2 = vnorm(vsub([0, 0, 0], OhB));
const T: Pos[] = [];
const enol = (s: Pos, Oc: Vec3): Pos => ({ ...s, Oe: Oc, Hb: vfrom([0, 0, 0], tdz(ang(60), 0), 1.08) });
T.push({ ...enol(sE, OE), Ho: vfrom(OE, dHo, 0.97), ...water(OhA, vmul(dHo, -1), ['Oh', 'Hh']) });
T.push({ ...enol(sE, OE), Ho: vfrom(OE, dHo, 1.25), ...water(vfrom(OE, dHo, 2.45), vmul(dHo, -1), ['Oh', 'Hh']) });
/* enolate + water (water now holds Ho and Hh) */
const OhI = vfrom(OE, dHo, 3.0);
T.push({ ...enol(sE, vfrom(sE.C1, ang(120), 1.31)), Oh: OhI, Ho: vfrom(OhI, vmul(dHo, -1), 0.97), Hh: water(OhI, vmul(dHo, -1), ['Oh', 'Hh']).Hh });
/* water travels round to the face of C2 */
const way: Vec3 = [-3.5, 1.5, 3.0];
/* the water is translated to the waypoint, then turns so that Hh points at C2 */
const dHoI = vmul(dHo, -1);
const dHhI = vnorm(vsub(water(OhI, vmul(dHo, -1), ['Oh', 'Hh']).Hh, OhI));
const perpHo = vnorm(vsub(dHoI, vmul(toC2, dHoI[0] * toC2[0] + dHoI[1] * toC2[1] + dHoI[2] * toC2[2])));
const dHoB = vnorm(vadd(vmul(toC2, -0.33), vmul(perpHo, 0.94)));
T.push({ ...enol(sE, vfrom(sE.C1, ang(120), 1.31)), Oh: way, Ho: vfrom(way, dHoI, 0.97), Hh: vfrom(way, dHhI, 0.97) });
T.push({ ...enol(sE, vfrom(sE.C1, ang(120), 1.31)), Oh: OhB, Ho: vfrom(OhB, dHoB, 0.97), Hh: vfrom(OhB, toC2, 0.97) });
const sT = skel(1.43, 240, -60, 0.45);
T.push({ ...sT, Oe: vfrom(sT.C1, ang(120), 1.27), Hb: vfrom([0, 0, 0], tdz(ang(60), 0.45), 1.09), Oh: vfrom([0, 0, 0], vmul(toC2, -1), 2.6), Ho: vfrom(vfrom([0, 0, 0], vmul(toC2, -1), 2.6), dHoB, 0.97), Hh: vfrom([0, 0, 0], vmul(toC2, -1), 1.4) });
const OhP = vfrom([0, 0, 0], vmul(toC2, -1), 3.6);
T.push({ ...sP, Oe: vfrom(sP.C1, ang(120), 1.22), Hb: vfrom([0, 0, 0], tdz(ang(60), 1), 1.09), Oh: OhP, Ho: vfrom(OhP, dHoB, 0.97), Hh: vfrom([0, 0, 0], tdz(Z, 0), 1.09) });

const OE_SP2 = { oe1: { away: 'C1', ang: 60, az: 0, ref: 'H1' }, oe2: { away: 'C1', ang: 60, az: 180, ref: 'H1' } };
const TAUT: Partial<ReactionBody> = {
  netCharge: -1,
  equation: 'BuCH=CH–OH（烯醇）—HO⁻→ BuCH₂–CHO（己醛）',
  view: { target: [0.2, 0.3, 0.8], dir: [-0.25, 0.4, 1], dist: 18 },
  atoms: [{ id: 'C1', el: 'C' }, { id: 'C2', el: 'C' }, { id: 'H1', el: 'H' }, ...BU_ATOMS, { id: 'Hb', el: 'H' }, { id: 'Oe', el: 'O' }, { id: 'Ho', el: 'H' }, { id: 'Oh', el: 'O' }, { id: 'Hh', el: 'H' }],
  bonds: [
    { a: 'C1', b: 'C2', o: 2 }, { a: 'C1', b: 'H1', o: 1 }, ...buBonds(), { a: 'C2', b: 'Hb', o: 1 }, { a: 'C1', b: 'Oe', o: 1 }, { a: 'Oe', b: 'Ho', o: 1 },
    { a: 'Oh', b: 'Hh', o: 1 }, { a: 'Oh', b: 'Ho', o: 0 }, { a: 'C2', b: 'Hh', o: 0 },
  ],
  centers: {},
  lps: [
    { id: 'oe1', atom: 'Oe', tet: ['C1', 'Ho'], k: 0 }, { id: 'oe2', atom: 'Oe', tet: ['C1', 'Ho'], k: 1 }, { id: 'oeH', atom: 'Oe', toward: 'Ho', on: 0 },
    { id: 'ohA', atom: 'Oh', toward: 'Ho' }, { id: 'ohB', atom: 'Oh', away: 'Hh', ang: 70.5, az: 0, hint: [0, 0, 1] }, { id: 'ohC', atom: 'Oh', away: 'Hh', ang: 70.5, az: 180, hint: [0, 0, 1] },
  ],
  orbitals: [
    {
      id: 'enolate',
      lobes: [
        { at: 'C2', dir: [0, 0, 1], len: 1.1, w: 0.66, ph: 1 }, { at: 'C2', dir: [0, 0, -1], len: 1.1, w: 0.66, ph: -1 },
        { at: 'C1', dir: [0, 0, 1], len: 0.5, w: 0.38, ph: 1 }, { at: 'C1', dir: [0, 0, -1], len: 0.5, w: 0.38, ph: -1 },
        { at: 'Oe', dir: [0, 0, 1], len: 0.8, w: 0.5, ph: -1 }, { at: 'Oe', dir: [0, 0, -1], len: 0.8, w: 0.5, ph: 1 },
        { at: 'Hh', toward: 'C2', len: 0.7, w: 0.42, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'Oe'], f: 0.45, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'e1', from: { lp: 'ohA' }, to: { atom: 'Ho' }, side: [0, -1, 0] },
    { id: 'e2', from: { bond: ['Oe', 'Ho'] }, to: { atom: 'Oe' }, side: [0, -1, 0], bend: 0.4 },
    { id: 'e3', from: { lp: 'oeH' }, to: { bond: ['C1', 'Oe'] }, side: [0, 1, 0], bend: 0.4 },
    { id: 'e4', from: { bond: ['C1', 'C2'] }, to: { atom: 'Hh' }, side: [1, 0, 0], bend: 0.5 },
    { id: 'e5', from: { bond: ['Oh', 'Hh'] }, to: { atom: 'Oh' }, side: [1, 0, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '烯醇 + HO⁻（Enol）', pos: T[0], q: { Oh: '−' }, arrows: ['e1', 'e2'], ep: 0,
      text: '氧化后得到烯醇：OH 在末端碳 C1 上（反 Markovnikov），并占据原来 B 的位置。碱性介质中 HO⁻ 夺取烯醇 O–H 的质子。',
    },
    {
      title: '过渡态 1（TS1‡，去质子）', ts: true, pos: T[1], bonds: { 'Oe-Ho': 0.5, 'Oh-Ho': 0.5 }, lp: { ohA: 0.5, oeH: 0.5 }, q: { Oh: 'δ−', Oe: 'δ−' }, arrows: ['e1', 'e2'], ep: 0.15,
      text: 'O–H 质子转移给 HO⁻，很快。',
    },
    {
      title: '烯醇负离子 + H₂O（Enolate）', pos: T[2], bonds: { 'Oe-Ho': 0, 'Oh-Ho': 1 }, lp: { ohA: 0, oeH: 1 }, lpSpec: { oeH: { opp: ['C1', 'H1', 'C2'] }, oe1: { away: 'C1', ang: 70.5, az: 0, ref: 'H1' }, oe2: { away: 'C1', ang: 70.5, az: 180, ref: 'H1' } }, q: { Oe: '−' }, orbs: ['enolate'], ep: 0.3,
      text: '烯醇负离子的负电荷离域在 O 与 C2 上（⁻O–CH=CH–Bu ↔ O=CH–C⁻H–Bu）。',
      orb: '烯醇负离子的 HOMO 在 C2 上系数大，C2 是亲核位点（与 O 之间有节面）。',
    },
    {
      title: '水移向 C2', pos: T[3], lpSpec: { oeH: { opp: ['C1', 'H1', 'C2'] }, oe1: { away: 'C1', ang: 70.5, az: 0, ref: 'H1' }, oe2: { away: 'C1', ang: 70.5, az: 180, ref: 'H1' } }, q: { Oe: '−' }, orbs: ['enolate'], ep: 0.4,
      text: '一分子水（图中用刚生成的水表示）移到 C2 的 π 面上。',
    },
    {
      title: '水接近 C2', pos: T[4], lpSpec: { oeH: { opp: ['C1', 'H1', 'C2'] }, oe1: { away: 'C1', ang: 70.5, az: 0, ref: 'H1' }, oe2: { away: 'C1', ang: 70.5, az: 180, ref: 'H1' } }, q: { Oe: '−' }, arrows: ['e3', 'e4', 'e5'], orbs: ['enolate'], ep: 0.5,
      text: 'O 的负电荷推回形成 C=O，C=C 的 π 电子进攻水的质子：C2 被质子化。',
      orb: '烯醇负离子 HOMO 在 C2 上的大叶与 O–H σ* 的 H 端同相重叠。',
    },
    {
      title: '过渡态 2（TS2‡，C-质子化，决速步）', ts: true, pos: T[5], bonds: { 'C1-C2': 1.5, 'C1-Oe': 1.5, 'C2-Hh': 0.5, 'Oh-Hh': 0.5 }, lp: { oeH: 0.5, ohA: 0.5 }, lpSpec: { ohA: { toward: 'Hh' } }, q: { Oe: 'δ−', Oh: 'δ−' }, arrows: ['e3', 'e4', 'e5'], orbs: ['enolate'], ep: 0.68,
      text: 'C2 由 sp² 变为 sp³。',
    },
    {
      title: '己醛 + HO⁻（Aldehyde）', pos: T[6], bonds: { 'C1-C2': 1, 'C1-Oe': 2, 'C2-Hh': 1, 'Oh-Hh': 0 }, lp: { oeH: 0, ohA: 1 }, lpSpec: { ...OE_SP2, ohA: { away: 'Ho', ang: 70.5, az: 0, hint: [1, 0, 0] }, ohB: { away: 'Ho', ang: 70.5, az: 120, hint: [1, 0, 0] }, ohC: { away: 'Ho', ang: 70.5, az: 240, hint: [1, 0, 0] } }, q: { Oh: '−' }, ep: 1,
      text: '得到己醛，HO⁻ 再生。末端炔经硼氢化–氧化得到醛；经汞催化水合则得到甲基酮（2-己酮）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '烯醇 + HO⁻' },
      { id: 'TS1', x: 0.15, E: 0.56, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.3, E: 0.38, type: 'I', label: '烯醇负离子' },
      { id: 'TS2', x: 0.68, E: 0.62, type: 'TS', label: 'TS2‡（决速）' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '己醛' },
    ],
  },
  caveats: ['醛在碱中可能发生羟醛缩合等副反应；9-BBN 体系的实际后处理条件对此有影响（待核实）。'],
};
void C2up;

const factors: Factor[] = [
  {
    id: 'stage', label: '阶段（Stage）', def: 0,
    options: [
      { label: '硼氢化（R₂BH）', variant: 'hb', text: '第一阶段：顺式、反 Markovnikov 加成，得到 (E)-烯基硼烷。' },
      { label: '烯醇 → 醛（氧化后的互变）', variant: 'taut', text: '第二阶段：氧化（同硼氢化–氧化，未重复画）得到烯醇，碱催化互变为醛。' },
    ],
  },
  {
    id: 'borane', label: '硼烷（Borane）', def: 0,
    options: [
      { label: '9-BBN / 二(仲异戊基)硼烷（本例）', text: '体积大，只加成一次，B 几乎只上末端碳。' },
      { label: 'BH₃', dE: { TS1: -0.05 }, text: '体积小，生成的烯基硼烷会再与 B–H 加成（得到偕二硼化物），所以炔烃硼氢化一般用体积大的硼烷。' },
    ],
  },
  {
    id: 'alt', label: '对比：炔烃水合（Comparison）', def: 0,
    options: [
      { label: '硼氢化–氧化（本例）', text: '末端炔 → 醛（反 Markovnikov）。' },
      { label: 'HgSO₄ / H₂SO₄ 水合', text: '末端炔 → 甲基酮（Markovnikov）。', jump: 'alkyne-hydration' },
      { label: '烯烃的硼氢化–氧化', text: '烯烃得到醇，同样是顺式、反 Markovnikov。', jump: 'hydroboration' },
    ],
  },
];
function evalFactors(sel: Record<string, number>): FactorResult {
  const taut = (sel.stage ?? 0) === 1;
  const dE: Record<string, number> = {};
  const lines: { f: string; t: string }[] = [];
  const jumps: string[] = [];
  factors.forEach((F) => {
    const o = F.options[sel[F.id] ?? F.def ?? 0];
    if (!taut) for (const k in o.dE ?? {}) dE[k] = (dE[k] ?? 0) + o.dE![k];
    if (o.text) lines.push({ f: F.label.replace(/（.*$/, ''), t: o.text });
    if (o.jump) jumps.push(o.jump);
  });
  return { dE, lines, jumps };
}

const rx: Reaction = {
  id: 'alkyne-hydroboration',
  module: 'addition',
  ...(HB as ReactionBody),
  factors,
  evalFactors,
  variantFactor: 'stage',
  variants: { hb: HB, taut: TAUT },
};
export default rx;
