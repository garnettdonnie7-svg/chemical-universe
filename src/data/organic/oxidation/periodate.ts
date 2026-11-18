import type { LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, addH, lerpPos, relax } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const D2R = Math.PI / 180;

/*
 * cis-1,2-Cyclohexanediol (chair in the xy plane, z up: C1–OaH axial up, C2–ObH equatorial, both on the top face)
 * + IO4−. Steps: (1) Oa adds to I, its H moves to an oxo O (Oc) → monoester; (2) Ob closes the five-membered
 * cyclic periodate ester, Oc leaves as water; (3) cyclic fragmentation: C1–C2 and both I–O bonds break →
 * hexanedial + IO3−. Iodine ligand polyhedra are placed by hand (square pyramid / tetrahedron / pyramid).
 */
const RING = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'];
const CC: DistC[] = [['C2', 'C3', 1.53], ['C3', 'C4', 1.53], ['C4', 'C5', 1.53], ['C5', 'C6', 1.53], ['C6', 'C1', 1.53]];
const HS: Record<string, string[]> = { C1: ['H1'], C2: ['H2'], C3: ['H3a', 'H3b'], C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'], C6: ['H6a', 'H6b'] };
const memo: Record<string, Vec3> = {};
const heavyOf = (b: DistC[]): [string, string][] => b.map(([a, c]) => [a, c]);

/* chair guess */
const chair: Pos = {};
RING.forEach((k, i) => {
  const a = i * 60 * D2R;
  chair[k] = [1.45 * Math.cos(a), 1.45 * Math.sin(a), i % 2 ? -0.25 : 0.25];
});
const radial = (k: string): Vec3 => vnorm([chair[k][0], chair[k][1], 0]);
chair.Oa = vfrom(chair.C1, [0, 0, 1], 1.43); /* axial up */
chair.Ob = vfrom(chair.C2, vadd(vmul(radial('C2'), 0.94), [0, 0, 0.33]), 1.43); /* equatorial (up-tilted) */

/* ---------- k0: diol ---------- */
const DIOL_B: DistC[] = [['C1', 'C2', 1.53], ...CC, ['C1', 'Oa', 1.43], ['C2', 'Ob', 1.43]];
const DIOL = relax(chair, DIOL_B);

/* ---------- k4: cyclic periodate diester (five-membered ring C1–Oa–I–Ob–C2) ---------- */
const E_B: DistC[] = [['C1', 'C2', 1.54], ...CC, ['C1', 'Oa', 1.43], ['C2', 'Ob', 1.43], ['Oa', 'I', 1.95], ['Ob', 'I', 1.95]];
const eGuess: Pos = { ...DIOL, I: vadd(vlerp(DIOL.Oa, DIOL.Ob, 0.5), [0.6, 0.6, 1.2]) };
const EH = relax(eGuess, E_B, { ring: ['C1', 'C2', 'Oa', 'Ob'], noAngle: ['I'], extra: [['Oa', 'Ob', 2.51]] });
const uA = vnorm(vsub(EH.Oa, EH.I));
const uB = vnorm(vsub(EH.Ob, EH.I));
let nE = vnorm(vcross(uA, uB));
const ringC = RING.reduce((s, k) => vadd(s, vmul(EH[k], 1 / 6)), [0, 0, 0] as Vec3);
if (vdot(nE, vsub(EH.I, ringC)) < 0) nE = vmul(nE, -1);
/* I(VII) ligands relative to I: Od trans to Oa, Oe trans to Ob (basal), Of apical (+n), Oc the vacated (−n) site */
const LIG = (I: Vec3): Pos => ({ Od: vfrom(I, vmul(uA, -1), 1.8), Oe: vfrom(I, vmul(uB, -1), 1.78), Of: vfrom(I, nE, 1.78) });

/* ---------- k2: monoester (Oa–I; Oc–H on the −n site; Ob–H still free) ---------- */
const M_B: DistC[] = [['C1', 'C2', 1.54], ...CC, ['C1', 'Oa', 1.43], ['C2', 'Ob', 1.43], ['Oa', 'I', 1.95]];
const MH = relax(lerpPos({ ...DIOL, I: vfrom(EH.I, vsub(EH.I, EH.Ob), 0.6) }, EH, 0.5), M_B, { noAngle: ['I'] });
const M: Pos = { ...MH, ...LIG(MH.I), Oc: vfrom(MH.I, vmul(nE, -1), 1.95) };

/* ---------- k0: diol + IO4− (tetrahedral; Od points away from Oa, the others keep their azimuths) ---------- */
const I0 = vfrom(M.I, vmul(uA, -1), 1.5);
const tetra = (d: Vec3): Vec3 => {
  const ax = vmul(uA, -1);
  const perp = vnorm(vsub(d, vmul(ax, vdot(d, ax))));
  return vnorm(vadd(vmul(ax, Math.cos(109.5 * D2R)), vmul(perp, Math.sin(109.5 * D2R))));
};
const S0: Pos = {
  ...DIOL, I: I0, Od: vfrom(I0, vmul(uA, -1), 1.78), Oe: vfrom(I0, tetra(vmul(uB, -1)), 1.78), Of: vfrom(I0, tetra(nE), 1.78), Oc: vfrom(I0, tetra(vmul(nE, -1)), 1.78),
};

/* ---------- k4: cyclic ester + water leaving from the −n site ---------- */
const E: Pos = { ...EH, ...LIG(EH.I), Oc: vfrom(EH.I, vmul(nE, -1), 3.4) };

/* ---------- k6: hexanedial + IO3− (drifting out along +w) + water ---------- */
const P_B: DistC[] = [...CC, ['C1', 'Oa', 1.21], ['C2', 'Ob', 1.21]];
const PH = relax({ ...EH, C1: vadd(EH.C1, vmul(vnorm(vsub(EH.C1, EH.C2)), 0.6)), C2: vadd(EH.C2, vmul(vnorm(vsub(EH.C2, EH.C1)), 0.6)) }, P_B, { fixed: ['I'] });
const w = vnorm(vsub(EH.I, vlerp(EH.Oa, EH.Ob, 0.5)));
const IP = vfrom(EH.I, w, 1.6);
const P: Pos = { ...PH, I: IP, ...LIG(IP), Oc: vfrom(EH.I, vmul(nE, -1), 4.2) };

/* water / OH hydrogens */
const water = (O: Vec3, d1: Vec3, d2: Vec3) => [vfrom(O, d1, 0.97), vfrom(O, d2, 0.97)];
const hints = { Ha: vsub(M.I, DIOL.Oa), Hb: vsub(M.Oc, DIOL.Ob) };
const F: Pos[] = [];
/* k0 */
F[0] = addH(S0, heavyOf(DIOL_B).concat([['Oa', 'Ha' as string]]).filter(([, b]) => b !== 'Ha'), { ...HS, Oa: ['Ha'], Ob: ['Hb'] }, memo, hints);
/* k2: Ha now on Oc */
F[2] = addH(M, heavyOf(M_B), { ...HS, Ob: ['Hb'] }, memo, hints);
F[2].Ha = vfrom(M.Oc, vsub(vlerp(M.Oa, M.Oc, 0.5), M.I), 0.97);
/* k4: water = Oc + Ha + Hb */
F[4] = addH(E, heavyOf(E_B), HS, memo);
[F[4].Ha, F[4].Hb] = water(E.Oc, vadd(vmul(nE, -0.4), uA), vadd(vmul(nE, -1), vmul(uA, -1)));
/* k6 */
F[6] = addH(P, heavyOf(P_B), HS, memo);
[F[6].Ha, F[6].Hb] = water(P.Oc, vadd(vmul(nE, -0.4), uA), vadd(vmul(nE, -1), vmul(uA, -1)));
/* transition states: midpoints; the moving proton bridges its two O atoms */
const bridge = (A: Vec3, B: Vec3, away: Vec3) => vfrom(vlerp(A, B, 0.5), vsub(vlerp(A, B, 0.5), away), 0.2);
F[1] = lerpPos(F[0], F[2], 0.5);
F[1].Ha = bridge(F[1].Oa, F[1].Oc, F[1].I);
F[3] = lerpPos(F[2], F[4], 0.5);
F[3].Oc = vfrom(F[3].I, vmul(nE, -1), 2.25);
F[3].Hb = bridge(F[3].Ob, F[3].Oc, F[3].I);
F[3].Ha = vfrom(F[3].Oc, vsub(F[2].Ha, F[2].Oc), 0.97);
F[5] = lerpPos(F[4], F[6], 0.5);
/* TS3: the iodate unit lags behind (I–O about 2.3 A) */
for (const k of ['I', 'Od', 'Oe', 'Of']) F[5][k] = vlerp(F[4][k], F[6][k], 0.22);

const OXO = (I: string, o: string): Record<string, LpMode> => ({ [o + '1']: { away: I, ang: 60, az: 90, ref: 'Oa' }, [o + '2']: { away: I, ang: 60, az: 270, ref: 'Oa' } });
const LP_M: Record<string, LpMode> = {
  oa1: { tet: ['C1', 'I'], k: 0 }, oa3: { tet: ['C1', 'I'], k: 1 }, oc1: { tet: ['I', 'Ha'], k: 0 }, oc2: { tet: ['I', 'Ha'], k: 1 }, ob2: { toward: 'I' }, ...OXO('I', 'oe'), ...OXO('I', 'of'),
};
const LP_E: Record<string, LpMode> = {
  oa1: { tet: ['C1', 'I'], k: 0 }, oa3: { tet: ['C1', 'I'], k: 1 }, ob1: { tet: ['C2', 'I'], k: 0 }, ob3: { tet: ['C2', 'I'], k: 1 },
  oc1: { tet: ['Ha', 'Hb'], k: 0 }, oc2: { tet: ['Ha', 'Hb'], k: 1 }, iL: { opp: ['Od', 'Oe', 'Of'] }, ...OXO('I', 'oe'), ...OXO('I', 'of'),
};
const LP_P: Record<string, LpMode> = {
  oa1: { away: 'C1', ang: 60, az: 90, ref: 'C6' }, oa3: { away: 'C1', ang: 60, az: 270, ref: 'C6' }, ob1: { away: 'C2', ang: 60, az: 90, ref: 'C3' }, ob3: { away: 'C2', ang: 60, az: 270, ref: 'C3' },
  oc1: { tet: ['Ha', 'Hb'], k: 0 }, oc2: { tet: ['Ha', 'Hb'], k: 1 }, iL: { opp: ['Od', 'Oe', 'Of'] },
};

const rx: Reaction = {
  id: 'periodate',
  module: 'oxidation',
  netCharge: -1,
  equation: '顺-1,2-环己二醇 + IO₄⁻ → 环状高碘酸酯 → 己二醛 + IO₃⁻ + H₂O（Malaprade 反应）',
  view: { target: [0.9, 0.9, 1.0], dir: [0.82, -0.29, -0.48], dist: 17 },
  atoms: [
    ...RING.map((id) => ({ id, el: 'C' })),
    { id: 'H1', el: 'H' }, { id: 'H2', el: 'H' }, ...['3', '4', '5', '6'].flatMap((k) => [{ id: 'H' + k + 'a', el: 'H' }, { id: 'H' + k + 'b', el: 'H' }]),
    ...['Oa', 'Ob', 'Oc', 'Od', 'Oe', 'Of'].map((id) => ({ id, el: 'O' })), { id: 'Ha', el: 'H' }, { id: 'Hb', el: 'H' }, { id: 'I', el: 'I' },
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
    { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, ...['3', '4', '5', '6'].flatMap((k) => [{ a: 'C' + k, b: 'H' + k + 'a', o: 1 }, { a: 'C' + k, b: 'H' + k + 'b', o: 1 }]),
    { a: 'C1', b: 'Oa', o: 1 }, { a: 'C2', b: 'Ob', o: 1 }, { a: 'Oa', b: 'Ha', o: 1 }, { a: 'Ob', b: 'Hb', o: 1 },
    { a: 'I', b: 'Oc', o: 2 }, { a: 'I', b: 'Od', o: 1 }, { a: 'I', b: 'Oe', o: 2 }, { a: 'I', b: 'Of', o: 2 },
    { a: 'I', b: 'Oa', o: 0 }, { a: 'I', b: 'Ob', o: 0 }, { a: 'Oc', b: 'Ha', o: 0 }, { a: 'Oc', b: 'Hb', o: 0 },
  ],
  lps: [
    { id: 'oa1', atom: 'Oa', tet: ['C1', 'Ha'], k: 0 }, { id: 'oa2', atom: 'Oa', toward: 'I' }, { id: 'oa3', atom: 'Oa', tet: ['C1', 'I'], k: 1, on: 0 },
    { id: 'ob1', atom: 'Ob', tet: ['C2', 'Hb'], k: 0 }, { id: 'ob2', atom: 'Ob', tet: ['C2', 'Hb'], k: 1 }, { id: 'ob3', atom: 'Ob', tet: ['C2', 'I'], k: 1, on: 0 },
    { id: 'oc1', atom: 'Oc', away: 'I', ang: 60, az: 90, ref: 'Od' }, { id: 'oc2', atom: 'Oc', away: 'I', ang: 60, az: 270, ref: 'Od' },
    { id: 'od1', atom: 'Od', away: 'I', ang: 70.5, az: 0, ref: 'Oe' }, { id: 'od2', atom: 'Od', away: 'I', ang: 70.5, az: 120, ref: 'Oe' }, { id: 'od3', atom: 'Od', away: 'I', ang: 70.5, az: 240, ref: 'Oe' },
    { id: 'oe1', atom: 'Oe', away: 'I', ang: 60, az: 90, ref: 'Od' }, { id: 'oe2', atom: 'Oe', away: 'I', ang: 60, az: 270, ref: 'Od' },
    { id: 'of1', atom: 'Of', away: 'I', ang: 60, az: 90, ref: 'Od' }, { id: 'of2', atom: 'Of', away: 'I', ang: 60, az: 270, ref: 'Od' },
    { id: 'iL', atom: 'I', opp: ['Od', 'Oe', 'Of'], on: 0 },
  ],
  orbitals: [
    {
      /* C1–C2 σ bond lined up with the two I–O σ* orbitals in the (nearly planar) five-membered ring */
      id: 'frag',
      lobes: [
        { between: ['C1', 'C2'], w: 0.5, ph: 1 },
        { at: 'Oa', toward: 'C1', len: 0.6, w: 0.4, ph: 1 }, { at: 'Ob', toward: 'C2', len: 0.6, w: 0.4, ph: 1 },
        { at: 'I', toward: 'Oa', len: 0.8, w: 0.45, ph: -1 }, { at: 'I', toward: 'Ob', len: 0.8, w: 0.45, ph: -1 },
      ],
      nodes: [{ between: ['I', 'Oa'], f: 0.55, r: 0.4 }, { between: ['I', 'Ob'], f: 0.55, r: 0.4 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'oa2' }, to: { atom: 'I' }, side: [0, 0, 1] },
    { id: 'a2', from: { bond: ['I', 'Oc'] }, to: { bond: ['Oc', 'Ha'] }, side: [0, 0, -1], bend: 0.45 },
    { id: 'a3', from: { bond: ['Oa', 'Ha'] }, to: { atom: 'Oa' }, side: [0, 0, 1], bend: 0.45 },
    { id: 'b1', from: { lp: 'ob2' }, to: { atom: 'I' }, side: [0, 0, 1] },
    { id: 'b2', from: { bond: ['I', 'Oc'] }, to: { bond: ['Oc', 'Hb'] }, side: [0, 0, -1], bend: 0.45 },
    { id: 'b3', from: { bond: ['Ob', 'Hb'] }, to: { atom: 'Ob' }, side: [0, 0, 1], bend: 0.45 },
    { id: 'c1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C2', 'Ob'] }, side: [0, 0, -1], bend: 0.45 },
    { id: 'c2', from: { bond: ['Ob', 'I'] }, to: { atom: 'I' }, side: [0, 0, 1], bend: 0.45 },
    { id: 'c3', from: { bond: ['I', 'Oa'] }, to: { bond: ['Oa', 'C1'] }, side: [0, 0, 1], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '顺-1,2-环己二醇 + IO₄⁻（Reactants）', pos: F[0], q: { Od: '−' }, arrows: ['a1', 'a2', 'a3'], ep: 0,
      text: '高碘酸根中 I 为 +7 价，可以扩大配位数。第一步：一个羟基 O 加到 I 上，其 H 转移到 I 的一个氧代 O 上（实际经溶剂水传递，图中直接画出），得到单酯。',
    },
    {
      title: '过渡态 1（TS1‡，形成单酯）', ts: true, pos: F[1], bonds: { 'I-Oa': 0.5, 'I-Oc': 1.5, 'Oa-Ha': 0.5, 'Oc-Ha': 0.5 }, lp: { oa2: 0.5, oa3: 0.5 }, q: { Od: '−', Oa: 'δ+' }, arrows: ['a1', 'a2', 'a3'], ep: 0.12,
      text: 'O–I 键形成，I=O 变成 I–OH。',
    },
    {
      title: '高碘酸单酯', pos: F[2], bonds: { 'I-Oa': 1, 'I-Oc': 1, 'Oa-Ha': 0, 'Oc-Ha': 1 }, lp: { oa2: 0, oa3: 1 }, lpSpec: LP_M, q: { Od: '−' }, arrows: ['b1', 'b2', 'b3'], ep: 0.26,
      text: '第二个羟基必须靠近 I 才能闭环。顺式二醇的两个 OH 在同一面，很容易做到。',
    },
    {
      title: '过渡态 2（TS2‡，闭环、失水）', ts: true, pos: F[3], bonds: { 'I-Ob': 0.5, 'I-Oc': 0.5, 'Ob-Hb': 0.5, 'Oc-Hb': 0.5 }, lp: { ob2: 0.5, ob3: 0.5 }, lpSpec: LP_M, q: { Od: '−', Ob: 'δ+' }, arrows: ['b1', 'b2', 'b3'], ep: 0.38,
      text: 'Ob 加到 I 上，I–OH 带走 Ob 上的 H，以水的形式离去。',
    },
    {
      title: '环状高碘酸二酯（Cyclic periodate ester）', pos: F[4], bonds: { 'I-Ob': 1, 'I-Oc': 0, 'Ob-Hb': 0, 'Oc-Hb': 1 }, lp: { ob2: 0, ob3: 1 }, lpSpec: LP_E, q: { Od: '−' }, arrows: ['c1', 'c2', 'c3'], orbs: ['frag'], ep: 0.5,
      text: '五元环 C1–Oa–I–Ob–C2。O–C–C–O 二面角很小，C1–C2 σ 键与两根 I–O 键几乎共平面，为环状碎裂做好了准备。',
      orb: 'C1–C2 σ 电子沿环流向 I–O σ*（定性示意）：三对电子在五元环中同时移动，I(VII) 得到一对电子被还原为 I(V)。',
    },
    {
      title: '过渡态 3（TS3‡，环状碎裂，决速）', ts: true, pos: F[5], bonds: { 'C1-C2': 0.5, 'C2-Ob': 1.5, 'C1-Oa': 1.5, 'I-Ob': 0.5, 'I-Oa': 0.5 }, lp: { iL: 0.5 }, lpSpec: LP_E, q: { Od: '−' }, arrows: ['c1', 'c2', 'c3'], orbs: ['frag'], ep: 0.72,
      text: 'C–C 键与两根 I–O 键同时断裂，形成两个 C=O。哪一步决速随 pH 和底物而变（待核实）。',
    },
    {
      title: '己二醛 + IO₃⁻ + H₂O', pos: F[6], bonds: { 'C1-C2': 0, 'C2-Ob': 2, 'C1-Oa': 2, 'I-Ob': 0, 'I-Oa': 0 }, lp: { iL: 1 }, lpSpec: LP_P, q: { Od: '−' }, ep: 1,
      text: '环被切开，两个羟基碳各变成一个醛基：顺-1,2-环己二醇 → 己二醛。I(VII) → I(V)（碘酸根，带一对孤对电子）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '二醇 + IO₄⁻' },
      { id: 'TS1', x: 0.12, E: 0.64, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.26, E: 0.44, type: 'I', label: '单酯' },
      { id: 'TS2', x: 0.38, E: 0.62, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.5, E: 0.4, type: 'I', label: '环状二酯' },
      { id: 'TS3', x: 0.72, E: 0.72, type: 'TS', label: 'TS3‡（碎裂，决速）' },
      { id: 'P', x: 1, E: 0.05, type: 'P', label: '二醛 + IO₃⁻' },
    ],
  },
  factors: [
    {
      id: 'cfg', label: '二醇构型（Diol configuration）', def: 0,
      options: [
        { label: '顺-1,2-环己二醇（本例）', text: '两个 OH 在同一面，环状酯容易形成，反应快。' },
        { label: '反-1,2-环己二醇', dE: { TS2: 0.15 }, text: '两个 OH 都取平伏键时二面角约 60°，仍可闭环但环张力更大，反应较慢（示意）。' },
        { label: '刚性反式双直立二醇', dE: { TS2: 0.4 }, text: '两个 OH 相距太远（二面角约 180°），不能形成环状酯，基本不被高碘酸断裂；这可用来判断二醇的构型（示意）。' },
      ],
    },
    {
      id: 'ox', label: '氧化剂（Oxidant）', def: 0,
      options: [
        { label: 'NaIO₄ / H₂O（本例）', text: '水溶液中进行，适合水溶性的糖、多元醇。' },
        { label: 'Pb(OAc)₄（Criegee）', text: '在有机溶剂中断裂邻二醇，同样经环状 Pb(IV) 酯；反式二醇也可经非环状途径反应。' },
        { label: 'OsO₄ / NaIO₄（Lemieux–Johnson）', text: '先双羟基化烯烃，再用高碘酸断裂，相当于臭氧化。', jump: 'osmium-dihydroxylation' },
      ],
    },
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '1,2-二醇（本例）', text: '每断一根 C–C 键消耗 1 分子 IO₄⁻。' },
        { label: 'α-羟基酮 / 1,2-二酮', text: '同样被断裂：羰基碳变成羧酸。' },
        { label: '1,3-二醇', dE: { TS2: 0.4 }, text: '不能形成五元环酯，不反应（示意）。' },
      ],
    },
  ],
  caveats: [
    '质子转移实际经溶剂水完成，图中画成分子内直接转移；I 的配位多面体为示意。',
    '水溶液中高碘酸主要以 H₄IO₆⁻ 等水合形式存在，这里用 IO₄⁻ 表示。',
  ],
};
export default rx;
