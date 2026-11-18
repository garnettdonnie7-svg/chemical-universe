import type { LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, fill2, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, addH, cyclohexene, lerpPos, relax } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * 1-Methylcyclohexene (helper frame: C1(Me) left, C2 at the origin, π normal +y, ring C3–C6 behind) + SeO2
 * on the top face. (1) Ene reaction: Se bonds to C2, the pseudo-axial H on C6 moves to Oa, C1=C6 forms.
 * (2) [2,3]-sigmatropic shift: Ob bonds to C6 on the same face, C2–Se breaks, C1=C2 re-forms.
 * (3) Hydrolysis of the selenite: water adds to Se, its H goes to Ob → allylic alcohol + Se(OH)2.
 * Net: C6–H → C6–OH with the C1=C2 bond back in place (2-methylcyclohex-2-en-1-ol).
 */
const CH: DistC[] = [['C2', 'C3', 1.53], ['C3', 'C4', 1.53], ['C4', 'C5', 1.53], ['C5', 'C6', 1.53], ['C1', 'Cm', 1.51]];
const HS_RING = { C3: ['H3a', 'H3b'], C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'], Cm: ['Hm1', 'Hm2', 'Hm3'] };
const memo: Record<string, Vec3> = { H6a: [0, 1, 0], H6b: [0, -1, -0.5] };
const pairs = (b: DistC[]) => b.map(([a, c]) => [a, c] as [string, string]);
const HEAVY = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Cm', 'Se', 'Oa', 'Ob', 'Ow'];
const pick = (P: Pos) => Object.fromEntries(HEAVY.map((k) => [k, P[k]])) as Pos;

/* ---------- k0: alkene + SeO2 above C2 / C6 ---------- */
const cy = cyclohexene(1.34, 0, 1, 0, 1).p;
const H6up = ['H6a', 'H6b'].map((k) => cy[k]).reduce((a, b) => (a[1] > b[1] ? a : b));
const R0: Pos = {
  C1: cy.C1, C2: cy.C2, C3: cy.C3, C4: cy.C4, C5: cy.C5, C6: cy.C6, Cm: vfrom(cy.C1, vsub(cy.H1, cy.C1), 1.51),
  Se: [0.2, 3.2, 0.6], Oa: vadd(H6up, [0.2, 2.1, 0.3]), Ob: [1.0, 3.9, 1.6], Ow: [3.8, 1.2, 2.6],
};
const B0: DistC[] = [...CH, ['C1', 'C2', 1.34], ['C1', 'C6', 1.51], ['Se', 'Oa', 1.61], ['Se', 'Ob', 1.61]];
const S0 = relax(R0, B0, { ang: { Se: 113 }, iters: 300, rep: 2.6 });

/* ---------- k2: allylseleninic acid C2–Se(=Ob)–OaH, C1=C6 ---------- */
const B1: DistC[] = [...CH, ['C1', 'C2', 1.51], ['C1', 'C6', 1.34], ['C2', 'Se', 1.98], ['Se', 'Ob', 1.62], ['Se', 'Oa', 1.77]];
const g1: Pos = { ...S0, Se: vfrom(S0.C2, [0.1, 1, 0.15], 1.98), Oa: vadd(S0.C6, [0.1, 2.3, 0.4]) };
const I1 = relax(g1, B1, { ang: { Se: 100 }, rep: 2.6 });

/* ---------- k4: allyl selenite C6–Ob–Se–OaH, C1=C2 ---------- */
const B2: DistC[] = [...CH, ['C1', 'C2', 1.34], ['C1', 'C6', 1.51], ['C6', 'Ob', 1.45], ['Ob', 'Se', 1.78], ['Se', 'Oa', 1.77]];
const g2: Pos = { ...I1, Ob: vfrom(I1.C6, [0, 1, 0.2], 1.45), Se: vadd(vlerp(I1.C6, I1.C2, 0.5), [0, 2.4, 0.4]) };
const I2 = relax(g2, B2, { ang: { Se: 100, Ob: 116 }, rep: 2.6 });

/* ---------- k6: 2-methylcyclohex-2-en-1-ol + Se(OH)2 ---------- */
const B3: DistC[] = [...CH, ['C1', 'C2', 1.34], ['C1', 'C6', 1.51], ['C6', 'Ob', 1.43], ['Se', 'Oa', 1.77], ['Se', 'Ow', 1.77]];
const cenI2 = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'].reduce((acc, k) => vadd(acc, vmul(I2[k], 1 / 6)), [0, 0, 0] as Vec3);
const SeOut = vnorm(vadd(vnorm(vsub(I2.Se, I2.Ob)), vmul(vnorm(vsub(I2.Se, cenI2)), 1.5)));
const g3: Pos = { ...I2, Se: vfrom(I2.Se, SeOut, 2.6), Oa: vfrom(I2.Oa, SeOut, 2.6), Ow: vfrom(vfrom(I2.Se, SeOut, 2.6), [0.6, 0.2, 0.8], 1.77) };
const P = relax(g3, B3, { ang: { Se: 100 }, rep: 2.6 });
/* water in the earlier frames: parked to the front-right, then next to Se in k4 */
/* water parks on the free tetrahedral slot of Se that faces away from the ring, ready for the four-centre hydrolysis */
const ringCen = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'].reduce((acc, k) => vadd(acc, vmul(I2[k], 1 / 6)), [0, 0, 0] as Vec3);
const outSe = vnorm(vsub(I2.Se, ringCen));
const seSlots = fill2(I2.Se, I2.Ob, I2.Oa);
const OwNear = vfrom(I2.Se, vdot(seSlots[0], outSe) > vdot(seSlots[1], outSe) ? seSlots[0] : seSlots[1], 2.95);
const S0w = { ...S0, Ow: R0.Ow };
const I1w = { ...I1, Ow: R0.Ow };
const I2w = { ...I2, Ow: OwNear };

/* ---------- hydrogens ---------- */
const water = (p: Pos, toward: Vec3): Pos => {
  const d = vnorm(vsub(toward, p.Ow));
  return { Hw1: vfrom(p.Ow, d, 0.97), Hw2: vfrom(p.Ow, bent(d, [0, 1, 0.2], 104.5), 0.97) };
};
const F: Pos[] = [];
F[0] = { ...addH(S0w, pairs(B0), { ...HS_RING, C2: ['H2'], C6: ['H6a', 'H6b'] }, memo), ...water(S0w, S0.Se) };
F[2] = { ...addH(I1w, pairs(B1), { ...HS_RING, C2: ['H2'], C6: ['H6b'], Oa: ['H6a'] }, memo, { H6a: vsub(I1.C6, I1.Oa) }), ...water(I1w, I1.Se) };
F[4] = { ...addH(I2w, pairs(B2), { ...HS_RING, C2: ['H2'], C6: ['H6b'], Oa: ['H6a'] }, memo), ...water(I2w, I2.Ob) };
F[6] = addH(P, pairs(B3), { ...HS_RING, C2: ['H2'], C6: ['H6b'], Oa: ['H6a'], Ob: ['Hw1'], Ow: ['Hw2'] }, memo, { Hw1: vsub(I2.Se, I2.Ob), Hw2: [0, 1, 0] });

/* ---------- transition states: relaxed midpoints with partial bonds ---------- */
const ts = (A: Pos, B: Pos, full: DistC[], part: DistC[], ang: Record<string, number>) => relax(lerpPos(pick(A), pick(B), 0.5), full, { extra: part, ang, iters: 400, rep: 2.4 });
const T1 = ts(S0w, I1w, [...CH, ['C1', 'C2', 1.42], ['C1', 'C6', 1.42], ['Se', 'Ob', 1.62], ['Se', 'Oa', 1.69]], [['C2', 'Se', 2.3], ['Oa', 'C6', 2.65]], { Se: 105 });
const T2 = ts(I1w, I2w, [...CH, ['C1', 'C2', 1.42], ['C1', 'C6', 1.42], ['Se', 'Oa', 1.77], ['Se', 'Ob', 1.7]], [['C2', 'Se', 2.3], ['C6', 'Ob', 2.0]], { Se: 100 });
const T3 = ts(I2w, P, [...CH, ['C1', 'C2', 1.34], ['C1', 'C6', 1.51], ['C6', 'Ob', 1.44], ['Se', 'Oa', 1.77]], [['Ob', 'Se', 2.1], ['Se', 'Ow', 2.15], ['Ow', 'Ob', 2.45]], { Se: 95 });
F[1] = addH(T1, pairs([...CH, ['C1', 'C2', 1], ['C1', 'C6', 1], ['C2', 'Se', 1]]), { ...HS_RING, C2: ['H2'], C6: ['H6b'] }, memo);
F[1].H6a = vlerp(F[1].C6, F[1].Oa, 0.5);
F[1] = { ...F[1], ...water({ ...T1, Ow: R0.Ow }, T1.Se), Ow: R0.Ow };
F[3] = { ...addH(T2, pairs([...CH, ['C1', 'C2', 1], ['C1', 'C6', 1], ['Se', 'Oa', 1]]), { ...HS_RING, C2: ['H2'], C6: ['H6b'], Oa: ['H6a'] }, memo), Ow: vlerp(R0.Ow, OwNear, 0.5) };
F[3] = { ...F[3], ...water(F[3], T2.Se) };
F[5] = addH(T3, pairs([...CH, ['C1', 'C2', 1], ['C1', 'C6', 1], ['C6', 'Ob', 1], ['Se', 'Oa', 1]]), { ...HS_RING, C2: ['H2'], C6: ['H6b'], Oa: ['H6a'] }, memo);
F[5].Hw1 = vfrom(vlerp(T3.Ow, T3.Ob, 0.5), vsub(vlerp(T3.Ow, T3.Ob, 0.5), T3.Se), 0.35);
F[5].Hw2 = vlerp(F[4].Hw2, F[6].Hw2, 0.5);

const LP_I1: Record<string, LpMode> = {
  oa1: { tet: ['Se', 'H6a'], k: 0 }, oa2: { tet: ['Se', 'H6a'], k: 1 }, ob1: { away: 'Se', ang: 60, az: 90, ref: 'C2' }, ob2: { away: 'Se', ang: 60, az: 270, ref: 'C2' }, se1: { opp: ['C2', 'Oa', 'Ob'] },
};
const LP_I2: Record<string, LpMode> = {
  oa1: { tet: ['Se', 'H6a'], k: 0 }, oa2: { tet: ['Se', 'H6a'], k: 1 }, ob1: { tet: ['C6', 'Se'], k: 0 }, ob2: { tet: ['C6', 'Se'], k: 1 },
  se1: { tet: ['Ob', 'Oa'], k: 0 }, se2: { tet: ['Ob', 'Oa'], k: 1 }, ow1: { toward: 'Se' }, ow2: { tet: ['Hw1', 'Hw2'], k: 1 },
};
const LP_P: Record<string, LpMode> = {
  oa1: { tet: ['Se', 'H6a'], k: 0 }, oa2: { tet: ['Se', 'H6a'], k: 1 }, ob1: { tet: ['C6', 'Hw1'], k: 0 }, ob2: { tet: ['C6', 'Hw1'], k: 1 },
  se1: { tet: ['Oa', 'Ow'], k: 0 }, se2: { tet: ['Oa', 'Ow'], k: 1 }, ow2: { tet: ['Se', 'Hw2'], k: 0 }, ow3: { tet: ['Se', 'Hw2'], k: 1 },
};

const RING_H = ['3', '4', '5'];
const rx: Reaction = {
  id: 'riley',
  module: 'oxidation',
  netCharge: 0,
  equation: '1-甲基环己烯 + SeO₂ →（ene → [2,3]-σ 迁移 → 水解）2-甲基环己-2-烯-1-醇 + Se(OH)₂',
  view: { target: [-0.8, 1.6, -0.6], dir: [0.3, 0.55, 0.8], dist: 17 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Cm'].map((id) => ({ id, el: 'C' })),
    ...['H2', 'H6a', 'H6b', 'Hm1', 'Hm2', 'Hm3', ...RING_H.flatMap((k) => ['H' + k + 'a', 'H' + k + 'b'])].map((id) => ({ id, el: 'H' })),
    { id: 'Se', el: 'Se' }, { id: 'Oa', el: 'O' }, { id: 'Ob', el: 'O' }, { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' },
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2, ref: 'C4' }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1, ref: 'C4' },
    { a: 'C1', b: 'Cm', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C6', b: 'H6a', o: 1 }, { a: 'C6', b: 'H6b', o: 1 },
    ...['1', '2', '3'].map((k) => ({ a: 'Cm', b: 'Hm' + k, o: 1 })), ...RING_H.flatMap((k) => [{ a: 'C' + k, b: 'H' + k + 'a', o: 1 }, { a: 'C' + k, b: 'H' + k + 'b', o: 1 }]),
    { a: 'Se', b: 'Oa', o: 2 }, { a: 'Se', b: 'Ob', o: 2 }, { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 },
    { a: 'C2', b: 'Se', o: 0 }, { a: 'Oa', b: 'H6a', o: 0 }, { a: 'C6', b: 'Ob', o: 0 }, { a: 'Se', b: 'Ow', o: 0 }, { a: 'Ob', b: 'Hw1', o: 0 },
  ],
  lps: [
    { id: 'oa1', atom: 'Oa', away: 'Se', ang: 60, az: 90, ref: 'Ob' }, { id: 'oa2', atom: 'Oa', away: 'Se', ang: 60, az: 270, ref: 'Ob' }, { id: 'oaH', atom: 'Oa', toward: 'H6a', on: 0 },
    { id: 'ob1', atom: 'Ob', away: 'Se', ang: 60, az: 90, ref: 'Oa' }, { id: 'ob2', atom: 'Ob', away: 'Se', ang: 60, az: 270, ref: 'Oa' },
    { id: 'se1', atom: 'Se', opp: ['Oa', 'Ob'] }, { id: 'se2', atom: 'Se', toward: 'C2', on: 0 },
    { id: 'ow1', atom: 'Ow', toward: 'Se' }, { id: 'ow2', atom: 'Ow', tet: ['Hw1', 'Hw2'], k: 1 }, { id: 'ow3', atom: 'Ow', tet: ['Hw1', 'Hw2'], k: 0, on: 0 },
  ],
  orbitals: [
    {
      /* ene step: alkene π (HOMO) with the Se=O π* (LUMO, large lobe on Se) and the C6–H σ aligned with the π system */
      id: 'ene',
      lobes: [
        { at: 'C2', toward: 'Se', len: 0.95, w: 0.58, ph: 1 }, { at: 'C2', away: 'Se', len: 0.7, w: 0.48, ph: -1 },
        { at: 'C1', dir: [0, 1, 0], len: 0.8, w: 0.5, ph: 1 }, { at: 'C1', dir: [0, -1, 0], len: 0.65, w: 0.44, ph: -1 },
        { at: 'Se', toward: 'C2', len: 0.95, w: 0.55, ph: 1 }, { at: 'Oa', away: 'Se', len: 0.55, w: 0.38, ph: -1 },
        { between: ['C6', 'H6a'], w: 0.45, ph: 1 },
      ],
      nodes: [{ between: ['Se', 'Oa'], f: 0.45, r: 0.45 }],
    },
    {
      /* [2,3] shift: five-atom (Ob=Se–C2–C1=C6) cyclic array, 6 electrons, suprafacial */
      id: 'sig',
      lobes: [
        { at: 'Ob', toward: 'C6', len: 0.8, w: 0.48, ph: 1 }, { at: 'C6', toward: 'Ob', len: 0.85, w: 0.5, ph: 1 },
        { between: ['C2', 'Se'], w: 0.45, ph: 1 }, { at: 'C1', dir: [0, 1, 0], len: 0.75, w: 0.46, ph: -1 }, { at: 'C1', dir: [0, -1, 0], len: 0.6, w: 0.4, ph: 1 },
      ],
    },
  ],
  arrows: [
    { id: 'e1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C2', 'Se'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'e2', from: { bond: ['C6', 'H6a'] }, to: { bond: ['C1', 'C6'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'e3', from: { lp: 'oa2' }, to: { bond: ['Oa', 'H6a'] }, side: [0, 0, 1] },
    { id: 'e4', from: { bond: ['Se', 'Oa'] }, to: { atom: 'Oa' }, side: [0, 0, -1], bend: 0.45 },
    { id: 's1', from: { bond: ['Se', 'Ob'] }, to: { bond: ['Ob', 'C6'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 's2', from: { bond: ['C1', 'C6'] }, to: { bond: ['C1', 'C2'] }, side: [0, -1, 0], bend: 0.45 },
    { id: 's3', from: { bond: ['C2', 'Se'] }, to: { atom: 'Se' }, side: [1, 0, 0], bend: 0.45 },
    { id: 'h1', from: { lp: 'ow1' }, to: { atom: 'Se' }, side: [0, 1, 0] },
    { id: 'h2', from: { bond: ['Se', 'Ob'] }, to: { bond: ['Ob', 'Hw1'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'h3', from: { bond: ['Ow', 'Hw1'] }, to: { atom: 'Ow' }, side: [0, -1, 0], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '1-甲基环己烯 + SeO₂', pos: F[0], arrows: ['e1', 'e2', 'e3', 'e4'], orbs: ['ene'], ep: 0,
      text: 'SeO₂ 的 Se 是亲电中心。第一步是 ene 反应：Se 连到双键取代较少的一端 C2，同时 C6 上与 π 体系平行（准直立）的 H 转移给 O，双键移到 C1=C6。',
      orb: '烯烃 HOMO（π）与 Se=O 的 π*（LUMO，大瓣在 Se 上）重叠，同时 C6–H σ 与 π 体系平行、电子流向 C1=C6：六元环过渡态，与普通 ene 反应相同（定性示意）。',
    },
    {
      title: '过渡态 1（TS1‡，ene 反应）', ts: true, pos: F[1], bonds: { 'C1-C2': 1.5, 'C1-C6': 1.5, 'C2-Se': 0.5, 'C6-H6a': 0.5, 'Oa-H6a': 0.5, 'Se-Oa': 1.5 }, lp: { oa2: 0.5, oaH: 0.5, se2: 0.5 }, q: { Se: 'δ−', C1: 'δ+' }, arrows: ['e1', 'e2', 'e3', 'e4'], orbs: ['ene'], ep: 0.12,
      text: 'C–Se 键形成、C–H 键断裂、O–H 键形成同时进行，Se 与 H 在双键的同一面（同面）。',
    },
    {
      title: '烯丙基亚硒酸（Allylseleninic acid）', pos: F[2], bonds: { 'C1-C2': 1, 'C1-C6': 2, 'C2-Se': 1, 'C6-H6a': 0, 'Oa-H6a': 1, 'Se-Oa': 1 }, lp: { oa2: 0, oaH: 1, se2: 1 }, lpSpec: LP_I1, arrows: ['s1', 's2', 's3'], orbs: ['sig'], ep: 0.28,
      text: '中间体：Se 连在 C2 上，双键暂时移到 C1=C6。接着发生 [2,3]-σ 迁移，把 O 送回 C6。',
      orb: '[2,3]-σ 迁移（定性示意）：Ob=Se–C2–C1=C6 五个原子、6 个电子的同面环状过渡态，热允许；Ob 从 Se 所在的同一面加到 C6 上。',
    },
    {
      title: '过渡态 2（TS2‡，[2,3]-σ 迁移）', ts: true, pos: F[3], bonds: { 'C6-Ob': 0.5, 'Se-Ob': 1.5, 'C1-C6': 1.5, 'C1-C2': 1.5, 'C2-Se': 0.5 }, lp: { se2: 1 }, lpSpec: LP_I1, arrows: ['s1', 's2', 's3'], orbs: ['sig'], ep: 0.44,
      text: 'C–O 键形成、C–Se 键断裂，双键回到 C1=C2。',
    },
    {
      title: '亚硒酸烯丙酯（Selenite ester）', pos: F[4], bonds: { 'C6-Ob': 1, 'Se-Ob': 1, 'C1-C6': 1, 'C1-C2': 2, 'C2-Se': 0 }, lpSpec: LP_I2, arrows: ['h1', 'h2', 'h3'], ep: 0.58,
      text: '两步周环反应的净结果：O 加在 C6 上，双键回到原来的位置。水解 O–Se 键即得烯丙醇。',
    },
    {
      title: '过渡态 3（TS3‡，水解）', ts: true, pos: F[5], bonds: { 'Se-Ow': 0.5, 'Se-Ob': 0.5, 'Ow-Hw1': 0.5, 'Ob-Hw1': 0.5 }, lp: { ow1: 0.5, ow3: 0.5 }, lpSpec: LP_I2, q: { Ow: 'δ+', Ob: 'δ−' }, arrows: ['h1', 'h2', 'h3'], ep: 0.74,
      text: '水加到 Se 上，质子转移给 Ob，O–Se 键断裂（水解的具体步骤为示意）。',
    },
    {
      title: '2-甲基环己-2-烯-1-醇 + Se(OH)₂', pos: F[6], bonds: { 'Se-Ow': 1, 'Se-Ob': 0, 'Ow-Hw1': 0, 'Ob-Hw1': 1 }, lp: { ow1: 0, ow3: 1 }, lpSpec: LP_P, ep: 1,
      text: '区域选择性：在双键取代较多的一端（C1）的烯丙位氧化，CH₂ > CH₃ > CH，所以氧化 C6 而不是甲基。Se(II) 物种最终歧化析出红色硒。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.55, type: 'R', label: '烯烃 + SeO₂' },
      { id: 'TS1', x: 0.12, E: 0.86, type: 'TS', label: 'TS1‡（ene，决速）' },
      { id: 'I1', x: 0.28, E: 0.45, type: 'I', label: '烯丙基亚硒酸' },
      { id: 'TS2', x: 0.44, E: 0.6, type: 'TS', label: 'TS2‡（[2,3]）' },
      { id: 'I2', x: 0.58, E: 0.3, type: 'I', label: '亚硒酸酯' },
      { id: 'TS3', x: 0.74, E: 0.5, type: 'TS', label: 'TS3‡（水解）' },
      { id: 'P', x: 1, E: 0.15, type: 'P', label: '烯丙醇 + Se(OH)₂' },
    ],
  },
  factors: [
    {
      id: 'site', label: '区域选择性（Regioselectivity）', def: 0,
      options: [
        { label: '氧化 C6（环 CH₂，本例）', text: 'Se 加到取代较少的 C2，烯丙位氧化发生在取代较多的 C1 一侧；C1 一侧有 CH₂（C6）和 CH₃，CH₂ 优先。' },
        { label: '氧化甲基', dE: { TS1: 0.12 }, text: '得到 (2-甲基…) 伯醇的路径较慢（示意），是次要产物。' },
        { label: '氧化 C3（C2 一侧）', dE: { TS1: 0.18 }, text: '需要 Se 加到取代较多的 C1，不利（示意）。' },
      ],
    },
    {
      id: 'cond', label: '条件（Conditions）', def: 0,
      options: [
        { label: 'SeO₂ 化学计量（本例）', text: '得到烯丙醇，部分可进一步氧化为烯酮。' },
        { label: 'SeO₂ 催化 + t-BuOOH', text: 'TBHP 把 Se(II) 再氧化回 Se(IV)，SeO₂ 只需催化量，副产物硒更少。' },
        { label: '乙酸酐中', text: '生成的醇被乙酰化为烯丙基乙酸酯，避免过度氧化。' },
      ],
    },
    {
      id: 'rel', label: '相关反应', def: 0,
      options: [
        { label: '烯反应（ene）', text: '第一步与普通 ene 反应机理相同。', jump: 'ene' },
        { label: '[2,3]-Wittig 重排', text: '第二步是同类的 [2,3]-σ 迁移。', jump: 'wittig-23' },
      ],
    },
  ],
  caveats: [
    '水解画成一步四中心过渡态，实际可能经过多步质子转移。',
    'Se 的配位几何和 Se=O 键用普通双键表示，为示意。',
  ],
};
export default rx;
