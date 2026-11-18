import type { LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, tet3, vadd, vdot, vfrom, vlen, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, RING, addH, lerpPos, relax as relaxAll } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];

/*
 * Ethyl benzoate (ring in the xz plane, C7 on +x, O1 toward +z, OEt (O2) toward −z) + DIBAL-H drawn as Me2AlH
 * (iBu → Me). (1) The Lewis-acidic Al binds the carbonyl O1 (O1+–Al− adduct). (2) The Al–H hydride is delivered
 * intramolecularly to C7 (four-centre) → tetrahedral O–AlMe2 hemiacetal, stable at −78 °C. (3) Aqueous work-up:
 * water adds to Al, its H goes to O1, Al–O1 breaks → hemiacetal + Me2AlOH. (4) The hemiacetal collapses to
 * benzaldehyde + EtOH (drawn as a direct H shift; in reality water/acid mediated).
 */
/* relax heavy atoms only: the fixed ring hydrogens are taken out and put back unchanged */
const RING_H = ['H2', 'H3', 'H4', 'H5', 'H6'];
const relax = (p: Record<string, Vec3>, b: DistC[], o: Parameters<typeof relaxAll>[2]) => {
  const heavyOnly = Object.fromEntries(Object.entries(p).filter(([k]) => !RING_H.includes(k)));
  const out = relaxAll(heavyOnly, b, o);
  RING_H.forEach((k) => p[k] && (out[k] = p[k]));
  return out;
};
const ringP: Pos = {};
for (let k = 1; k <= 6; k++) ringP['C' + k] = RING.Cp(k);
for (let k = 2; k <= 6; k++) ringP['H' + k] = vfrom(RING.Cp(k), RING.rh(k), 1.08);
const FIX = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'];
const memo: Record<string, Vec3> = {};
const ETH: DistC[] = [['O2', 'Ce1', 1.45], ['Ce1', 'Ce2', 1.52], ['C1', 'C7', 1.49]];
const HS = { Ce1: ['He1', 'He2'], Ce2: ['He3', 'He4', 'He5'] };
const pairs = (b: DistC[]) => b.map(([a, c]) => [a, c] as [string, string]);

/* ---------- organic part per state ---------- */
const C7_0 = vfrom(ringP.C1, [1, 0, 0], 1.49);
const g0: Pos = { ...ringP, C7: C7_0, O1: vfrom(C7_0, [0.5, 0, 0.866], 1.22), O2: vfrom(C7_0, [0.5, 0, -0.866], 1.34) };
g0.Ce1 = vfrom(g0.O2, [1, -0.3, 0], 1.45);
g0.Ce2 = vfrom(g0.Ce1, [0.3, -0.5, -1], 1.52);
const RO = { fixed: FIX, iters: 1500, rep: 2.4 };
const B_R: DistC[] = [...ETH, ['C7', 'O1', 1.22], ['C7', 'O2', 1.34]];
const B_C: DistC[] = [...ETH, ['C7', 'O1', 1.26], ['C7', 'O2', 1.31]]; /* Al-bound carbonyl: C=O longer */
const B_T: DistC[] = [...ETH, ['C7', 'O1', 1.4], ['C7', 'O2', 1.43]];
const B_P: DistC[] = [['O2', 'Ce1', 1.43], ['Ce1', 'Ce2', 1.52], ['C1', 'C7', 1.48], ['C7', 'O1', 1.22]];
const R = relax(g0, B_R, RO);
const C = relax(R, B_C, RO);
const T = relax({ ...C, O1: vadd(C.O1, vmul(Y, -0.35)), O2: vadd(C.O2, vmul(Y, -0.35)) }, B_T, RO);
/* aldehyde: OEt leaves (as EtOH) away from the ring, toward −z/−y */
const awayE = vnorm(vadd(vsub(T.O2, T.C7), [0, -0.7, 0]));
const pG: Pos = { ...T, O1: [T.O1[0], 0, T.O1[2]], O2: vfrom(T.O2, awayE, 1.9), Ce1: vadd(T.Ce1, vmul(awayE, 1.9)), Ce2: vadd(T.Ce2, vmul(awayE, 1.9)) };
const P = relax(pG, B_P, RO);

/* ---------- aluminium unit ---------- */
/* Al binds O1 from above the carbonyl plane, leaning toward the lone pair that points away from the ring, so that
   its H can reach C7's top face while the methyls stay clear of the ring and of OEt */
const synLp = bent(vnorm(vsub(R.C7, R.O1)), vsub(R.C7, R.C1), 120); /* the lone pair anti to the ring (pointing +x) */
const uOC = vnorm(vsub(R.O1, R.C7));
const dAdd = vnorm(vadd(vmul(synLp, 0.1), Y));
const dTS = vnorm(vadd(vadd(vmul(synLp, 0.1), vmul(uOC, 0.6)), Y));
let alMemo: Record<string, Vec3> = {};
const alUnit = (Al: Vec3, axis: Vec3, hTarget: Vec3 | null, planar: boolean): Pos => {
  /* three substituents (Hal, Cm1, Cm2) tetrahedral (or trigonal) around `axis` (pointing away from the O donor);
     roll: Hal toward hTarget if given, otherwise continuity with the previous call */
  const ids = ['Hal', 'Cm1', 'Cm2'];
  let best: Vec3[] = tet3(axis, Y, 0);
  let bs = -Infinity;
  for (let r = 0; r < 360; r += 5) {
    const t = tet3(axis, Y, r).map((d) => (planar ? vnorm(vsub(d, vmul(axis, vdot(d, axis)))) : d));
    const sc = hTarget ? vdot(t[0], vnorm(vsub(hTarget, Al))) + 0.2 * t.slice(1).reduce((acc, d, i) => acc + (alMemo[ids[i + 1]] ? vdot(d, alMemo[ids[i + 1]]) : 0), 0) : t.reduce((acc, d, i) => acc + (alMemo[ids[i]] ? vdot(d, alMemo[ids[i]]) : 0), 0);
    if (sc > bs) [bs, best] = [sc, t];
  }
  ids.forEach((k, i) => (alMemo[k] = best[i]));
  return { Al, Hal: vfrom(Al, best[0], 1.6), Cm1: vfrom(Al, best[1], 1.97), Cm2: vfrom(Al, best[2], 1.97) };
};
const F: Pos[] = [];
const up7 = (p: Pos) => vfrom(p.C7, Y, 2.6);
/* k0: free Me2AlH (trigonal) approaching O1 */
F[0] = { ...R, ...alUnit(vfrom(R.O1, dAdd, 3.6), dAdd, up7(R), true) };
/* k2: O1–Al adduct, Al tetrahedral, H pointing at C7's top face */
F[2] = { ...C, ...alUnit(vfrom(C.O1, dAdd, 1.95), dAdd, up7(C), false) };
/* k4: tetrahedral aluminium hemiacetal: Al over O1, Me2 trigonal, H on C7 (top face) */
{
  const Al = vfrom(T.O1, dTS, 1.85);
  const u = alUnit(Al, dTS, null, false);
  F[4] = { ...T, ...u, Hal: vfrom(T.C7, bent(vnorm(vsub(T.O1, T.C7)), Y, 108), 1.1) };
}
/* water: parked, then next to Al on its open face (k4), poised to protonate O1 */
const Wpark: Vec3 = vadd(R.C7, [4.6, 2.4, 3.6]);
const water = (O: Vec3, h1: Vec3, h2dir: Vec3) => ({ Ow: O, Hw1: vfrom(O, vsub(h1, O), 0.97), Hw2: vfrom(O, h2dir, 0.97) });
for (const k of [0, 2]) Object.assign(F[k], water(Wpark, vadd(Wpark, [-0.5, -0.5, -0.7]), [0.5, 0.6, 0.6]));
const OwNear = vfrom(F[4].Al, vnorm(vadd(uOC, [0.5, -0.3, 0.3])), 2.9);
Object.assign(F[4], water(OwNear, F[4].O1, vnorm([0.5, 0.6, 0.6])));
/* k6: hemiacetal PhCH(OEt)OH + Me2Al–OH (Al moved out) */
{
  const dOw = vnorm(vsub(OwNear, F[4].Al));
  const Al = vfrom(F[4].Al, vnorm(vadd(dTS, dOw)), 1.4);
  const Ow = vfrom(Al, dOw, 1.75);
  const u = alUnit(Al, vmul(dOw, -1), null, true);
  F[6] = { ...T, ...u, Hal: F[4].Hal, Ow, Hw2: vfrom(Ow, vadd(dOw, [0, 0.6, 0]), 0.97) };
  F[6].Hw1 = vfrom(T.O1, bent(vnorm(vsub(T.C7, T.O1)), vsub(OwNear, T.O1), 108), 0.97);
}
/* k8: benzaldehyde (H in the plane where OEt was) + EtOH + Me2AlOH */
{
  const dH = bent(vnorm(vsub(P.O1, P.C7)), vsub(T.O2, T.C7), 120);
  F[8] = { ...P, Hal: vfrom(P.C7, dH, 1.1), Al: F[6].Al, Cm1: F[6].Cm1, Cm2: F[6].Cm2, Ow: F[6].Ow, Hw2: F[6].Hw2 };
  F[8].Hw1 = vfrom(P.O2, bent(vnorm(vsub(P.Ce1, P.O2)), vsub(P.O2, P.C7), 108), 0.97);
}
void alMemo;
/* hydrogens of ethyl and methyls */
const heavy = (k: number): [string, string][] => {
  const b = pairs(k <= 2 ? B_R : k <= 6 ? B_T : B_P);
  return [...b, ['Al', 'Cm1'], ['Al', 'Cm2']];
};
for (const k of [0, 2, 4, 6, 8]) F[k] = addH(F[k], heavy(k), { ...HS, Cm1: ['Hm1', 'Hm2', 'Hm3'], Cm2: ['Hm4', 'Hm5', 'Hm6'] }, memo);
/* transition states */
F[1] = lerpPos(F[0], F[2], 0.5);
alMemo = {};
F[3] = lerpPos(F[2], F[4], 0.5);
F[3].Hal = vlerp(F[2].Hal, F[4].Hal, 0.5);
F[3].Hal = vfrom(F[3].C7, vsub(F[3].Hal, F[3].C7), 1.45);
F[5] = lerpPos(F[4], F[6], 0.5);
{
  /* four-centre TS: put Ow 2.15 Å from Al and 2.45 Å from O1 (on the side it came from); H bridges Ow and O1 */
  const A = F[5].Al;
  const B = F[5].O1;
  const d = vlen(vsub(B, A));
  const u = vnorm(vsub(B, A));
  const x = (d * d + 2.15 * 2.15 - 2.45 * 2.45) / (2 * d);
  const h = vsub(F[5].Ow, A);
  const w = vnorm(vsub(h, vmul(u, vdot(h, u))));
  const Ow = vadd(vadd(A, vmul(u, x)), vmul(w, Math.sqrt(Math.max(0, 2.15 * 2.15 - x * x))));
  const sh = vsub(Ow, F[5].Ow);
  F[5].Ow = Ow;
  F[5].Hw2 = vadd(F[5].Hw2, sh);
  const m = vlerp(Ow, B, 0.5);
  F[5].Hw1 = vfrom(m, vsub(m, A), 0.45);
}
F[7] = lerpPos(F[6], F[8], 0.5);
F[7].Hw1 = vfrom(vlerp(F[7].O1, F[7].O2, 0.5), vsub(vlerp(F[7].O1, F[7].O2, 0.5), F[7].C7), 0.5);
F[7].Hal = vfrom(F[7].C7, vlerp(vnorm(vsub(F[6].Hal, F[6].C7)), vnorm(vsub(F[8].Hal, F[8].C7)), 0.5), 1.1);

const LP_ADD: Record<string, LpMode> = { o11: { tet: ['C7', 'Al'], k: 0 } };
const LP_T: Record<string, LpMode> = { o11: { tet: ['C7', 'Al'], k: 0 }, o12: { tet: ['C7', 'Al'], k: 1 } };
const LP_HA: Record<string, LpMode> = { o11: { tet: ['C7', 'Hw1'], k: 0 }, o12: { tet: ['C7', 'Hw1'], k: 1 }, ow1: { tet: ['Al', 'Hw2'], k: 0 }, ow2: { tet: ['Al', 'Hw2'], k: 1 } };
const LP_P: Record<string, LpMode> = {
  o11: { away: 'C7', ang: 60, az: 90, ref: 'C1' }, o12: { away: 'C7', ang: 60, az: 270, ref: 'C1' }, o21: { tet: ['Ce1', 'Hw1'], k: 0 }, o22: { tet: ['Ce1', 'Hw1'], k: 1 },
  ow1: { tet: ['Al', 'Hw2'], k: 0 }, ow2: { tet: ['Al', 'Hw2'], k: 1 },
};
const ALP = { Al: 'electron-deficient' as const };

const rx: Reaction = {
  id: 'dibal',
  module: 'reduction',
  netCharge: 0,
  equation: '苯甲酸乙酯 + DIBAL-H（−78 °C，CH₂Cl₂ 或甲苯）→ 铝半缩醛 →（水解后处理）苯甲醛 + 乙醇（图中 i-Bu 画成 Me）',
  view: { target: [2.6, 0.9, 0.4], dir: [0.15, 0.62, 0.77], dist: 18 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7'].map((id) => ({ id, el: 'C' })), ...['H2', 'H3', 'H4', 'H5', 'H6'].map((id) => ({ id, el: 'H' })),
    { id: 'O1', el: 'O' }, { id: 'O2', el: 'O' }, { id: 'Ce1', el: 'C' }, { id: 'Ce2', el: 'C' }, ...['He1', 'He2', 'He3', 'He4', 'He5'].map((id) => ({ id, el: 'H' })),
    { id: 'Al', el: 'Al' }, { id: 'Hal', el: 'H' }, { id: 'Cm1', el: 'C' }, { id: 'Cm2', el: 'C' }, ...['Hm1', 'Hm2', 'Hm3', 'Hm4', 'Hm5', 'Hm6'].map((id) => ({ id, el: 'H' })),
    { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' },
  ],
  bonds: [
    ...RING.ringBonds([2, 1, 2, 1, 2, 1]), ...[2, 3, 4, 5, 6].map((k) => ({ a: 'C' + k, b: 'H' + k, o: 1 })),
    { a: 'C1', b: 'C7', o: 1 }, { a: 'C7', b: 'O1', o: 2, ref: 'C1' }, { a: 'C7', b: 'O2', o: 1 }, { a: 'O2', b: 'Ce1', o: 1 }, { a: 'Ce1', b: 'Ce2', o: 1 },
    { a: 'Ce1', b: 'He1', o: 1 }, { a: 'Ce1', b: 'He2', o: 1 }, { a: 'Ce2', b: 'He3', o: 1 }, { a: 'Ce2', b: 'He4', o: 1 }, { a: 'Ce2', b: 'He5', o: 1 },
    { a: 'Al', b: 'Hal', o: 1 }, { a: 'Al', b: 'Cm1', o: 1 }, { a: 'Al', b: 'Cm2', o: 1 },
    ...['1', '2', '3'].map((k) => ({ a: 'Cm1', b: 'Hm' + k, o: 1 })), ...['4', '5', '6'].map((k) => ({ a: 'Cm2', b: 'Hm' + k, o: 1 })),
    { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 },
    { a: 'O1', b: 'Al', o: 0 }, { a: 'C7', b: 'Hal', o: 0 }, { a: 'Ow', b: 'Al', o: 0 }, { a: 'O1', b: 'Hw1', o: 0 }, { a: 'O2', b: 'Hw1', o: 0 },
  ],
  centers: { ring: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'] },
  lps: [
    { id: 'o11', atom: 'O1', away: 'C7', ang: 60, az: 90, ref: 'C1' }, { id: 'o12', atom: 'O1', away: 'C7', ang: 60, az: 270, ref: 'C1' },
    { id: 'o21', atom: 'O2', tet: ['C7', 'Ce1'], k: 0 }, { id: 'o22', atom: 'O2', tet: ['C7', 'Ce1'], k: 1 }, { id: 'o23', atom: 'O2', toward: 'C7', on: 0 },
    { id: 'ow1', atom: 'Ow', tet: ['Hw1', 'Hw2'], k: 0 }, { id: 'ow2', atom: 'Ow', tet: ['Hw1', 'Hw2'], k: 1 }, { id: 'ow3', atom: 'Ow', tet: ['Hw1', 'Hw2'], k: 0, on: 0 },
  ],
  orbitals: [
    {
      /* Al-bound carbonyl: lowered π* (LUMO) receives the Al–H σ electrons */
      id: 'lumo',
      lobes: [
        { between: ['Al', 'Hal'], w: 0.42, ph: 1 }, { at: 'C7', toward: 'Hal', len: 1.0, w: 0.58, ph: 1 }, { at: 'C7', away: 'Hal', len: 0.8, w: 0.5, ph: -1 },
        { at: 'O1', par: ['C7', 'Hal'], len: 0.6, w: 0.42, ph: -1 }, { at: 'O1', par: ['Hal', 'C7'], len: 0.6, w: 0.42, ph: 1 },
      ],
      nodes: [{ between: ['C7', 'O1'], f: 0.45, r: 0.45 }],
    },
  ],
  arrows: [
    { id: 'c1', from: { lp: 'o12' }, to: { bond: ['O1', 'Al'] }, side: [0, 1, 0] },
    { id: 'h1', from: { bond: ['Al', 'Hal'] }, to: { bond: ['C7', 'Hal'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'h2', from: { bond: ['C7', 'O1'] }, to: { atom: 'O1' }, side: [-1, 0, 0], bend: 0.45 },
    { id: 'w1', from: { lp: 'ow1' }, to: { bond: ['Ow', 'Al'] }, side: [0, 1, 0] },
    { id: 'w2', from: { bond: ['O1', 'Al'] }, to: { bond: ['O1', 'Hw1'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'w3', from: { bond: ['Ow', 'Hw1'] }, to: { atom: 'Ow' }, side: [0, -1, 0], bend: 0.45 },
    { id: 'e1', from: { bond: ['O1', 'Hw1'] }, to: { bond: ['C7', 'O1'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'e2', from: { bond: ['C7', 'O2'] }, to: { atom: 'O2' }, side: [1, 0, 0], bend: 0.45 },
    { id: 'e3', from: { lp: 'o23' }, to: { bond: ['O2', 'Hw1'] }, side: [0, -1, 0] },
  ],
  keyframes: [
    {
      title: '苯甲酸乙酯 + DIBAL-H（−78 °C）', pos: F[0], exceptions: ALP, arrows: ['c1'], ep: 0,
      text: 'DIBAL-H（i-Bu₂AlH）是中性的 Lewis 酸：Al 只有 6 个价电子，先与酯羰基 O 配位，然后才转移负氢。',
    },
    {
      title: '过渡态 1（TS1‡，O→Al 配位）', ts: true, pos: F[1], bonds: { 'O1-Al': 0.5, 'C7-O1': 1.75 }, lp: { o12: 0.5 }, q: { O1: 'δ+', Al: 'δ−' }, arrows: ['c1'], ep: 0.1,
      text: '羰基 O 的孤对电子进入 Al 的空 p 轨道。',
    },
    {
      title: 'O–Al 配合物（Lewis 酸–碱加合物）', pos: F[2], bonds: { 'O1-Al': 1, 'C7-O1': 2 }, lp: { o12: 0 }, lpSpec: LP_ADD, q: { O1: '+', Al: '−' }, arrows: ['h1', 'h2'], orbs: ['lumo'], ep: 0.2,
      text: '配位使羰基更缺电子，Al 上的 H 正好位于羰基碳上方，可以分子内转移。',
      orb: 'O 与 Al 配位后 C=O π*（LUMO）降低，Al–H σ 电子从同一面进入 π* 在 C 上的大瓣（定性示意）。',
    },
    {
      title: '过渡态 2（TS2‡，分子内负氢转移，决速）', ts: true, pos: F[3], bonds: { 'Al-Hal': 0.5, 'C7-Hal': 0.5, 'C7-O1': 1.5 }, lp: { o12: 0.5 }, lpSpec: LP_ADD, q: { O1: 'δ+', Al: 'δ−' }, arrows: ['h1', 'h2'], orbs: ['lumo'], ep: 0.34,
      text: '四中心过渡态（Al–H–C–O）。',
    },
    {
      title: '四面体铝半缩醛（−78 °C 下稳定）', pos: F[4], bonds: { 'Al-Hal': 0, 'C7-Hal': 1, 'C7-O1': 1 }, lp: { o12: 1 }, lpSpec: LP_T, exceptions: ALP, arrows: ['w1', 'w2', 'w3'], ep: 0.48,
      text: '关键：−78 °C 下这个四面体中间体不会塌缩成醛（O 被 Al 牢牢占据，OEt 不离去），所以不会被第二个负氢继续还原。只有加水后处理才放出醛。',
    },
    {
      title: '过渡态 3（TS3‡，水解 O–Al）', ts: true, pos: F[5], bonds: { 'Ow-Al': 0.5, 'O1-Al': 0.5, 'Ow-Hw1': 0.5, 'O1-Hw1': 0.5 }, lp: { ow1: 0.5, ow3: 0.5 }, lpSpec: LP_T, q: { Ow: 'δ+', O1: 'δ−' }, exceptions: ALP, arrows: ['w1', 'w2', 'w3'], ep: 0.62,
      text: '后处理：水加到 Al 上，质子转移到 O1，O–Al 键断裂（示意）。此时过量的 DIBAL-H 已被淬灭。',
    },
    {
      title: '半缩醛 + Me₂Al–OH', pos: F[6], bonds: { 'Ow-Al': 1, 'O1-Al': 0, 'Ow-Hw1': 0, 'O1-Hw1': 1 }, lp: { ow1: 0, ow3: 1 }, lpSpec: LP_HA, exceptions: ALP, arrows: ['e1', 'e2', 'e3'], ep: 0.74,
      text: '半缩醛不稳定，在水溶液中分解为醛和乙醇。',
    },
    {
      title: '过渡态 4（TS4‡，半缩醛分解）', ts: true, pos: F[7], bonds: { 'O1-Hw1': 0.5, 'O2-Hw1': 0.5, 'C7-O1': 1.5, 'C7-O2': 0.5 }, lp: { o23: 0.5 }, lpSpec: LP_HA, exceptions: ALP, arrows: ['e1', 'e2', 'e3'], ep: 0.86,
      text: '画成分子内质子转移的一步；实际由水或酸介导（示意）。',
    },
    {
      title: '苯甲醛 + 乙醇', pos: F[8], bonds: { 'O1-Hw1': 0, 'O2-Hw1': 1, 'C7-O1': 2, 'C7-O2': 0 }, lp: { o23: 0 }, lpSpec: LP_P, exceptions: ALP, ep: 1,
      text: '得到醛。必须严格控制 1 当量 DIBAL-H 与低温：升温时中间体塌缩为醛，醛会被剩余的 DIBAL-H 还原成醇。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.55, type: 'R', label: '酯 + DIBAL-H' },
      { id: 'TS1', x: 0.1, E: 0.6, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.2, E: 0.45, type: 'I', label: 'O–Al 配合物' },
      { id: 'TS2', x: 0.34, E: 0.78, type: 'TS', label: 'TS2‡（负氢转移，决速）' },
      { id: 'I2', x: 0.48, E: 0.15, type: 'I', label: '铝半缩醛' },
      { id: 'TS3', x: 0.62, E: 0.4, type: 'TS', label: 'TS3‡（水解）' },
      { id: 'I3', x: 0.74, E: 0.25, type: 'I', label: '半缩醛' },
      { id: 'TS4', x: 0.86, E: 0.42, type: 'TS', label: 'TS4‡' },
      { id: 'P', x: 1, E: 0.18, type: 'P', label: '醛 + 乙醇' },
    ],
  },
  factors: [
    {
      id: 'temp', label: '温度（Temperature）', def: 0,
      options: [
        { label: '−78 °C，1 当量（本例）', text: '四面体中间体稳定，后处理得到醛。' },
        { label: '室温或过量 DIBAL-H', dE: { I2: 0.25 }, text: '中间体塌缩为醛后被继续还原，得到苄醇（示意）。' },
      ],
    },
    {
      id: 'reag', label: '试剂对比（Reagent）', def: 0,
      options: [
        { label: 'DIBAL-H（本例）', text: '中性 Lewis 酸性负氢试剂，先配位再分子内转移负氢。' },
        { label: 'LiAlH₄', text: '离子型强负氢试剂，四面体中间体立即塌缩，醛被继续还原：酯 → 醇。', jump: 'lialh4' },
        { label: 'Weinreb 酰胺 + 金属有机试剂', text: '另一种停在羰基阶段的策略：N–OMe 与金属螯合使四面体中间体稳定。' },
      ],
    },
    {
      id: 'sub', label: '其他底物（Substrate）', def: 0,
      options: [
        { label: '酯 → 醛（本例）', text: '最常用的用途。' },
        { label: '腈 → 醛', text: '加成生成亚胺铝，水解得醛。' },
        { label: 'α,β-不饱和酯', text: '低温下仍以 1,2-还原为主，可得烯丙醇或烯醛（视当量与温度）。' },
      ],
    },
  ],
  caveats: [
    'i-Bu 画成甲基；DIBAL-H 实际以二聚体存在，图中画成单体。',
    '后处理（水解与半缩醛分解）各画成一步，实际经多步质子转移。',
  ],
};
export default rx;
