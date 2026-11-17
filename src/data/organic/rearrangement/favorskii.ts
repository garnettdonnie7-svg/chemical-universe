import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill1, fill2, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
/* tunables (found by clash scans) */
const W1: Vec3 = [3.6, -1.8, -1.1];
const W2: Vec3 = [3.6, 1.2, -2.8];
const PERP_W: Vec3 = [0, 0, -1];
const OB_PARK: Vec3 = [5.6, 2.6, 1.2];
const LP_D: Vec3 = vnorm([0.3, 0.75, -0.6]);
const C1_D_DIR: Vec3 = vnorm([0.6, 0.6, 0.5]);
/*
 * 2-Chlorocyclohexanone in the xz plane (y up). C1 (C=O) at +x, C2 (C–Cl) at −z, C6 at +z.
 * Stage A: six-membered ring.  Stage B: bicyclo[3.1.0]hexan-6-one (C2–C6 bonded, C1 the cyclopropanone carbon
 * tilted up).  Stage C: tetrahedral adduct.  Stage D: C1–C2 broken, ester on C6, carbanion at C2.
 */
const hexA: Pos = {};
/* C2 at −z, C6 at +z */
for (let k = 1; k <= 6; k++) {
  const th = (k - 1) * -60 * D2R;
  hexA['C' + k] = [0.1 + 1.53 * Math.cos(th), k % 2 ? 0.2 : -0.2, 1.53 * Math.sin(th)];
}
const pentB: Pos = {};
const pang: Record<string, number> = { C2: -36, C3: -108, C4: 180, C5: 108, C6: 36 };
for (const id in pang) {
  const th = pang[id] * D2R;
  pentB[id] = [-0.2 + 1.31 * Math.cos(th), id === 'C4' ? -0.35 : 0, 1.31 * Math.sin(th)];
}
const uB = vnorm([0.57, 0.82, 0]);
const midB = vlerp(pentB.C2, pentB.C6, 0.5);
const C1B = vfrom(midB, uB, 1.28);
/* normal of the cyclopropanone plane, pointing to +x (the exo face, where MeO⁻ adds) */
const nB = vnorm([0.82, -0.57, 0]);
const dPlus = vnorm(vadd(vmul(uB, Math.cos(54.75 * D2R)), vmul(nB, Math.sin(54.75 * D2R))));
const dMinus = vnorm(vsub(vmul(uB, Math.cos(54.75 * D2R)), vmul(nB, Math.sin(54.75 * D2R))));

/* ---- ring hydrogens ---- */
const up2 = (c: Vec3, a: Vec3, b: Vec3): [Vec3, Vec3] => {
  const [u, v] = fill2(c, a, b);
  return u[1] > v[1] ? [u, v] : [v, u];
};
function ringH(p: Pos): Pos {
  const o: Pos = {};
  const nb: Record<string, [string, string]> = { C3: ['C2', 'C4'], C4: ['C3', 'C5'], C5: ['C4', 'C6'] };
  for (const c in nb) {
    const [u, v] = up2(p[c], p[nb[c][0]], p[nb[c][1]]);
    o['H' + c[1] + 'a'] = vfrom(p[c], u, 1.09);
    o['H' + c[1] + 'b'] = vfrom(p[c], v, 1.09);
  }
  return o;
}
/* ---- stage A: chloro ketone ---- */
const A: Pos = { ...hexA };
A.Ok = vfrom(A.C1, X, 1.22);
const antiC6 = vnorm(vsub(A.C2, A.C6));
const [c2u, c2v] = fill2(A.C2, A.C1, A.C3);
const dCl = vdot(c2u, antiC6) > vdot(c2v, antiC6) ? c2u : c2v;
const dH2A = dCl === c2u ? c2v : c2u;
A.Cl = vfrom(A.C2, dCl, 1.79);
A.H2 = vfrom(A.C2, dH2A, 1.09);
const [h6u, h6v] = up2(A.C6, A.C1, A.C5);
const dH6a = h6v; /* axial (down), parallel to the C=O π* */
A.H6a = vfrom(A.C6, dH6a, 1.09);
A.H6b = vfrom(A.C6, h6u, 1.09);
Object.assign(A, ringH(A));
/* ---- stage B: cyclopropanone ---- */
const B: Pos = { ...pentB, C1: C1B, Ok: vfrom(C1B, uB, 1.21) };
B.H2 = vfrom(B.C2, fill1(B.C2, B.C1, B.C3, B.C6), 1.09);
B.H6b = vfrom(B.C6, fill1(B.C6, B.C1, B.C2, B.C5), 1.09);
Object.assign(B, ringH(B));
/* ---- stage C: tetrahedral adduct ---- */
const C: Pos = { ...B, Ok: vfrom(C1B, dMinus, 1.41), Ob: vfrom(C1B, dPlus, 1.43) };
/* ---- stage D: ring-opened ester + carbanion ---- */
const C1D = vfrom(pentB.C6, C1_D_DIR, 1.51);
const OkD = vfrom(C1D, bent(vnorm(vsub(pentB.C6, C1D)), [0, 1, 0], 123), 1.21);
const ObD = vfrom(C1D, fill1(C1D, pentB.C6, OkD), 1.34);
const H2D = vfrom(pentB.C2, fill1(pentB.C2, pentB.C3, pentB.C6, vadd(pentB.C2, LP_D)), 1.09);
const D: Pos = { ...B, C1: C1D, Ok: OkD, Ob: ObD, H2: H2D };
/* product: C2 now CH2 */
const [e2u, e2v] = fill2(pentB.C2, pentB.C3, pentB.C6);
const dH2E = vdot(e2u, vnorm(vsub(H2D, pentB.C2))) > vdot(e2v, vnorm(vsub(H2D, pentB.C2))) ? e2u : e2v;
const dH6E = dH2E === e2u ? e2v : e2u;
const E: Pos = { ...D, H2: vfrom(pentB.C2, dH2E, 1.09) };

/* ---- methoxide groups ---- */
/* last methyl-H directions per group, so successive frames pick the matching roll (no H collapse when lerping) */
const lastH: Record<string, Vec3[]> = {};
function meO(pre: string, O: Vec3, back: Vec3, perp: Vec3, ang = 110): Pos {
  const dC = bent(vnorm(back), perp, ang);
  const Cm = vfrom(O, dC, 1.42);
  let best: Vec3[] = tet3(dC, perp, 0);
  const prev = lastH[pre];
  if (prev) {
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const t = tet3(dC, perp, r);
      const sc = t.reduce((s, d, i) => s + vdot(d, prev[i]), 0);
      if (sc > bs) [bs, best] = [sc, t];
    }
  }
  lastH[pre] = best;
  return { ['O' + pre]: O, ['C' + pre]: Cm, ['H' + pre + '1']: vfrom(Cm, best[0], 1.09), ['H' + pre + '2']: vfrom(Cm, best[1], 1.09), ['H' + pre + '3']: vfrom(Cm, best[2], 1.09) };
}
/** methoxide a with its oxygen at O, its lone pair / O–H pointing along `toward` */
const meA = (O: Vec3, toward: Vec3, perp: Vec3 = X) => meO('a', O, toward, perp);
const meB = (O: Vec3, toward: Vec3) => meO('b', O, toward, [0, -1, 0.3]);
const meBester = (p: Pos) => meO('b', p.Ob, vsub(p.C1, p.Ob), vsub(p.Ok, p.C1), 118);

const F: Pos[] = [];
const lerpP = (a: Pos, b: Pos, t: number): Pos => {
  const o: Pos = {};
  for (const k in a) o[k] = b[k] ? vlerp(a[k], b[k], t) : a[k];
  return o;
};
/* k0 reactants */
const Oa0 = vfrom(A.C6, dH6a, 3.0);
const ObPark = meB(OB_PARK, vsub(A.C1, OB_PARK));
F.push({ ...A, ...meA(Oa0, vmul(dH6a, -1)), ...ObPark });
/* k1 TS1 deprotonation */
const Oa1 = vfrom(A.C6, dH6a, 2.62);
F.push({ ...A, H6a: vfrom(A.C6, dH6a, 1.38), ...meA(Oa1, vmul(dH6a, -1)), ...ObPark });
/* k2 enolate + MeOH */
const Oa2 = vfrom(A.C6, dH6a, 3.4);
const A2: Pos = { ...A, H6b: vfrom(A.C6, fill1(A.C6, A.C1, A.C5), 1.08) };
F.push({ ...A2, H6a: vfrom(Oa2, dH6a, -0.97), ...meA(Oa2, vmul(dH6a, -1)), ...ObPark });
/* k3 TS2 ring closure (intramolecular SN2) */
const T2 = lerpP(A2, B, 0.5);
T2.Cl = vfrom(T2.C2, dCl, 2.25);
const mA2 = meA(Oa2, vmul(dH6a, -1));
F.push({ ...T2, H6a: vfrom(Oa2, dH6a, -0.97), ...mA2, ...ObPark });
/* k4 cyclopropanone + Cl⁻ ; MeOH moves round to the far side, MeO⁻ b approaches */
const Cl4: Vec3 = [-1.5, -1.5, -4.5];
const Cl6: Vec3 = [-1.5, -1.5, -4.5];
const W1dir = vnorm(vsub(B.C2, W1));
const ObNear = vfrom(C1B, dPlus, 3.0);
F.push({ ...B, Cl: Cl4, H6a: vfrom(W1, W1dir, 0.97), ...meA(W1, W1dir, PERP_W), ...meB(ObNear, vsub(C1B, ObNear)) });
/* k5 TS3 MeO⁻ addition */
const ObTS = vfrom(C1B, dPlus, 2.0);
const T3: Pos = { ...B, Ok: vfrom(C1B, vlerp(uB, dMinus, 0.4), 1.29) };
const W2dir = vnorm(vsub(B.C2, W2));
F.push({ ...T3, Cl: Cl6, H6a: vfrom(W2, W2dir, 0.97), ...meA(W2, W2dir, PERP_W), ...meB(ObTS, vsub(C1B, ObTS)) });
/* k6 tetrahedral adduct; MeOH waits above C2 */
const Oa6 = vfrom(B.C2, LP_D, 3.6);
const toC2 = vnorm(vsub(B.C2, Oa6));
F.push({ ...C, Cl: Cl6, H6a: vfrom(Oa6, toC2, 0.97), ...meA(Oa6, toC2, PERP_W), ...meO('b', C.Ob, vsub(C.C1, C.Ob), [0, 0, 1], 112) });
/* k7 TS4 C1–C2 cleavage */
const T4 = lerpP(C, D, 0.5);
const Oa8 = vfrom(B.C2, LP_D, 3.0);
const toC2b = vnorm(vsub(B.C2, Oa8));
F.push({ ...T4, Cl: Cl6, H6a: vfrom(Oa6, toC2, 0.97), ...meA(Oa6, toC2, PERP_W), ...meBester(T4) });
/* k8 ester + carbanion */
F.push({ ...D, Cl: Cl6, H6a: vfrom(Oa8, toC2b, 0.97), ...meA(Oa8, toC2b, PERP_W), ...meBester(D) });
/* k9 TS5 protonation */
const Oa9 = vfrom(B.C2, LP_D, 2.65);
F.push({ ...lerpP(D, E, 0.5), Cl: Cl6, H6a: vfrom(B.C2, vlerp(LP_D, dH6E, 0.5), 1.4), ...meA(Oa9, toC2b, PERP_W), ...meBester(D) });
/* k10 product */
const Oa10 = vfrom(B.C2, LP_D, 3.6);
F.push({ ...E, Cl: Cl6, H6a: vfrom(B.C2, dH6E, 1.09), ...meA(Oa10, toC2b, PERP_W), ...meBester(E) });

const at = (ids: string[], el: string) => ids.map((id) => ({ id, el }));
const OK_SP2 = (ref: string) => ({ ok1: { away: 'C1', ang: 60, az: 0, ref }, ok2: { away: 'C1', ang: 60, az: 180, ref } });
const OK_SP3 = { ok1: { away: 'C1', ang: 70.5, az: 0, ref: 'C2' }, ok2: { away: 'C1', ang: 70.5, az: 120, ref: 'C2' }, ok3: { away: 'C1', ang: 70.5, az: 240, ref: 'C2' } };
const rx: Reaction = {
  id: 'favorskii',
  module: 'rearrangement',
  netCharge: -2,
  equation: '2-氯环己酮 + 2 MeO⁻ → 环戊烷甲酸甲酯 + Cl⁻ + MeO⁻（净消耗 1 当量 MeO⁻）',
  view: { target: [1, 0.3, -0.3], dir: [0.25, 1, 0.5], dist: 20 },
  atoms: [
    ...at(['C1', 'C2', 'C3', 'C4', 'C5', 'C6'], 'C'), { id: 'Ok', el: 'O' }, { id: 'Cl', el: 'Cl' },
    ...at(['H2', 'H3a', 'H3b', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b'], 'H'),
    { id: 'Oa', el: 'O' }, { id: 'Ca', el: 'C' }, ...at(['Ha1', 'Ha2', 'Ha3'], 'H'),
    { id: 'Ob', el: 'O' }, { id: 'Cb', el: 'C' }, ...at(['Hb1', 'Hb2', 'Hb3'], 'H'),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
    { a: 'C1', b: 'Ok', o: 2 }, { a: 'C2', b: 'Cl', o: 1 }, { a: 'C2', b: 'C6', o: 0 },
    { a: 'C2', b: 'H2', o: 1 }, { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 }, { a: 'C4', b: 'H4a', o: 1 }, { a: 'C4', b: 'H4b', o: 1 },
    { a: 'C5', b: 'H5a', o: 1 }, { a: 'C5', b: 'H5b', o: 1 }, { a: 'C6', b: 'H6a', o: 1 }, { a: 'C6', b: 'H6b', o: 1 },
    { a: 'Oa', b: 'Ca', o: 1 }, { a: 'Ca', b: 'Ha1', o: 1 }, { a: 'Ca', b: 'Ha2', o: 1 }, { a: 'Ca', b: 'Ha3', o: 1 }, { a: 'Oa', b: 'H6a', o: 0 }, { a: 'C2', b: 'H6a', o: 0 },
    { a: 'Ob', b: 'Cb', o: 1 }, { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, { a: 'Cb', b: 'Hb3', o: 1 }, { a: 'C1', b: 'Ob', o: 0 },
  ],
  lps: [
    { id: 'ok1', atom: 'Ok', away: 'C1', ang: 60, az: 0, ref: 'C2' }, { id: 'ok2', atom: 'Ok', away: 'C1', ang: 60, az: 180, ref: 'C2' }, { id: 'ok3', atom: 'Ok', perp: ['C2', 'C6'], on: 0 },
    { id: 'cl1', atom: 'Cl', away: 'C2', ang: 70.5, az: 0, ref: 'C1' }, { id: 'cl2', atom: 'Cl', away: 'C2', ang: 70.5, az: 120, ref: 'C1' }, { id: 'cl3', atom: 'Cl', away: 'C2', ang: 70.5, az: 240, ref: 'C1' }, { id: 'cl4', atom: 'Cl', toward: 'C2', on: 0 },
    { id: 'oaH', atom: 'Oa', toward: 'H6a' }, { id: 'oa1', atom: 'Oa', away: 'Ca', ang: 70.5, az: 120, ref: 'H6a' }, { id: 'oa2', atom: 'Oa', away: 'Ca', ang: 70.5, az: 240, ref: 'H6a' },
    { id: 'obN', atom: 'Ob', toward: 'C1' }, { id: 'ob1', atom: 'Ob', away: 'Cb', ang: 70.5, az: 120, ref: 'C1' }, { id: 'ob2', atom: 'Ob', away: 'Cb', ang: 70.5, az: 240, ref: 'C1' },
    { id: 'c2L', atom: 'C2', opp: ['C3', 'C6', 'H2'], on: 0 },
  ],
  orbitals: [
    {
      id: 'dep',
      lobes: [
        { between: ['C6', 'H6a'], w: 0.45, ph: 1 }, { at: 'C1', perp: ['C6', 'C2'], len: 1.0, w: 0.6, ph: -1 }, { at: 'C1', perp: ['C2', 'C6'], len: 1.0, w: 0.6, ph: 1 },
        { at: 'Ok', perp: ['C6', 'C2'], len: 0.55, w: 0.42, ph: 1 }, { at: 'Ok', perp: ['C2', 'C6'], len: 0.55, w: 0.42, ph: -1 },
      ],
      nodes: [{ between: ['C1', 'Ok'], f: 0.55, r: 0.6 }],
    },
    {
      id: 'sn2',
      lobes: [{ at: 'C6', toward: 'C2', len: 0.95, w: 0.56, ph: 1 }, { at: 'C2', away: 'Cl', len: 0.8, w: 0.5, ph: 1 }, { at: 'Cl', away: 'C2', len: 0.6, w: 0.45, ph: -1 }],
      nodes: [{ between: ['C2', 'Cl'], f: 0.45, r: 0.6 }],
    },
    {
      id: 'add',
      lobes: [
        { at: 'Ob', toward: 'C1', len: 0.9, w: 0.55, ph: 1 }, { at: 'C1', perp: ['C6', 'C2'], len: 1.0, w: 0.6, ph: 1 }, { at: 'C1', perp: ['C2', 'C6'], len: 1.0, w: 0.6, ph: -1 },
        { at: 'Ok', perp: ['C6', 'C2'], len: 0.55, w: 0.42, ph: -1 }, { at: 'Ok', perp: ['C2', 'C6'], len: 0.55, w: 0.42, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'Ok'], f: 0.55, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'd1', from: { lp: 'oaH' }, to: { atom: 'H6a' } },
    { id: 'd2', from: { bond: ['C6', 'H6a'] }, to: { bond: ['C6', 'C1'] }, side: [1, 0, 0], bend: 0.5 },
    { id: 'd3', from: { bond: ['C1', 'Ok'] }, to: { atom: 'Ok' }, side: [0, 1, 0], bend: 0.4 },
    { id: 's0', from: { lp: 'ok3' }, to: { bond: ['C1', 'Ok'] }, side: [0, 0, 1], bend: 0.4 },
    { id: 's1', from: { bond: ['C1', 'C6'] }, to: { bond: ['C6', 'C2'] }, side: [1, 0, 0], bend: 0.5 },
    { id: 's2', from: { bond: ['C2', 'Cl'] }, to: { atom: 'Cl' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'n1', from: { lp: 'obN' }, to: { atom: 'C1' }, side: [0, 1, 0] },
    { id: 'o1', from: { lp: 'ok3' }, to: { bond: ['C1', 'Ok'] }, side: [1, 0, 0], bend: 0.4 },
    { id: 'o2', from: { bond: ['C1', 'C2'] }, to: { atom: 'C2' }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'p1', from: { lp: 'c2L' }, to: { atom: 'H6a' } },
    { id: 'p2', from: { bond: ['Oa', 'H6a'] }, to: { atom: 'Oa' }, side: [1, 0, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '2-氯环己酮 + MeO⁻（Reactants）', pos: F[0], q: { Oa: '−', Ob: '−' }, arrows: ['d1', 'd2', 'd3'], orbs: ['dep'], ep: 0,
      text: '甲醇钠先夺取远离 Cl 的那一侧 α′-H（C6–H），生成烯醇负离子。与 C=O 共轭的直立 C–H 最容易去质子。',
      orb: 'C6 上直立的 C–H σ 键与 C=O 的 π*（垂直于环平面）平行，去质子后的电子对可以直接离域到 C=O 上。',
    },
    {
      title: '过渡态 1（TS1‡，去质子）', ts: true, pos: F[1], bonds: { 'C6-H6a': 0.5, 'Oa-H6a': 0.5, 'C1-C6': 1.5, 'C1-Ok': 1.5 }, lp: { oaH: 0.5, ok3: 0.5 }, q: { Oa: 'δ−', Ok: 'δ−', Ob: '−' }, arrows: ['d1', 'd2', 'd3'], orbs: ['dep'], ep: 0.1,
      text: '可逆的去质子（烯醇化）。',
    },
    {
      title: '烯醇负离子（Enolate）', pos: F[2], bonds: { 'C6-H6a': 0, 'Oa-H6a': 1, 'C1-C6': 2, 'C1-Ok': 1 }, lp: { oaH: 0, ok3: 1 }, q: { Ok: '−', Ob: '−' }, arrows: ['s0', 's1', 's2'], orbs: ['sn2'], ep: 0.2,
      text: '烯醇负离子的亲核碳 C6 位于 C2–Cl 的背面。环折叠后，C6 从背面进攻 C2 并把 Cl⁻ 挤出（分子内 SN2）。',
      orb: '烯醇 C6 的 p 轨道（HOMO）与 C2–Cl 的 σ*（LUMO）在 C2 背面同相重叠，所以 C2 构型翻转。',
    },
    {
      title: '过渡态 2（TS2‡，成环、失去 Cl⁻，决速步）', ts: true, pos: F[3], bonds: { 'C1-C6': 1.5, 'C2-C6': 0.5, 'C2-Cl': 0.5, 'C1-Ok': 1.5 }, lp: { ok3: 0.5, cl4: 0.5 }, q: { Ok: 'δ−', Cl: 'δ−', Ob: '−' }, arrows: ['s0', 's1', 's2'], orbs: ['sn2'], ep: 0.33,
      text: '形成三元环。也有观点认为，极性溶剂中先失去 Cl⁻ 生成氧杂烯丙基正离子（2-oxyallyl cation），再对旋闭环为环丙酮（存在争议）。',
    },
    {
      title: '环丙酮中间体（Cyclopropanone）', pos: F[4], bonds: { 'C1-C6': 1, 'C2-C6': 1, 'C2-Cl': 0, 'C1-Ok': 2 }, lp: { ok3: 0, cl4: 1 }, q: { Cl: '−', Ob: '−' }, arrows: ['n1', 'd3'], orbs: ['add'], ep: 0.45,
      text: '得到稠合的环丙酮（双环[3.1.0]己-6-酮）。三元环张力很大，其 C=O 极易被亲核试剂进攻。',
      orb: 'MeO⁻ 的孤对电子（HOMO）从环外一侧进攻环丙酮 C=O 的 π*（LUMO），π* 在碳上的叶较大。',
    },
    {
      title: '过渡态 3（TS3‡，MeO⁻ 加成）', ts: true, pos: F[5], bonds: { 'C1-Ob': 0.5, 'C1-Ok': 1.5 }, lp: { obN: 0.5, ok3: 0.5 }, q: { Ob: 'δ−', Ok: 'δ−', Cl: '−' }, arrows: ['n1', 'd3'], orbs: ['add'], ep: 0.55,
      text: '亲核加成，释放部分环张力。',
    },
    {
      title: '四面体中间体（Tetrahedral intermediate）', pos: F[6], bonds: { 'C1-Ob': 1, 'C1-Ok': 1 }, lp: { obN: 0, ok3: 1 }, lpSpec: OK_SP3, q: { Ok: '−', Cl: '−' }, arrows: ['o1', 'o2'], ep: 0.65,
      text: 'O⁻ 推回形成 C=O，三元环中一根 C–C 键断裂，电子对留在碳上。断裂哪一根，取决于哪一侧生成的碳负离子更稳定；本例两根等价。',
    },
    {
      title: '过渡态 4（TS4‡，开环）', ts: true, pos: F[7], bonds: { 'C1-C2': 0.5, 'C1-Ok': 1.5 }, lp: { ok3: 0.5, c2L: 0.5 }, lpSpec: OK_SP3, q: { Ok: 'δ−', C2: 'δ−', Cl: '−' }, arrows: ['o1', 'o2'], ep: 0.75,
      text: '开环释放全部三元环张力。',
    },
    {
      title: '酯 + 碳负离子', pos: F[8], bonds: { 'C1-C2': 0, 'C1-Ok': 2 }, lp: { ok3: 0, c2L: 1 }, lpSpec: OK_SP2('C6'), q: { C2: '−', Cl: '−' }, arrows: ['p1', 'p2'], ep: 0.83,
      text: '六元环缩成五元环，C1 成为环外的甲酯基。C2 上的碳负离子立即被 MeOH 质子化。实际上开环与质子化可能几乎同步（碳负离子不一定是游离中间体）。',
    },
    {
      title: '过渡态 5（TS5‡，质子化）', ts: true, pos: F[9], bonds: { 'C2-H6a': 0.5, 'Oa-H6a': 0.5 }, lp: { c2L: 0.5, oaH: 0.5 }, lpSpec: OK_SP2('C6'), q: { C2: 'δ−', Oa: 'δ−', Cl: '−' }, arrows: ['p1', 'p2'], ep: 0.9,
      text: '质子转移，再生 MeO⁻。',
    },
    {
      title: '环戊烷甲酸甲酯（Product）', pos: F[10], bonds: { 'C2-H6a': 1, 'Oa-H6a': 0 }, lp: { c2L: 0, oaH: 1 }, lpSpec: OK_SP2('C6'), q: { Oa: '−', Cl: '−' }, ep: 1,
      text: '得到缩环的环戊烷甲酸甲酯。总结果：α-卤代酮在碱作用下发生骨架重排，生成少一个环碳的羧酸衍生物。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.6, type: 'R', label: '氯代酮 + MeO⁻' },
      { id: 'TS1', x: 0.1, E: 0.7, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.2, E: 0.64, type: 'I', label: '烯醇负离子' },
      { id: 'TS2', x: 0.33, E: 0.88, type: 'TS', label: 'TS2‡（成环，决速）' },
      { id: 'I2', x: 0.45, E: 0.5, type: 'I', label: '环丙酮' },
      { id: 'TS3', x: 0.55, E: 0.58, type: 'TS', label: 'TS3‡' },
      { id: 'I3', x: 0.65, E: 0.42, type: 'I', label: '四面体中间体' },
      { id: 'TS4', x: 0.75, E: 0.6, type: 'TS', label: 'TS4‡' },
      { id: 'I4', x: 0.83, E: 0.52, type: 'I', label: '碳负离子' },
      { id: 'TS5', x: 0.9, E: 0.56, type: 'TS', label: 'TS5‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '环戊烷甲酸甲酯' },
    ],
  },
  factors: [
    {
      id: 'path', label: '机理（存在争议）', def: 0,
      options: [
        { label: '环丙酮中间体（本例）', text: '有 α′-H 时的主流机理。¹⁴C 标记的 2-氯环己酮重排后，标记平均分布在产物的羧基碳与相邻环碳上，支持对称的环丙酮中间体（标记实验细节待核实）。' },
        { label: '半二苯乙醇酸路径（无 α′-H）', dE: { TS2: 0.15 }, text: '底物没有可去质子的 α′-H 时，MeO⁻ 先加到 C=O 上，再发生 1,2-迁移把 Cl⁻ 挤出（准 Favorskii 重排），与二苯乙醇酸重排的迁移步骤类似。', jump: 'benzilic-acid' },
      ],
    },
    {
      id: 'nu', label: '碱 / 亲核试剂（Base）', def: 0,
      options: [
        { label: 'MeO⁻（本例）', text: '得到甲酯。' },
        { label: 'HO⁻', text: '得到羧酸盐，酸化后为环戊烷甲酸。' },
        { label: 'R₂NH', text: '得到酰胺。' },
      ],
    },
    {
      id: 'regio', label: '开环方向（Ring opening）', def: 0,
      options: [
        { label: '对称环丙酮（本例）', text: '两根键等价。' },
        { label: '不对称环丙酮', dE: { TS4: -0.08, I4: -0.08 }, text: '断裂那根能生成较稳定碳负离子的键（如生成苄基负离子）。因此两种互为异构的 α-卤代酮可以得到同一个产物（示意）。' },
      ],
    },
  ],
  caveats: [
    'Na⁺ 与溶剂 MeOH 未画出。环己酮 / 环丙酮的构象与键角为示意，由六元环线性插值到双环结构。',
    '成环步：图中按分子内 SN2（C2 构型翻转）画出；极性溶剂中也可能经氧杂烯丙基正离子（存在争议，待核实）。哪一步决速随底物与条件变化（待核实）。',
  ],
};
export default rx;
