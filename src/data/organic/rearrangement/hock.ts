import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill2, tet3, vadd, vdot, vfrom, vlen, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
/* tunables (found by clash scans) */
const RELAY_O: Vec3 = [0, 0, 0];
const RELAY_HB = 2.1;
const H3O_LP = 1;
const BR_PHI = 30;
const OW_T2: Vec3 = [0.3, -0.5, -3.6];
const PARK_OUT = 1.0;
const PSI_B = 45;
const HW2_SIDE = 90;
const RELAY_TS = 1.45;
const FAR = 3.0;
/*
 * Cumene hydroperoxide: central C (Cc) at the origin, O–O up (+y). Phenyl (ipso P1) on the +z side, anti-periplanar to
 * the O–O bond (Ob on the −z side). Me1 / Me2 on ±x. The phenyl ring stays perpendicular to the plane it moves in.
 */
const C: Vec3 = [0, 0, 0];
const lastDirs: Record<string, Vec3[]> = {};
/** three tetrahedral directions around `axis` (parent bond along −axis), roll matched to the previous call with the same key */
function tetM(key: string, axis: Vec3, n = 3): Vec3[] {
  let best = tet3(axis, Y, 0);
  const prev = lastDirs[key];
  if (prev) {
    let bs = -Infinity;
    for (let r = 0; r < 360; r += 5) {
      const t = tet3(axis, Y, r);
      const sc = prev.reduce((s, d, i) => s + vdot(d, t[i]), 0);
      if (sc > bs) [bs, best] = [sc, t];
    }
  }
  lastDirs[key] = best.slice(0, n);
  return best;
}
function methyl(key: string, Cm: Vec3, axis: Vec3, p: string): Pos {
  const t = tetM(key, axis);
  return { [p]: Cm, [p + 'a']: vfrom(Cm, t[0], 1.09), [p + 'b']: vfrom(Cm, t[1], 1.09), [p + 'c']: vfrom(Cm, t[2], 1.09) };
}
function phenyl(ipso: Vec3, d: Vec3, hint: Vec3): Pos {
  const v = vnorm(vsub(hint, vmul(d, vdot(hint, d))));
  const Cr = vfrom(ipso, d, 1.39);
  const o: Pos = {};
  for (let k = 0; k < 6; k++) {
    const th = k * 60 * D2R;
    const r = vnorm(vadd(vmul(d, -Math.cos(th)), vmul(v, Math.sin(th))));
    o['P' + (k + 1)] = vfrom(Cr, r, 1.39);
    if (k) o['PH' + (k + 1)] = vfrom(Cr, r, 2.47);
  }
  return o;
}
const me2 = (d1: Vec3, d2: Vec3): Pos => ({ ...methyl('m1', vfrom(C, d1, 1.52), d1, 'M1'), ...methyl('m2', vfrom(C, d2, 1.52), d2, 'M2') });
/** a water / hydronium oxygen with listed H directions */
const ws = (O: Vec3, hs: Record<string, Vec3>, r = 0.98): Pos => {
  const o: Pos = {};
  for (const k in hs) o[k] = vfrom(O, hs[k], r);
  return o;
};

/* ---------- stage A: hydroperoxide ---------- */
const dP1A = vnorm([0, -0.333, 0.943]);
const dM1A = vnorm([0.816, -0.333, -0.471]);
const dM2A = vnorm([-0.816, -0.333, -0.471]);
const OaA = vfrom(C, Y, 1.44);
const dOb = bent(vmul(Y, -1), [0, 0, -1], 107);
const ObA = vfrom(OaA, dOb, 1.47);
const dHb = bent(vnorm(vsub(OaA, ObA)), X, 100);
const HbA = vfrom(ObA, dHb, 0.97);
const A: Pos = { Cc: C, Oa: OaA, ...phenyl(vfrom(C, dP1A, 1.52), dP1A, X), ...me2(dM1A, dM2A) };
/* H3O⁺ on an Ob lone pair */
const lpOb = tet3(vnorm(vsub(ObA, vlerp(OaA, HbA, 0.5))), vsub(HbA, OaA), 0);
const dLp = vnorm(vsub(vmul(vnorm(vsub(ObA, OaA)), 1), vmul(dHb, 0)));
void dLp;
const lpDir = vnorm(vsub(vadd(vmul(vnorm(vsub(ObA, OaA)), 1), vmul(vnorm(vsub(ObA, HbA)), 1)), vmul(lpOb[H3O_LP], 0)));
const [lpu, lpv] = (() => {
  /* the two Ob lone-pair directions: tetrahedral fill opposite Oa and Hb */
  const e1 = vnorm(vsub(OaA, ObA));
  const e2 = vnorm(vsub(HbA, ObA));
  const s = vnorm(vadd(e1, e2));
  const n = vnorm([e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]]);
  const a = 54.75 * D2R;
  return [vnorm(vadd(vmul(s, -Math.cos(a)), vmul(n, Math.sin(a)))), vnorm(vadd(vmul(s, -Math.cos(a)), vmul(n, -Math.sin(a))))];
})();
void lpDir;
const dH3O = H3O_LP ? lpv : lpu;
const OwR = vfrom(ObA, dH3O, 2.7);
const toOb = vnorm(vsub(ObA, OwR));
const h3 = tetM('w', vmul(toOb, -1));
const F: Pos[] = [];
F.push({ ...A, Ob: ObA, Hb: HbA, Ow: OwR, ...ws(OwR, { Hw3: toOb, Hw1: h3[0], Hw2: h3[1] }) });
/* TS1 protonation */
const OwT1 = vfrom(ObA, dH3O, 2.55);
F.push({ ...A, Ob: ObA, Hb: HbA, Hw3: vfrom(ObA, dH3O, 1.22), Ow: OwT1, ...ws(OwT1, { Hw1: h3[0], Hw2: h3[1] }) });
/* I1 protonated hydroperoxide */
const OwI1 = vfrom(ObA, dH3O, 2.8);
F.push({ ...A, Ob: ObA, Hb: HbA, Hw3: vfrom(ObA, dH3O, 0.98), Ow: OwI1, ...ws(OwI1, { Hw1: h3[0], Hw2: h3[1] }) });

/* ---------- stage B: phenyl migration → oxocarbenium (Ph–O⁺=CMe2, plane xy) ---------- */
/* azimuth ψ measured in the xz plane from +z toward +x */
const hd = (psi: number, y = 0, h = 1): Vec3 => vnorm([h * Math.sin(psi * D2R), y, h * Math.cos(psi * D2R)]);
const dM1B = hd(PSI_B, -0.5, 0.866);
const dM2B = hd(PSI_B + 180, -0.5, 0.866);
const OaB = vfrom(C, Y, 1.27);
const dPOa = hd(PSI_B, 0.5, 0.866);
/* TS2: ipso bridges Cc and Oa on the +z side; water leaves along the old O–O direction */
const OaT = vfrom(C, Y, 1.36);
/* the ring turns about the C–O axis from ψ = 0 (reactant) through BR_PHI (TS) to PSI_B (conjugated oxocarbenium);
   the ring-plane hint turns with it (always ψ + 90°) so the ring atoms keep their order */
const dBr = vnorm([Math.sin(BR_PHI * D2R), 0, Math.cos(BR_PHI * D2R)]);
const ipsoT = vfrom(vlerp(C, OaT, 0.5), dBr, 1.62);
const HINT_T = vnorm([Math.cos(BR_PHI * D2R), 0, -Math.sin(BR_PHI * D2R)]);
const HINT_B = hd(PSI_B + 90);
F.push({}); /* TS2 frame filled in below, once the relay-water orientation is known */
/* ---------- stage C: tetrahedral C(OH2⁺)(OPh)Me2 ---------- */
const dOwC = hd(PSI_B + 90, -0.333, 0.943);
const dM1C = hd(PSI_B - 30, -0.333, 0.943);
const dM2C = hd(PSI_B + 210, -0.333, 0.943);
const OaC = vfrom(C, Y, 1.42);
const OwC = vfrom(C, dOwC, 1.5);
const Cpart: Pos = { Cc: C, Oa: OaC, ...phenyl(vfrom(OaC, dPOa, 1.4), dPOa, HINT_B), ...me2(dM1C, dM2C) };
/* relay water between an Ow–H (pointing up) and the Oa lone pair (pointing to −z) */
const [oa1d, oa2d] = fill2(OaC, C, Cpart.P1);
const lpA = oa1d[2] < oa2d[2] ? oa1d : oa2d;
const tOw = tetM('w2', vnorm(vsub(OwC, C)));
const dHw1C = tOw.reduce((a, b) => (a[1] > b[1] ? a : b));
const dHw2C = tOw.filter((d) => d !== dHw1C).reduce((a, b) => (a[0] < b[0] ? a : b));
const tipA = vfrom(OaC, lpA, 1.0);
const tipW = vfrom(OwC, dHw1C, 0.98);
const midR = vlerp(tipA, tipW, 0.5);
const outR = vnorm(vsub(midR, C));
const halfR = vlen(vsub(tipA, tipW)) / 2;
const RELAY: Vec3 = vadd(vfrom(midR, outR, Math.sqrt(Math.max(0.3, RELAY_HB * RELAY_HB - halfR * halfR))), RELAY_O);
const dRelayHb = vnorm(vsub(tipA, RELAY));
const dRelayHw1 = vnorm(vsub(tipW, RELAY));
const [r1d, r2d] = fill2(RELAY, tipA, tipW);
const dRelayHw3 = r1d[1] < r2d[1] ? r1d : r2d;
const relay = (hbOn: 'Ob' | 'mid' | 'Oa', hw1: 'Ow' | 'mid' | 'Ob'): Pos => ({
  Ob: RELAY,
  Hb: hbOn === 'Ob' ? vfrom(RELAY, dRelayHb, 0.98) : hbOn === 'mid' ? vfrom(RELAY, dRelayHb, RELAY_TS) : vfrom(OaC, lpA, 0.98),
  Hw3: vfrom(RELAY, dRelayHw3, 0.98),
  Hw1: hw1 === 'Ow' ? tipW : hw1 === 'mid' ? vfrom(RELAY, dRelayHw1, RELAY_TS) : vfrom(RELAY, dRelayHw1, 0.98),
});
/* TS2: methyls not yet moved; the leaving water starts turning toward its relay orientation; the other water heads below */
const turn = (d0: Vec3, d1: Vec3) => vnorm(vlerp(d0, d1, 0.5));
const ObT2 = vfrom(ObA, dOb, 0.5);
const OwT2: Vec3 = OW_T2;
F[3] = {
  Cc: C, Oa: OaT, ...phenyl(ipsoT, dBr, HINT_T), ...me2(dM1A, dM2A),
  Ob: ObT2, Hb: vfrom(ObT2, turn(vnorm(vsub(HbA, ObA)), dRelayHb), 0.98), Hw3: vfrom(ObT2, turn(dH3O, dRelayHw3), 0.98),
  Ow: OwT2, ...ws(OwT2, { Hw1: h3[0], Hw2: h3[1] }),
};
/* I2: oxocarbenium; the released water moves up to the relay spot, the other water comes under the −z face */
const B: Pos = { Cc: C, Oa: OaB, ...phenyl(vfrom(OaB, dPOa, 1.4), dPOa, HINT_B), ...me2(dM1B, dM2B) };
const parkW = (O: Vec3): Pos => ({ Ob: O, Hb: vfrom(O, dRelayHb, 0.98), Hw3: vfrom(O, dRelayHw3, 0.98) });
const OB_PARK = vadd(vfrom(RELAY, outR, PARK_OUT), [0, 0.4, 0]);
const OwAtt = (r: number) => vfrom(C, hd(PSI_B + 90, -0.15), r);
const towardC = (O: Vec3) => vnorm(vsub(C, O));
const wB = tetM('w2', vmul(towardC(OwAtt(2.8)), -1));
F.push({ ...B, ...parkW(OB_PARK), Ow: OwAtt(2.8), ...ws(OwAtt(2.8), { Hw1: wB[0], Hw2: wB[1] }) });
/* TS3 water addition */
F.push({ ...B, Oa: vfrom(C, Y, 1.33), ...parkW(OB_PARK), Ow: OwAtt(2.0), ...ws(OwAtt(2.0), { Hw1: wB[0], Hw2: wB[1] }) });

F.push({ ...Cpart, Ow: OwC, Hw2: vfrom(OwC, dHw2C, 0.98), ...relay('Ob', 'Ow') });
F.push({ ...Cpart, Ow: OwC, Hw2: vfrom(OwC, dHw2C, 0.98), ...relay('mid', 'mid') });
F.push({ ...Cpart, Ow: OwC, Hw2: vfrom(OwC, dHw2C, 0.98), ...relay('Oa', 'Ob') });

/* ---------- stage E: C–OPh cleavage → protonated acetone + phenol ---------- */
const dOwE = hd(PSI_B + 90);
const dM1E = hd(PSI_B - 30);
const dM2E = hd(PSI_B + 210);
const phenol = (r: number): Pos => {
  const Oa = vfrom(C, Y, r);
  return { Oa, ...phenyl(vfrom(Oa, dPOa, 1.37), dPOa, HINT_B), Hb: vfrom(Oa, lpA, 0.97) };
};
const relayAfter: Pos = { Ob: RELAY, Hw3: vfrom(RELAY, dRelayHw3, 0.98), Hw1: vfrom(RELAY, dRelayHw1, 0.98) };
const OwT5 = vfrom(C, vnorm(vlerp(dOwC, dOwE, 0.5)), 1.38);
F.push({ Cc: C, ...phenol(2.0), ...me2(vnorm(vlerp(dM1C, dM1E, 0.5)), vnorm(vlerp(dM2C, dM2E, 0.5))), Ow: OwT5, Hw2: vfrom(OwT5, dHw2C, 0.98), ...relayAfter });
/* I5: protonated acetone (plane xz); O–H in plane, toward the relay water side */
const OwE = vfrom(C, dOwE, 1.27);
const dHw2E = bent(vnorm(vsub(C, OwE)), hd(PSI_B + 90 + HW2_SIDE), 115);
const ObNear = vfrom(OwE, dHw2E, 2.62);
const ObFar = vfrom(OwE, dHw2E, FAR);
/* the relay water (now Hw3, Hw1) turns so that its free lone pair faces the O–H it will deprotonate */
const tH = tetM('obf', dHw2E);
const relayAt = (O: Vec3): Pos => ({ Ob: O, Hw3: vfrom(O, tH[0], 0.98), Hw1: vfrom(O, tH[1], 0.98) });
F.push({ Cc: C, ...phenol(3.2), ...me2(dM1E, dM2E), Ow: OwE, Hw2: vfrom(OwE, dHw2E, 0.98), ...relayAt(ObFar) });
/* TS6 / product */
const OwP = vfrom(C, dOwE, 1.22);
F.push({ Cc: C, ...phenol(3.4), ...me2(dM1E, dM2E), Ow: vfrom(C, dOwE, 1.24), Hw2: vfrom(ObNear, vmul(dHw2E, -1), 1.31), ...relayAt(ObNear) });
F.push({ Cc: C, ...phenol(3.6), ...me2(dM1E, dM2E), Ow: OwP, Hw2: vfrom(ObFar, vmul(dHw2E, -1), 0.98), ...relayAt(ObFar) });

const meAtoms = (p: string) => [{ id: p, el: 'C' }, ...['a', 'b', 'c'].map((s) => ({ id: p + s, el: 'H' }))];
const meBonds = (p: string) => [{ a: 'Cc', b: p, o: 1 }, ...['a', 'b', 'c'].map((s) => ({ a: p, b: p + s, o: 1 }))];
const rx: Reaction = {
  id: 'hock',
  module: 'rearrangement',
  netCharge: 1,
  equation: 'PhC(CH₃)₂–OOH —H⁺→ PhOH + CH₃COCH₃（异丙苯法制苯酚和丙酮）',
  view: { target: [0.3, 0.9, -0.5], dir: [0.75, 0.1, 0.65], dist: 20 },
  atoms: [
    { id: 'Cc', el: 'C' }, ...meAtoms('M1'), ...meAtoms('M2'),
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ id: 'P' + k, el: 'C' })), ...[2, 3, 4, 5, 6].map((k) => ({ id: 'PH' + k, el: 'H' })),
    { id: 'Oa', el: 'O' }, { id: 'Ob', el: 'O' }, { id: 'Hb', el: 'H' },
    { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' }, { id: 'Hw3', el: 'H' },
  ],
  bonds: [
    ...meBonds('M1'), ...meBonds('M2'),
    { a: 'Cc', b: 'P1', o: 1 }, { a: 'Oa', b: 'P1', o: 0 },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ a: 'P' + k, b: 'P' + ((k % 6) + 1), o: k % 2 ? 2 : 1, ref: '@P' })),
    ...[2, 3, 4, 5, 6].map((k) => ({ a: 'P' + k, b: 'PH' + k, o: 1 })),
    { a: 'Cc', b: 'Oa', o: 1 }, { a: 'Oa', b: 'Ob', o: 1 }, { a: 'Ob', b: 'Hb', o: 1 }, { a: 'Oa', b: 'Hb', o: 0 },
    { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'Ow', b: 'Hw3', o: 1 }, { a: 'Ob', b: 'Hw3', o: 0 }, { a: 'Ob', b: 'Hw1', o: 0 }, { a: 'Ob', b: 'Hw2', o: 0 },
    { a: 'Cc', b: 'Ow', o: 0 },
  ],
  centers: { P: ['P1', 'P2', 'P3', 'P4', 'P5', 'P6'] },
  lps: [
    { id: 'oa1', atom: 'Oa', tet: ['Cc', 'Ob'], k: 0 }, { id: 'oa2', atom: 'Oa', tet: ['Cc', 'Ob'], k: 1 }, { id: 'oa3', atom: 'Oa', toward: 'Cc', on: 0 },
    { id: 'ob1', atom: 'Ob', tet: ['Oa', 'Hb'], k: 0 }, { id: 'ob2', atom: 'Ob', toward: 'Hw3' }, { id: 'obN', atom: 'Ob', toward: 'Oa', on: 0 },
    { id: 'owA', atom: 'Ow', opp: ['Hw1', 'Hw2', 'Hw3'] }, { id: 'owB', atom: 'Ow', toward: 'Hw3', on: 0 }, { id: 'owC', atom: 'Ow', toward: 'Hw1', on: 0 }, { id: 'owD', atom: 'Ow', toward: 'Hw2', on: 0 },
  ],
  orbitals: [
    {
      id: 'mig',
      lobes: [{ between: ['Cc', 'P1'], w: 0.5, ph: 1 }, { at: 'Oa', away: 'Ob', len: 0.8, w: 0.5, ph: 1 }, { at: 'Ob', away: 'Oa', len: 0.55, w: 0.42, ph: -1 }],
      nodes: [{ between: ['Oa', 'Ob'], f: 0.5, r: 0.55 }],
    },
    {
      id: 'add',
      lobes: [
        { at: 'Ow', toward: 'Cc', len: 0.85, w: 0.52, ph: 1 }, { at: 'Cc', dir: [0, 0, -1], len: 1.0, w: 0.6, ph: 1 }, { at: 'Cc', dir: [0, 0, 1], len: 1.0, w: 0.6, ph: -1 },
        { at: 'Oa', dir: [0, 0, -1], len: 0.55, w: 0.42, ph: -1 }, { at: 'Oa', dir: [0, 0, 1], len: 0.55, w: 0.42, ph: 1 },
      ],
      nodes: [{ between: ['Cc', 'Oa'], f: 0.55, r: 0.55 }],
    },
  ],
  arrows: [
    { id: 'p1', from: { lp: 'ob2' }, to: { atom: 'Hw3' } },
    { id: 'p2', from: { bond: ['Ow', 'Hw3'] }, to: { atom: 'Ow' }, side: [0, -1, 0], bend: 0.4 },
    { id: 'm1', from: { bond: ['Cc', 'P1'] }, to: { bond: ['Oa', 'P1'] }, side: [1, 0, 0], bend: 0.5 },
    { id: 'm2', from: { bond: ['Oa', 'Ob'] }, to: { atom: 'Ob' }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'm3', from: { lp: 'oa2' }, to: { bond: ['Cc', 'Oa'] }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'a1', from: { lp: 'owB' }, to: { atom: 'Cc' } },
    { id: 'a2', from: { bond: ['Cc', 'Oa'] }, to: { atom: 'Oa' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'r1', from: { lp: 'oa2' }, to: { atom: 'Hb' } },
    { id: 'r2', from: { bond: ['Ob', 'Hb'] }, to: { atom: 'Ob' }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'r3', from: { lp: 'obN' }, to: { atom: 'Hw1' } },
    { id: 'r4', from: { bond: ['Ow', 'Hw1'] }, to: { atom: 'Ow' }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'c1', from: { lp: 'owC' }, to: { bond: ['Cc', 'Ow'] }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'c2', from: { bond: ['Cc', 'Oa'] }, to: { atom: 'Oa' }, side: [1, 0, 0], bend: 0.4 },
    { id: 't1', from: { lp: 'ob2' }, to: { atom: 'Hw2' } },
    { id: 't2', from: { bond: ['Ow', 'Hw2'] }, to: { atom: 'Ow' }, side: [0, 1, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '异丙苯氢过氧化物 + H₃O⁺', pos: F[0], q: { Ow: '+' }, arrows: ['p1', 'p2'], ep: 0,
      text: '异丙苯经空气自动氧化（自由基链反应）得到氢过氧化物。酸先使末端 OH 质子化，把它变成好的离去基团 H₂O。',
    },
    {
      title: '过渡态 1（TS1‡，质子化）', ts: true, pos: F[1], bonds: { 'Ob-Hw3': 0.5, 'Ow-Hw3': 0.5 }, lp: { ob2: 0.5, owB: 0.5 }, q: { Ob: 'δ+', Ow: 'δ+' }, arrows: ['p1', 'p2'], ep: 0.07,
      text: '快速、可逆的质子转移。',
    },
    {
      title: '质子化的氢过氧化物', pos: F[2], bonds: { 'Ob-Hw3': 1, 'Ow-Hw3': 0 }, lp: { ob2: 0, owB: 1 }, lpSpec: { ob1: { opp: ['Oa', 'Hb', 'Hw3'] }, owA: { tet: ['Hw1', 'Hw2'], k: 0 }, owB: { tet: ['Hw1', 'Hw2'], k: 1 } }, q: { Ob: '+' }, arrows: ['m1', 'm2', 'm3'], orbs: ['mig'], ep: 0.14,
      text: '与 O–O 键反式共平面的苯基从碳迁移到缺电子的 Oa 上，同时水离去；Oa 的孤对电子形成 C=O⁺。',
      orb: 'C–Ph σ 键与 O–O σ*（弱键，LUMO 低）反式共平面，苯基带着电子对从背面进入 Oa。苯基迁移能力最强，所以迁移的是苯基而不是甲基。',
    },
    {
      title: '过渡态 2（TS2‡，苯基迁移，决速步）', ts: true, pos: F[3], bonds: { 'Cc-P1': 0.5, 'Oa-P1': 0.5, 'Oa-Ob': 0.5, 'Cc-Oa': 1.5 }, lp: { oa2: 0.5, obN: 0.5 }, lpSpec: { ob1: { opp: ['Oa', 'Hb', 'Hw3'] }, owA: { tet: ['Hw1', 'Hw2'], k: 0 }, owB: { tet: ['Hw1', 'Hw2'], k: 1 } }, q: { Oa: 'δ+', Ob: 'δ+' }, arrows: ['m1', 'm2', 'm3'], orbs: ['mig'], ep: 0.25,
      text: '苯基桥连 C 与 O（类似苯鎓离子的过渡态）。',
    },
    {
      title: '氧鎓碳正离子（Oxocarbenium ion）', pos: F[4], bonds: { 'Cc-P1': 0, 'Oa-P1': 1, 'Oa-Ob': 0, 'Cc-Oa': 2 }, lp: { oa2: 0, obN: 1 }, lpSpec: { oa1: { opp: ['Cc', 'P1'] }, ob1: { tet: ['Hb', 'Hw3'], k: 0 }, obN: { tet: ['Hb', 'Hw3'], k: 1 }, owA: { tet: ['Hw1', 'Hw2'], k: 0 }, owB: { tet: ['Hw1', 'Hw2'], k: 1 } }, q: { Oa: '+' }, arrows: ['a1', 'a2'], orbs: ['add'], ep: 0.36,
      text: '得到 Ph–O⁺=C(CH₃)₂（也可写成碳正离子，被 O 的孤对电子稳定）。水进攻缺电子的碳。',
      orb: '水的孤对电子（HOMO）与 C=O⁺ 的 π*（LUMO）在碳上的大叶同相重叠。',
    },
    {
      title: '过渡态 3（TS3‡，水加成）', ts: true, pos: F[5], bonds: { 'Cc-Ow': 0.5, 'Cc-Oa': 1.5 }, lp: { owB: 0.5, oa2: 0.5 }, lpSpec: { oa1: { opp: ['Cc', 'P1'] }, oa2: { dir: [0, 0, 1] }, owB: { toward: 'Cc' }, ob1: { tet: ['Hb', 'Hw3'], k: 0 }, obN: { tet: ['Hb', 'Hw3'], k: 1 } }, q: { Ow: 'δ+', Oa: 'δ+' }, arrows: ['a1', 'a2'], orbs: ['add'], ep: 0.45,
      text: '亲核加成，得到质子化的半缩酮。',
    },
    {
      title: '质子化的半缩酮', pos: F[6], bonds: { 'Cc-Ow': 1, 'Cc-Oa': 1 }, lp: { owB: 0, oa2: 1 }, lpSpec: { oa1: { tet: ['Cc', 'P1'], k: 0 }, oa2: { toward: 'Hb' }, owA: { opp: ['Cc', 'Hw1', 'Hw2'] }, obN: { toward: 'Hw1' }, ob1: { opp: ['Hb', 'Hw3', 'Hw1'] } }, q: { Ow: '+' }, arrows: ['r1', 'r2', 'r3', 'r4'], ep: 0.54,
      text: '刚离去的那分子水作中转：从 O–H₂⁺ 接过一个质子，同时把自己的一个质子交给 OPh 的 O（图中画成一步协同的接力转移）。',
    },
    {
      title: '过渡态 4（TS4‡，经水接力的质子转移）', ts: true, pos: F[7], bonds: { 'Oa-Hb': 0.5, 'Ob-Hb': 0.5, 'Ob-Hw1': 0.5, 'Ow-Hw1': 0.5 }, lp: { oa2: 0.5, ob2: 0.5, obN: 0.5, owC: 0.5 }, lpSpec: { oa1: { tet: ['Cc', 'P1'], k: 0 }, oa2: { toward: 'Hb' }, ob2: { toward: 'Hb' }, obN: { toward: 'Hw1' }, ob1: { opp: ['Hb', 'Hw3', 'Hw1'] }, owA: { opp: ['Cc', 'Hw1', 'Hw2'] } }, q: { Ow: 'δ+', Oa: 'δ+' }, arrows: ['r1', 'r2', 'r3', 'r4'], ep: 0.62,
      text: '质子从一个 O 经水传到另一个 O。',
    },
    {
      title: 'O-质子化的苯基醚', pos: F[8], bonds: { 'Oa-Hb': 1, 'Ob-Hb': 0, 'Ob-Hw1': 1, 'Ow-Hw1': 0 }, lp: { oa2: 0, ob2: 1, obN: 0, owC: 1 }, lpSpec: { oa1: { opp: ['Cc', 'P1', 'Hb'] }, ob1: { tet: ['Hw3', 'Hw1'], k: 0 }, ob2: { tet: ['Hw3', 'Hw1'], k: 1 }, owA: { tet: ['Cc', 'Hw2'], k: 0 }, owC: { tet: ['Cc', 'Hw2'], k: 1 } }, q: { Oa: '+' }, arrows: ['c1', 'c2'], ep: 0.7,
      text: 'PhOH 成为好的离去基团。OH 的孤对电子推动 C–OPh 键断裂，苯酚离去。',
    },
    {
      title: '过渡态 5（TS5‡，苯酚离去）', ts: true, pos: F[9], bonds: { 'Cc-Oa': 0.5, 'Cc-Ow': 1.5 }, lp: { owC: 0.5, oa3: 0.5 }, lpSpec: { oa1: { opp: ['Cc', 'P1', 'Hb'] }, ob1: { tet: ['Hw3', 'Hw1'], k: 0 }, ob2: { tet: ['Hw3', 'Hw1'], k: 1 }, owA: { tet: ['Cc', 'Hw2'], k: 0 }, owC: { tet: ['Cc', 'Hw2'], k: 1 } }, q: { Oa: 'δ+', Ow: 'δ+' }, arrows: ['c1', 'c2'], ep: 0.79,
      text: '半缩酮分解。',
    },
    {
      title: '质子化的丙酮 + 苯酚', pos: F[10], bonds: { 'Cc-Oa': 0, 'Cc-Ow': 2 }, lp: { owC: 0, oa3: 1 }, lpSpec: { oa1: { tet: ['P1', 'Hb'], k: 0 }, oa3: { tet: ['P1', 'Hb'], k: 1 }, ob1: { tet: ['Hw3', 'Hw1'], k: 0 }, ob2: { toward: 'Hw2' }, owA: { away: 'Cc', ang: 60, az: 180, ref: 'Hw2' } }, q: { Ow: '+' }, arrows: ['t1', 't2'], ep: 0.86,
      text: '水夺去 C=O⁺H 的质子。',
    },
    {
      title: '过渡态 6（TS6‡，去质子）', ts: true, pos: F[11], bonds: { 'Ow-Hw2': 0.5, 'Ob-Hw2': 0.5 }, lp: { ob2: 0.5, owD: 0.5 }, lpSpec: { oa1: { tet: ['P1', 'Hb'], k: 0 }, oa3: { tet: ['P1', 'Hb'], k: 1 }, ob1: { tet: ['Hw3', 'Hw1'], k: 0 }, ob2: { toward: 'Hw2' }, owA: { away: 'Cc', ang: 60, az: 180, ref: 'Hw2' } }, q: { Ow: 'δ+', Ob: 'δ+' }, arrows: ['t1', 't2'], ep: 0.93,
      text: '质子转移。',
    },
    {
      title: '苯酚 + 丙酮 + H₃O⁺（Products）', pos: F[12], bonds: { 'Ow-Hw2': 0, 'Ob-Hw2': 1 }, lp: { ob2: 0, owD: 1 }, lpSpec: { oa1: { tet: ['P1', 'Hb'], k: 0 }, oa3: { tet: ['P1', 'Hb'], k: 1 }, ob1: { opp: ['Hw3', 'Hw1', 'Hw2'] }, owA: { away: 'Cc', ang: 60, az: 0, ref: 'M1' }, owD: { away: 'Cc', ang: 60, az: 180, ref: 'M1' } }, q: { Ob: '+' }, ep: 1,
      text: '得到苯酚和丙酮，H₃O⁺ 再生（酸催化）。这是工业上同时生产苯酚和丙酮的异丙苯法。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '氢过氧化物 + H₃O⁺' },
      { id: 'TS1', x: 0.07, E: 0.58, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.14, E: 0.53, type: 'I', label: 'ROOH₂⁺' },
      { id: 'TS2', x: 0.25, E: 0.9, type: 'TS', label: 'TS2‡（迁移，决速）' },
      { id: 'I2', x: 0.36, E: 0.58, type: 'I', label: 'PhO⁺=CMe₂' },
      { id: 'TS3', x: 0.45, E: 0.64, type: 'TS', label: 'TS3‡' },
      { id: 'I3', x: 0.54, E: 0.42, type: 'I', label: '质子化半缩酮' },
      { id: 'TS4', x: 0.62, E: 0.48, type: 'TS', label: 'TS4‡' },
      { id: 'I4', x: 0.7, E: 0.44, type: 'I', label: 'PhO⁺H–' },
      { id: 'TS5', x: 0.79, E: 0.55, type: 'TS', label: 'TS5‡' },
      { id: 'I5', x: 0.86, E: 0.3, type: 'I', label: '质子化丙酮' },
      { id: 'TS6', x: 0.93, E: 0.35, type: 'TS', label: 'TS6‡' },
      { id: 'P', x: 1, E: 0.05, type: 'P', label: '苯酚 + 丙酮' },
    ],
  },
  factors: [
    {
      id: 'apt', label: '迁移基团（Migrating group）', def: 0,
      options: [
        { label: '苯基（本例）', text: '苯基能用 π 电子稳定桥连过渡态，迁移能力远大于甲基，所以只得到苯酚 + 丙酮。' },
        { label: '若甲基迁移（假想）', dE: { TS2: 0.15 }, text: '甲基迁移会得到苯乙酮 + 甲醇；实际上这条路径很难竞争（能量为示意）。' },
      ],
    },
    {
      id: 'acid', label: '酸（Acid）', def: 0,
      options: [
        { label: '稀 H₂SO₄（本例）', text: '少量强酸即可催化。' },
        { label: '无酸', dE: { R: -0.1 }, text: 'OH 难以离去，氢过氧化物比较稳定，可储存（工业上先浓缩再酸分解；能量为示意）。' },
      ],
    },
    {
      id: 'rel', label: '相关反应（Related）', def: 0,
      options: [
        { label: 'Hock 重排（本例）', text: '迁移到缺电子的 O 上，与 Baeyer–Villiger 氧化中的迁移本质相同。' },
        { label: 'Baeyer–Villiger 氧化', text: 'Criegee 中间体中的基团迁移到 O 上，离去基团是羧酸根。', jump: 'baeyer-villiger' },
      ],
    },
  ],
  caveats: [
    '异丙苯自动氧化生成氢过氧化物（自由基链反应）的过程没有画出。',
    '半缩酮质子转移画成经一个水分子的协同接力；实际也可能分步经溶剂完成。用 H₃O⁺ 代表酸。',
  ],
};
export default rx;
