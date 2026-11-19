import type { AtomDef, BondDef, Keyframe, LpDef, LpMode, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill1, fill2, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Shared builder for base-catalysed aldol addition + E1cB dehydration (C03 aldol, C04 Claisen–Schmidt).
 * A = enolisable carbonyl R_A–C1a(=O1a)–C2a(Ha1,Ha2,Ha3); B = aldehyde R_B–C1b(=O1b)–H1b; one HO⁻ (Ow–Hw) shuttles
 * protons. Eleven frames: R, TS1 (deprotonation), I1 (enolate), TS2 (C–C bond), I2 (alkoxide), TS3 (O-protonation),
 * I3 (aldol), TS4 (α-deprotonation), I4 (enolate), TS5 (loss of HO⁻, E1cB), P.
 * Geometry is built from internal coordinates (NeRF). Dihedral conventions (C2a substituents relative to O1a–C1a–C2a,
 * C1b substituents relative to C1a–C2a–C1b) are chosen so that:
 *  - the C–H removed in each deprotonation lies perpendicular to the C=O plane (σ(C–H) aligned with π*),
 *  - B attacks the enolate face opposite to the one HO⁻ used, at the Bürgi–Dunitz angle,
 *  - in I4 the C1b–O1b bond is parallel to the carbanion p orbital (E1cB alignment) and R_B is anti to C1a,
 *    which gives the (E)-enone; the HO⁻ / H2O and the leaving HO⁻ all stay on the lower face.
 */
function nerf(a: Vec3, b: Vec3, c: Vec3, len: number, ang: number, dih: number): Vec3 {
  const bc = vnorm(vsub(c, b));
  const n = vnorm(vcross(vsub(b, a), bc));
  const m = vcross(n, bc);
  const A = ang * D2R;
  const T = dih * D2R;
  return vadd(c, vadd(vmul(bc, -len * Math.cos(A)), vadd(vmul(m, len * Math.sin(A) * Math.cos(T)), vmul(n, len * Math.sin(A) * Math.sin(T)))));
}

/* per-state internal coordinates, index = frame (R, TS1, I1, TS2, I2, TS3, I3, TS4, I4, TS5, P) */
const CC = [1.5, 1.43, 1.37, 1.42, 1.51, 1.51, 1.51, 1.44, 1.38, 1.42, 1.47];
const CO = [1.21, 1.25, 1.28, 1.25, 1.22, 1.22, 1.21, 1.25, 1.28, 1.25, 1.22];
const HA1 = [30, 15, 0, 352, 345, 5, 30, 15, 0, 0, 0];
/* second-ester orientation: dihedral C1a–C2a–C1c–O1c */
const EC = 180;
const ECL = 230;
const HA2 = [150, 165, 180, 196, 225, 245, 270, 270, 270, 270, 270];
const HANG = [109.5, 113, 120, 116, 109.5, 109.5, 109.5, 113, 120, 120, 120];
const D2 = [3.3, 3.3, 3.2, 2.2, 1.55, 1.54, 1.54, 1.53, 1.5, 1.42, 1.35];
const A2 = [100, 100, 100, 103, 109.5, 109.5, 109.5, 113, 120, 121, 123];
const T2 = [90, 90, 90, 95, 105, 125, 150, 165, 180, 180, 180];
const OB = [1.21, 1.21, 1.21, 1.27, 1.38, 1.4, 1.43, 1.44, 1.46, 1.95, 3.2];
const AO = [105, 105, 105, 107, 109.5, 109.5, 109.5, 109.5, 109.5, 102, 98];
const TO = [80, 80, 80, 80, 85, 88, 90, 90, 90, 90, 90];
const AR = [82.5, 82.5, 82.5, 100, 109.5, 109.5, 109.5, 109.5, 109.5, 113, 123];
const TR = [-160, -160, -160, -160, -155, -152, -150, -150, -150, -165, -180];
const AH = [82.5, 82.5, 82.5, 100, 109.5, 109.5, 109.5, 109.5, 109.5, 113, 118];
const TH = [-40, -40, -40, -40, -35, -32, -30, -30, -30, -15, 0];

export interface AldolSpec {
  ra: 'H' | 'Me' | 'OEt';
  /** substituent that stays on C2a (Ha1 slot): H, or a second ester for malonates */
  h1?: 'H' | 'CO2Et';
  /** proton shuttle: hydroxide (default) or an amine base drawn as NH3 / NH4+ (atom Ow is then the N) */
  base?: 'OH' | 'pip';
  /** put R_B in the slot of H1b and vice versa (used when R_A side carries a bulky group) */
  swapB?: boolean;
  rb: 'Me' | 'Ph';
  equation: string;
  titles: string[];
  texts: string[];
  orb: [string, string, string];
  labels: string[];
  E: number[];
}

export function aldolBody(S: AldolSpec): ReactionBody {
  const memo: Record<string, Vec3> = {};
  const raIds = S.ra === 'Me' ? ['Hma1', 'Hma2', 'Hma3'] : [];
  const rb = S.rb === 'Me' ? 'C2b' : 'Cp1';
  const h1 = S.h1 === 'CO2Et' ? 'C1c' : 'Ha1';
  const pip = S.base === 'pip';
  const F: Pos[] = [];
  let u3: Vec3 = [0, -1, 0];
  let u2: Vec3 = [0, -1, 0];
    for (let s = 0; s < 11; s++) {
    const p: Pos = {};
    p.C2a = [0, 0, 0];
    p.C1a = [-CC[s], 0, 0];
    p.O1a = vfrom(p.C1a, [Math.cos(124 * D2R), 0, Math.sin(124 * D2R)], CO[s]);
    const ra = fill1(p.C1a, p.C2a, p.O1a);
    if (S.ra === 'H') p.H1a = vfrom(p.C1a, ra, 1.1);
    else if (S.ra === 'Me') p.Cma = vfrom(p.C1a, ra, 1.5);
    else {
      p.Oa2 = vfrom(p.C1a, ra, 1.34);
      p.Cea1 = nerf(p.C2a, p.C1a, p.Oa2, 1.45, 116, 180);
      p.Cea2 = nerf(p.C1a, p.Oa2, p.Cea1, 1.52, 109.5, 180);
    }
    p[h1] = nerf(p.O1a, p.C1a, p.C2a, h1 === 'C1c' ? 1.49 : 1.09, HANG[s], HA1[s]);
    if (h1 === 'C1c') {
      /* conjugated (in plane) early; twisted out of the alkene plane in the crowded late frames */
      const ec = s >= 8 ? ECL : s === 7 ? (EC + ECL) / 2 : EC;
      p.O1c = nerf(p.C1a, p.C2a, p.C1c, 1.21, 124, ec);
      p.Oc2 = nerf(p.C1a, p.C2a, p.C1c, 1.34, 116, ec + 180);
      p.Cec1 = nerf(p.C2a, p.C1c, p.Oc2, 1.45, 116, 180);
      p.Cec2 = nerf(p.C1c, p.Oc2, p.Cec1, 1.52, 109.5, 180);
    }
    if (s < 8) p.Ha2 = nerf(p.O1a, p.C1a, p.C2a, 1.09, HANG[s], HA2[s]);
    p.C1b = nerf(p.O1a, p.C1a, p.C2a, h1 === 'C1c' && s <= 2 ? 3.8 : D2[s], A2[s], h1 === 'C1c' && s <= 2 ? T2[s] + 20 : T2[s]);
    p.O1b = nerf(p.C1a, p.C2a, p.C1b, OB[s], AO[s], TO[s]);
    p[rb] = nerf(p.C1a, p.C2a, p.C1b, S.rb === 'Me' ? 1.5 : 1.48, S.swapB ? AH[s] : AR[s], S.swapB ? TH[s] : TR[s]);
    p.H1b = nerf(p.C1a, p.C2a, p.C1b, 1.1, S.swapB ? AR[s] : AH[s], S.swapB ? TR[s] : TH[s]);
    /* proton shuttle */
    if (s === 0) u3 = vnorm(vsub(nerf(p.O1a, p.C1a, p.C2a, 1.09, 109.5, 270), p.C2a));
    if (s <= 1) {
      const dCH = s === 0 ? 1.09 : 1.38;
      p.Ha3 = vfrom(p.C2a, u3, dCH);
      p.Ow = vfrom(p.C2a, u3, dCH + (s === 0 ? 1.95 : 1.28));
    } else if (s === 2) {
      p.Ow = vfrom(p.C2a, u3, 3.15);
      /* the new water H already tilts away from C2a, toward where the water moves next */
      p.Ha3 = vfrom(p.Ow, bent(vmul(u3, -1), [0, 0, -1], 40), 0.97);
    }
    if (s === 6) u2 = vnorm(vsub(p.Ha2, p.C2a));
    if (s === 7) {
      p.Ha2 = vfrom(p.C2a, u2, 1.38);
      p.Ow = vfrom(p.C2a, u2, 2.66);
    }
    if (s >= 8) {
      /* the water drifts away from C1b so that the leaving HO⁻ has room */
      p.Ow = vadd(vfrom(p.C2a, u2, 3.0), vmul(vnorm(vsub(p.C2a, p.C1b)), 1.0));
      p.Ha2 = vfrom(p.Ow, vnorm(vsub(p.C2a, p.Ow)), 0.97);
    }
    if (s >= 7) p.Ha3 = vfrom(p.Ow, bent(vnorm(vsub(p.C2a, p.Ow)), [0, -1, 0], 104.5), 0.97);
    F[s] = p;
  }
  /* water: below / outside the molecule while it protonates the alkoxide (frames 3-6), then toward Ha2 */
  {
    const T4 = vfrom(F[7].C2a, u2, 2.66);
    const dS2 = vnorm([0.1, -0.55, -0.83]);
    const d3 = vnorm(vadd(dS2, vmul(vnorm(vsub(T4, F[6].O1b)), 1.5)));
    [dS2, vnorm(vadd(dS2, d3)), d3].forEach((d, i) => {
      const p = F[4 + i];
      p.Ow = vfrom(p.O1b, d, [2.75, 2.5, 2.65][i]);
      p.Hw = vfrom(p.O1b, d, [1.78, 1.25, 0.98][i]);
      p.Ha3 = vfrom(p.Ow, bent(vmul(d, -1), vsub(p.Ow, p.C2a), 104.5), 0.97);
    });
    F[3].Ow = vadd(vlerp(F[2].Ow, F[4].Ow, 0.5), vmul(vnorm([0, -0.5, -0.8]), 2.5));
    F[3].Ha3 = vadd(F[3].Ow, vsub(F[2].Ha3, F[2].Ow));
  }
  /* Hw: on Ow until the O-protonation (frames 0-3), then on O1b */
  for (let s = 0; s < 4; s++) {
    const p = F[s];
    const t = s < 2 ? vsub(F[4].O1b, p.Ow) : ([-1, 0, -1] as Vec3);
    p.Hw = vfrom(p.Ow, bent(vnorm(vsub(p.Ha3, p.Ow)), t, 104.5), 0.97);
  }
  const hwRel = vsub(F[6].Hw, F[6].O1b);
  for (let s = 7; s < 11; s++) {
    const p = F[s];
    if (s >= 9) {
      /* the leaving HO⁻ tilts away from C2a */
      const uO = vnorm(vadd(vnorm(vsub(nerf(p.C1a, p.C2a, p.C1b, 1, AO[s], TO[s]), p.C1b)), vmul(vnorm(vsub(p.C1b, p.C2a)), 0.35)));
      p.O1b = vfrom(p.C1b, uO, OB[s]);
    }
    p.Hw = vadd(p.O1b, hwRel);
  }
  /* B should come from +y */
  if (F[2].C1b[1] < 0) F.forEach((p) => Object.keys(p).forEach((k) => (p[k] = [p[k][0], -p[k][1], p[k][2]])));
  /* hydrogens on R_A / R_B, phenyl ring */
  let prevMe: Vec3 | null = null;
  F.forEach((p, s) => {
    const heavy: [string, string][] = [['C1a', 'C2a'], ['C1a', 'O1a'], ['C1b', rb]];
    if (s < 10) heavy.push(['C1b', 'O1b']);
    if (s >= 4) heavy.push(['C2a', 'C1b']);
    if (S.ra === 'Me') {
      heavy.push(['C1a', 'Cma']);
      Object.assign(p, addH(p, heavy, { Cma: raIds }, memo));
    }
    if (S.ra === 'OEt') Object.assign(p, addH(p, [['Oa2', 'Cea1'], ['Cea1', 'Cea2']], { Cea1: ['He1', 'He2'], Cea2: ['He3', 'He4', 'He5'] }, memo));
    if (h1 === 'C1c') Object.assign(p, addH(p, [['Oc2', 'Cec1'], ['Cec1', 'Cec2']], { Cec1: ['Hc1', 'Hc2'], Cec2: ['Hc3', 'Hc4', 'Hc5'] }, memo));
    if (pip) {
      /* NH3 (stands for piperidine): the two spectator H take the tetrahedral slots left by the two transferring
         N–H directions, assigned so that each moves as little as possible from frame to frame */
      const X = p.Ha3;
      const Y = s <= 5 ? p.Hw : p.Ha2;
      let [d1, d2] = fill2(p.Ow, X, Y);
      if (prevMe && vdot(d1, prevMe) < vdot(d2, prevMe)) [d1, d2] = [d2, d1];
      prevMe = d1;
      p.Cn2 = vfrom(p.Ow, d1, 1.02);
      p.Cn6 = vfrom(p.Ow, d2, 1.02);
    }
    if (S.rb === 'Me') Object.assign(p, addH(p, heavy, { C2b: ['Hb1', 'Hb2', 'Hb3'] }, memo));
    else {
      const u = vnorm(vsub(p.Cp1, p.C1b));
      const h = vsub(p.H1b, p.C1b);
      const v0 = vnorm(vsub(h, vmul(u, vdot(h, u))));
      /* with a cis ester on C2a (Knoevenagel) the phenyl also twists out of the alkene plane in the late frames */
      const tw = (h1 === 'C1c' ? (s >= 8 ? 50 : s === 7 ? 50 / 2 : 0) : 0) * D2R;
      const v = vadd(vmul(v0, Math.cos(tw)), vmul(vcross(u, v0), Math.sin(tw)));
      const c = vfrom(p.Cp1, u, 1.39);
      for (let k = 1; k <= 6; k++) {
        const a = (k - 1) * 60 * D2R;
        p['Cp' + k] = vadd(c, vadd(vmul(u, -1.39 * Math.cos(a)), vmul(v, 1.39 * Math.sin(a))));
        if (k > 1) p['Hp' + k] = vfrom(p['Cp' + k], vsub(p['Cp' + k], c), 1.08);
      }
    }
  });
  /* orbital directions (after the mirror) */
  const nA = vnorm(vcross(vsub(F[2].C1a, F[2].C2a), vsub(F[2][h1], F[2].C2a)));
  const up = vdot(nA, vsub(F[2].C1b, F[2].C2a)) > 0 ? nA : vmul(nA, -1);
  let nB = vnorm(vcross(vsub(F[3].O1b, F[3].C1b), vsub(F[3].H1b, F[3].C1b)));
  if (vdot(nB, vsub(F[3].C2a, F[3].C1b)) < 0) nB = vmul(nB, -1);
  let pN = vnorm(vcross(vsub(F[8].C1a, F[8].C2a), vsub(F[8].C1b, F[8].C2a)));
  if (vdot(pN, vsub(F[8].O1b, F[8].C1b)) > 0) pN = vmul(pN, -1);
  const dn = (v: Vec3): Vec3 => vmul(v, -1);

  const atoms: AtomDef[] = [
    { id: 'C1a', el: 'C' }, { id: 'O1a', el: 'O' }, { id: 'C2a', el: 'C' }, { id: 'Ha2', el: 'H' }, { id: 'Ha3', el: 'H' },
    ...(h1 === 'Ha1' ? [{ id: 'Ha1', el: 'H' }] : [...['C1c', 'O1c', 'Oc2', 'Cec1', 'Cec2'].map((id) => ({ id, el: id[0] === 'O' ? 'O' : 'C' })), ...['Hc1', 'Hc2', 'Hc3', 'Hc4', 'Hc5'].map((id) => ({ id, el: 'H' }))]),
    ...(S.ra === 'H'
      ? [{ id: 'H1a', el: 'H' }]
      : S.ra === 'Me'
        ? [{ id: 'Cma', el: 'C' }, ...raIds.map((id) => ({ id, el: 'H' }))]
        : [...['Oa2', 'Cea1', 'Cea2'].map((id) => ({ id, el: id[0] === 'O' ? 'O' : 'C' })), ...['He1', 'He2', 'He3', 'He4', 'He5'].map((id) => ({ id, el: 'H' }))]),
    { id: 'C1b', el: 'C' }, { id: 'O1b', el: 'O' }, { id: 'H1b', el: 'H' },
    ...(S.rb === 'Me'
      ? [{ id: 'C2b', el: 'C' }, { id: 'Hb1', el: 'H' }, { id: 'Hb2', el: 'H' }, { id: 'Hb3', el: 'H' }]
      : [...[1, 2, 3, 4, 5, 6].map((k) => ({ id: 'Cp' + k, el: 'C' })), ...[2, 3, 4, 5, 6].map((k) => ({ id: 'Hp' + k, el: 'H' }))]),
    { id: 'Ow', el: pip ? 'N' : 'O' }, { id: 'Hw', el: 'H' },
    ...(pip ? ['Cn2', 'Cn6'].map((id) => ({ id, el: 'H' })) : []),
  ];
  const bonds: BondDef[] = [
    { a: 'C1a', b: 'O1a', o: 2 }, { a: 'C1a', b: 'C2a', o: 1 }, { a: 'C2a', b: h1, o: 1 }, { a: 'C2a', b: 'Ha2', o: 1 }, { a: 'C2a', b: 'Ha3', o: 1 },
    ...(h1 === 'C1c'
      ? [{ a: 'C1c', b: 'O1c', o: 2 }, { a: 'C1c', b: 'Oc2', o: 1 }, { a: 'Oc2', b: 'Cec1', o: 1 }, { a: 'Cec1', b: 'Cec2', o: 1 }, { a: 'Cec1', b: 'Hc1', o: 1 }, { a: 'Cec1', b: 'Hc2', o: 1 }, ...['Hc3', 'Hc4', 'Hc5'].map((h) => ({ a: 'Cec2', b: h, o: 1 }))]
      : []),
    ...(S.ra === 'H'
      ? [{ a: 'C1a', b: 'H1a', o: 1 }]
      : S.ra === 'Me'
        ? [{ a: 'C1a', b: 'Cma', o: 1 }, ...raIds.map((h) => ({ a: 'Cma', b: h, o: 1 }))]
        : [{ a: 'C1a', b: 'Oa2', o: 1 }, { a: 'Oa2', b: 'Cea1', o: 1 }, { a: 'Cea1', b: 'Cea2', o: 1 }, { a: 'Cea1', b: 'He1', o: 1 }, { a: 'Cea1', b: 'He2', o: 1 }, ...['He3', 'He4', 'He5'].map((h) => ({ a: 'Cea2', b: h, o: 1 }))]),
    { a: 'C1b', b: 'O1b', o: 2 }, { a: 'C1b', b: 'H1b', o: 1 }, { a: 'C1b', b: rb, o: 1 }, { a: 'C2a', b: 'C1b', o: 0 },
    ...(S.rb === 'Me'
      ? ['Hb1', 'Hb2', 'Hb3'].map((h) => ({ a: 'C2b', b: h, o: 1 }))
      : [
          { a: 'Cp1', b: 'Cp2', o: 2, ref: '@ring' }, { a: 'Cp2', b: 'Cp3', o: 1 }, { a: 'Cp3', b: 'Cp4', o: 2, ref: '@ring' }, { a: 'Cp4', b: 'Cp5', o: 1 }, { a: 'Cp5', b: 'Cp6', o: 2, ref: '@ring' }, { a: 'Cp6', b: 'Cp1', o: 1 },
          ...[2, 3, 4, 5, 6].map((k) => ({ a: 'Cp' + k, b: 'Hp' + k, o: 1 })),
        ]),
    { a: 'Ow', b: 'Hw', o: 1 }, { a: 'Ow', b: 'Ha3', o: 0 }, { a: 'O1b', b: 'Hw', o: 0 }, { a: 'Ow', b: 'Ha2', o: 0 },
    ...(pip
      ? [
          { a: 'Ow', b: 'Cn2', o: 1 }, { a: 'Ow', b: 'Cn6', o: 1 },
        ]
      : []),
  ];
  const lps = [
    { id: 'a1', atom: 'O1a', away: 'C1a', ang: 60, az: 0, ref: 'C2a' }, { id: 'a2', atom: 'O1a', away: 'C1a', ang: 60, az: 180, ref: 'C2a' },
    { id: 'a3', atom: 'O1a', away: 'C1a', ang: 90, az: 90, ref: 'C2a', on: 0 },
    { id: 'b1', atom: 'O1b', away: 'C1b', ang: 60, az: 0, ref: 'H1b' }, { id: 'b2', atom: 'O1b', away: 'C1b', ang: 60, az: 180, ref: 'H1b' },
    { id: 'b3', atom: 'O1b', away: 'C1b', ang: 90, az: 90, ref: 'H1b', on: 0 },
    ...(pip
      ? [{ id: 'w1', atom: 'Ow', opp: ['Hw', 'Cn2', 'Cn6'] }]
      : [{ id: 'w1', atom: 'Ow', away: 'Hw', ang: 70.5, az: 0, ref: 'Ha3' }, { id: 'w2', atom: 'Ow', away: 'Hw', ang: 70.5, az: 120, ref: 'Ha3' }, { id: 'w3', atom: 'Ow', away: 'Hw', ang: 70.5, az: 240, ref: 'Ha3' }]),
    ...(S.ra === 'OEt' ? [{ id: 'e1', atom: 'Oa2', tet: ['C1a', 'Cea1'], k: 0 }, { id: 'e2', atom: 'Oa2', tet: ['C1a', 'Cea1'], k: 1 }] : []),
    ...(h1 === 'C1c'
      ? [
          { id: 'c1', atom: 'O1c', away: 'C1c', ang: 60, az: 0, ref: 'Oc2' }, { id: 'c2', atom: 'O1c', away: 'C1c', ang: 60, az: 180, ref: 'Oc2' },
          { id: 'c3', atom: 'Oc2', tet: ['C1c', 'Cec1'], k: 0 }, { id: 'c4', atom: 'Oc2', tet: ['C1c', 'Cec1'], k: 1 },
        ]
      : []),
  ] as LpDef[];
  const cone = (from: string, ref: string, ids: [string, string, string]): Record<string, LpMode> => ({
    [ids[0]]: { away: from, ang: 70.5, az: 0, ref }, [ids[1]]: { away: from, ang: 70.5, az: 120, ref }, [ids[2]]: { away: from, ang: 70.5, az: 240, ref },
  });
  const tet = (a: string, b: string, ids: [string, string]): Record<string, LpMode> => ({ [ids[0]]: { tet: [a, b], k: 0 }, [ids[1]]: { tet: [a, b], k: 1 } });
  const pz2 = (at: string, d: Vec3, w: number, ph: 1 | -1, len = 0.8) => [{ at, dir: d, len, w, ph }, { at, dir: dn(d), len: len * 0.85, w: w * 0.9, ph: (-ph) as 1 | -1 }];
  const orbitals = [
    {
      /* σ(C2a–Ha3) lined up with π*(C1a=O1a) */
      id: 'deprot',
      lobes: [...pz2('C1a', up, 0.5, 1), ...pz2('O1a', up, 0.4, -1, 0.6), { between: ['C2a', 'Ha3'] as [string, string], w: 0.42, ph: -1 as const }],
      nodes: [{ between: ['C1a', 'O1a'] as [string, string], f: 0.45, r: 0.42 }],
    },
    {
      /* enolate HOMO (C2a large, O1a opposite phase) + π*(C1b=O1b) */
      id: 'add',
      lobes: [...pz2('C2a', up, 0.56, 1, 0.95), ...pz2('O1a', up, 0.38, -1, 0.55), ...pz2('C1b', nB, 0.5, 1, 0.85), ...pz2('O1b', nB, 0.4, -1, 0.6)],
      nodes: [{ between: ['C1b', 'O1b'] as [string, string], f: 0.45, r: 0.42 }],
    },
    {
      /* carbanion p orbital at C2a parallel to σ*(C1b–O1b) */
      id: 'e1cb',
      lobes: [
        ...pz2('C2a', pN, 0.55, 1, 0.9),
        { at: 'C1b', away: 'O1b', len: 0.85, w: 0.5, ph: 1 as const }, { at: 'C1b', toward: 'O1b', len: 0.45, w: 0.32, ph: -1 as const },
        { at: 'O1b', toward: 'C1b', len: 0.5, w: 0.36, ph: 1 as const }, { at: 'O1b', away: 'C1b', len: 0.7, w: 0.44, ph: -1 as const },
      ],
      nodes: [{ between: ['C1b', 'O1b'] as [string, string], f: 0.45, r: 0.45 }],
    },
  ];
  const arrows = [
    { id: 'd1', from: { lp: 'w1' }, to: { atom: 'Ha3' } },
    { id: 'd2', from: { bond: ['C2a', 'Ha3'] as [string, string] }, to: { bond: ['C1a', 'C2a'] as [string, string] }, bend: 0.45 },
    { id: 'd3', from: { bond: ['C1a', 'O1a'] as [string, string] }, to: { atom: 'O1a' }, bend: 0.45 },
    { id: 'e1', from: { lp: 'a3' }, to: { bond: ['C1a', 'O1a'] as [string, string] } },
    { id: 'e2', from: { bond: ['C1a', 'C2a'] as [string, string] }, to: { bond: ['C2a', 'C1b'] as [string, string] }, bend: 0.45 },
    { id: 'e3', from: { bond: ['C1b', 'O1b'] as [string, string] }, to: { atom: 'O1b' }, bend: 0.45 },
    { id: 'f1', from: { lp: 'b3' }, to: { atom: 'Hw' } },
    { id: 'f2', from: { bond: ['Ow', 'Hw'] as [string, string] }, to: { atom: 'Ow' }, bend: 0.45 },
    { id: 'g1', from: { lp: 'w1' }, to: { atom: 'Ha2' } },
    { id: 'g2', from: { bond: ['C2a', 'Ha2'] as [string, string] }, to: { bond: ['C1a', 'C2a'] as [string, string] }, bend: 0.45 },
    { id: 'g3', from: { bond: ['C1a', 'O1a'] as [string, string] }, to: { atom: 'O1a' }, bend: 0.45 },
    { id: 'h1', from: { lp: 'a3' }, to: { bond: ['C1a', 'O1a'] as [string, string] } },
    { id: 'h2', from: { bond: ['C1a', 'C2a'] as [string, string] }, to: { bond: ['C2a', 'C1b'] as [string, string] }, bend: 0.45 },
    { id: 'h3', from: { bond: ['C1b', 'O1b'] as [string, string] }, to: { atom: 'O1b' }, bend: 0.45 },
  ];
  const T = S.titles;
  const X = S.texts;
  const keyframes: Keyframe[] = [
    { title: T[0], pos: F[0], q: { Ow: '−' }, arrows: ['d1', 'd2', 'd3'], orbs: ['deprot'], ep: 0, text: X[0], orb: S.orb[0] },
    { title: T[1], ts: true, pos: F[1], bonds: { 'C2a-Ha3': 0.5, 'Ow-Ha3': 0.5, 'C1a-C2a': 1.5, 'C1a-O1a': 1.5 }, lp: { w1: 0.5, a3: 0.5 }, q: { Ow: 'δ−', O1a: 'δ−' }, arrows: ['d1', 'd2', 'd3'], orbs: ['deprot'], ep: 0.1, text: X[1] },
    { title: T[2], pos: F[2], bonds: { 'C2a-Ha3': 0, 'Ow-Ha3': 1, 'C1a-C2a': 2, 'C1a-O1a': 1 }, lp: { w1: 0, a3: 1 }, lpSpec: tet('Hw', 'Ha3', ['w2', 'w3']), q: { O1a: '−' }, arrows: ['e1', 'e2', 'e3'], orbs: ['add'], ep: 0.2, text: X[2], orb: S.orb[1] },
    { title: T[3], ts: true, pos: F[3], bonds: { 'C2a-C1b': 0.5, 'C1a-C2a': 1.5, 'C1a-O1a': 1.5, 'C1b-O1b': 1.5 }, lp: { a3: 0.5, b3: 0.5 }, q: { O1a: 'δ−', O1b: 'δ−' }, arrows: ['e1', 'e2', 'e3'], orbs: ['add'], ep: 0.3, text: X[3] },
    { title: T[4], pos: F[4], bonds: { 'C2a-C1b': 1, 'C1a-C2a': 1, 'C1a-O1a': 2, 'C1b-O1b': 1 }, lp: { a3: 0, b3: 1 }, lpSpec: { b1: { away: 'C1b', ang: 70.5, az: 120, ref: 'Hw' }, b2: { away: 'C1b', ang: 70.5, az: 240, ref: 'Hw' }, b3: { away: 'C1b', ang: 70.5, az: 0, ref: 'Hw' } }, q: { O1b: '−' }, arrows: ['f1', 'f2'], ep: 0.4, text: X[4] },
    { title: T[5], ts: true, pos: F[5], bonds: { 'O1b-Hw': 0.5, 'Ow-Hw': 0.5 }, lp: { b3: 0.5, w1: 0.5 }, lpSpec: cone('Ha3', 'Ha2', ['w1', 'w2', 'w3']), q: { O1b: 'δ−', Ow: 'δ−' }, arrows: ['f1', 'f2'], ep: 0.5, text: X[5] },
    { title: T[6], pos: F[6], bonds: { 'O1b-Hw': 1, 'Ow-Hw': 0 }, lp: { b3: 0, w1: 1 }, lpSpec: tet('C1b', 'Hw', ['b1', 'b2']), q: { Ow: '−' }, arrows: ['g1', 'g2', 'g3'], ep: 0.6, text: X[6] },
    { title: T[7], ts: true, pos: F[7], bonds: { 'C2a-Ha2': 0.5, 'Ow-Ha2': 0.5, 'C1a-C2a': 1.5, 'C1a-O1a': 1.5 }, lp: { w1: 0.5, a3: 0.5 }, q: { Ow: 'δ−', O1a: 'δ−' }, arrows: ['g1', 'g2', 'g3'], ep: 0.7, text: X[7] },
    { title: T[8], pos: F[8], bonds: { 'C2a-Ha2': 0, 'Ow-Ha2': 1, 'C1a-C2a': 2, 'C1a-O1a': 1 }, lp: { w1: 0, a3: 1 }, lpSpec: tet('Ha3', 'Ha2', ['w2', 'w3']), q: { O1a: '−' }, arrows: ['h1', 'h2', 'h3'], orbs: ['e1cb'], ep: 0.8, text: X[8], orb: S.orb[2] },
    { title: T[9], ts: true, pos: F[9], bonds: { 'C1b-O1b': 0.5, 'C2a-C1b': 1.5, 'C1a-C2a': 1.5, 'C1a-O1a': 1.5 }, lp: { a3: 0.5, b3: 0.5 }, lpSpec: cone('Hw', 'C1b', ['b3', 'b1', 'b2']), q: { O1a: 'δ−', O1b: 'δ−' }, arrows: ['h1', 'h2', 'h3'], orbs: ['e1cb'], ep: 0.9, text: X[9] },
    { title: T[10], pos: F[10], bonds: { 'C1b-O1b': 0, 'C2a-C1b': 2, 'C1a-C2a': 1, 'C1a-O1a': 2 }, lp: { a3: 0, b3: 1 }, q: { O1b: '−' }, ep: 1, text: X[10] },
  ];
  if (pip) {
    const Q: Record<string, string>[] = [
      {}, { Ow: 'δ+', O1a: 'δ−' }, { Ow: '+', O1a: '−' }, { Ow: '+', O1a: 'δ−', O1b: 'δ−' }, { Ow: '+', O1b: '−' }, { Ow: 'δ+', O1b: 'δ−' },
      {}, { Ow: 'δ+', O1a: 'δ−' }, { Ow: '+', O1a: '−' }, { Ow: '+', O1a: 'δ−', O1b: 'δ−' }, { Ow: '+', O1b: '−' },
    ];
    keyframes.forEach((k, i) => {
      k.q = Q[i];
      if (k.lpSpec) {
        delete k.lpSpec.w2;
        delete k.lpSpec.w3;
        if (k.lpSpec.w1) k.lpSpec.w1 = { opp: ['Ha3', 'Cn2', 'Cn6'] };
        if (!Object.keys(k.lpSpec).length) delete k.lpSpec;
      }
    });
  }
  const ids = ['R', 'TS1', 'I1', 'TS2', 'I2', 'TS3', 'I3', 'TS4', 'I4', 'TS5', 'P'];
  return {
    equation: S.equation,
    netCharge: pip ? 0 : -1,
    atoms,
    bonds,
    lps,
    orbitals,
    arrows,
    keyframes,
    profile: { points: ids.map((id, i) => ({ id, x: i / 10, E: S.E[i], type: (i === 0 ? 'R' : i === 10 ? 'P' : i % 2 ? 'TS' : 'I') as 'R' | 'TS' | 'I' | 'P', label: S.labels[i] })) },
    ...(S.rb === 'Ph' ? { centers: { ring: ['Cp1', 'Cp2', 'Cp3', 'Cp4', 'Cp5', 'Cp6'] } } : {}),
  } as ReactionBody;
}

const rx: Reaction = {
  id: 'aldol',
  module: 'carbonyl',
  ...aldolBody({
    ra: 'H',
    rb: 'Me',
    equation: '2 CH₃CHO →（NaOH，H₂O）CH₃CH(OH)CH₂CHO（3-羟基丁醛）→（加热，−H₂O）(E)-CH₃CH=CHCHO（巴豆醛）；Na⁺ 未画出，HO⁻ 为催化量',
    titles: [
      '2 CH₃CHO + HO⁻', '过渡态 TS1‡（α-去质子化）', '烯醇负离子 + H₂O', '过渡态 TS2‡（C–C 键形成）', '烷氧负离子', '过渡态 TS3‡（O-质子化）',
      '3-羟基丁醛（羟醛加成产物）+ HO⁻', '过渡态 TS4‡（再次 α-去质子化）', '烯醇负离子（E1cB 中间体）', '过渡态 TS5‡（HO⁻ 离去）', '(E)-巴豆醛 + H₂O + HO⁻',
    ],
    texts: [
      '乙醛的 α-H 有酸性（pKa ≈ 17），因为生成的负电荷可以离域到羰基氧上。HO⁻（H₂O 的 pKa ≈ 15.7）只能把很小一部分乙醛转成烯醇负离子，平衡偏向反应物。',
      '被夺取的 C–H 与 C=O 的 π 体系平行（垂直于羰基平面）。',
      '烯醇负离子是共振杂化体：负电荷分布在 C2 和 O 上，C2 是亲核位点。另一分子乙醛（亲电试剂）从烯醇负离子平面的上方接近。',
      '烯醇负离子的 C2 以 Bürgi–Dunitz 角（约 107°）进攻另一分子乙醛的羰基碳，C=O 的 π 电子移到氧上。',
      '新的 C–C 键已形成，得到烷氧负离子；新生成的手性中心为外消旋（两面进攻机会均等）。',
      '烷氧负离子从水中夺取质子，同时再生 HO⁻（催化剂）。',
      '3-羟基丁醛（β-羟基醛，aldol）。到这里为止的各步都可逆；低温、稀碱条件下可以停在这一步（羟醛加成）。',
      '加热时，HO⁻ 再夺取羰基与羟基之间的 α-H；同样要求该 C–H 与 C=O 的 π 体系平行。',
      '烯醇负离子中间体（共轭碱）。β-位的 C–OH 键现在与 C2 的 p 轨道平行，可以消除。这是 E1cB 机理：先去质子成碳负离子，再失去离去基团。',
      'HO⁻ 本身是差的离去基团，但离去时形成的 C=C 与 C=O 共轭，产物稳定，所以这一步可以进行；一般认为它是脱水阶段的决速步（待核实）。',
      '得到 α,β-不饱和醛 (E)-巴豆醛：反式更稳定（CH₃ 与 CHO 不在同侧），且共轭 C=C–C=O 体系使缩合不可逆地被拉向产物。总反应：2 CH₃CHO → CH₃CH=CHCHO + H₂O。',
    ],
    orb: [
      'α-C–H 的 σ 轨道与 C=O 的 π* 平行时（定性示意）可以向 π* 离域，去质子后碳负离子立即与 C=O 共轭，所以 α-H 有酸性。',
      '烯醇负离子的 HOMO（C2 上系数最大，与 O 反相）与醛的 C=O π*（碳上系数大）同相重叠：亲核碳对亲电碳（定性示意）。',
      'C2 上的碳负离子 p 轨道与 C–OH 键的 σ* 平行，同相重叠（定性示意）：电子推出 HO⁻，同时形成新的 π 键（E1cB）。',
    ],
    labels: ['2 CH₃CHO + HO⁻', 'TS1‡', '烯醇负离子', 'TS2‡', '烷氧负离子', 'TS3‡', '3-羟基丁醛', 'TS4‡', '烯醇负离子', 'TS5‡', '(E)-巴豆醛'],
    E: [0.4, 0.64, 0.58, 0.76, 0.42, 0.48, 0.34, 0.6, 0.52, 0.8, 0.22],
  }),
  view: { target: [0.3, -0.6, -1.2], dir: [0.3, 0.68, -0.67], dist: 16 },
  caveats: ['只画一个 HO⁻ 作为质子穿梭体（实际为水溶液）；Na⁺ 未画出。', '各步能量高低为定性示意；哪一步是决速步与浓度、温度有关（待核实）。'],
  factors: [
    {
      id: 'temp', label: '温度（Temperature）', def: 1,
      options: [
        { label: '低温、稀碱：停在羟醛加成', dE: { I2: -0.04, I3: -0.06, TS4: 0.12, I4: 0.08, TS5: 0.14 }, text: '低温时脱水很慢，主要得到 3-羟基丁醛（加成是可逆的，2 分子 → 1 分子，熵不利，低温有利于加成）。' },
        { label: '加热：缩合（E1cB 脱水）', text: '加热时 E1cB 脱水进行，生成共轭的 (E)-巴豆醛，并放出 H₂O；这一步把整个平衡拉向产物。', jump: 'e1cb' },
      ],
    },
    {
      id: 'cat', label: '催化方式（Catalysis）', def: 0,
      options: [
        { label: '碱催化（HO⁻，本例）', text: '经烯醇负离子；脱水为 E1cB。' },
        { label: '酸催化（H₃O⁺）', dE: { TS1: 0.06, I1: 0.08 }, text: '酸催化时亲核试剂是中性的烯醇，亲电试剂是质子化的羰基；脱水经质子化的 –OH₂⁺ 离去（E1 / E2 类型），产物同样是 (E)-烯醛。本页只画碱催化路径。' },
      ],
    },
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '乙醛（醛）', text: '醛的羰基位阻小、亲电性强，羟醛加成的平衡有利。' },
        { label: '丙酮（酮）', dE: { TS2: 0.08, I2: 0.12, TS3: 0.1, I3: 0.12 }, text: '酮的羰基亲电性弱、位阻大，加成平衡不利（丙酮的二聚体在平衡中只占很少，需用 Soxhlet 方法不断移出）。交叉羟醛（醛 + 酮）见 Claisen–Schmidt。', jump: 'claisen-schmidt' },
      ],
    },
  ],
};
export default rx;
