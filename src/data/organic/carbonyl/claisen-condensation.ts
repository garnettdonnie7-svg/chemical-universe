import type { AtomDef, BondDef, Keyframe, LpDef, LpMode, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill1, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, addH, relax } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Shared builder for the Claisen ester condensation (C06) and the Dieckmann condensation (C07).
 * A = ester EtO–C1a(=O1a)–C2a (enolised), B = ester C2b–C1b(=O1b)–OyEt (acylated); base EtO⁻ = Ow(Cw1,Cw2).
 * Frames: R, TS1 (α-deprotonation), I1 (ester enolate + EtOH), TS2 (C–C bond), I2 (tetrahedral alkoxide),
 * TS3 (loss of EtO⁻), I3 (β-keto ester + EtO⁻), TS4 (deprotonation of the doubly activated CH), P (stabilised enolate).
 * Geometry from internal coordinates (NeRF), same conventions as aldol.ts: C2a substituents are given as dihedrals
 * O1a–C1a–C2a–X, C1b substituents as dihedrals C1a–C2a–C1b–X. For the Dieckmann variant (ring = true) B's C2b is the
 * C5 of the adipate chain and C2a carries C3 in the Ha1 slot; C3/C4 are placed by a small relaxation each frame.
 */
function nerf(a: Vec3, b: Vec3, c: Vec3, len: number, ang: number, dih: number): Vec3 {
  const bc = vnorm(vsub(c, b));
  const n = vnorm(vcross(vsub(b, a), bc));
  const m = vcross(n, bc);
  const A = ang * D2R;
  const T = dih * D2R;
  return vadd(c, vadd(vmul(bc, -len * Math.cos(A)), vadd(vmul(m, len * Math.sin(A) * Math.cos(T)), vmul(n, len * Math.sin(A) * Math.sin(T)))));
}
const N = 9;
const CC = [1.51, 1.44, 1.39, 1.43, 1.52, 1.52, 1.52, 1.47, 1.45];
const CO = [1.21, 1.24, 1.27, 1.24, 1.21, 1.21, 1.21, 1.22, 1.23];
const HA1 = [30, 15, 0, 352, 345, 5, 30, 15, 0];
const HA2 = [150, 165, 180, 196, 225, 245, 270, 270, 270];
const HANG = [109.5, 113, 120, 116, 109.5, 109.5, 109.5, 113, 120];
const D2 = [3.3, 3.3, 3.2, 2.2, 1.56, 1.53, 1.52, 1.47, 1.4];
const A2 = [100, 100, 100, 103, 109.5, 109.5, 109.5, 113, 121];
const T2 = [90, 90, 90, 95, 105, 125, 150, 165, 180];
const OB = [1.21, 1.21, 1.21, 1.27, 1.38, 1.3, 1.22, 1.24, 1.28];
const AO = [105, 105, 105, 107, 109.5, 115, 121, 121, 121];
const TO = [-40, -40, -40, -40, -35, -25, -10, -5, 0];
const AR = [82.5, 82.5, 82.5, 100, 109.5, 112, 118, 118, 119];
const TR = [-160, -160, -160, -160, -155, -170, 170, 175, 180];
const LY = [1.34, 1.34, 1.34, 1.38, 1.45, 1.95];
const AY = [82.5, 82.5, 82.5, 100, 109.5, 105];
const TY = [80, 80, 80, 80, 85, 85];

export interface ClaisenSpec {
  ring: boolean;
  equation: string;
  titles: string[];
  texts: string[];
  orb: [string, string, string];
  labels: string[];
  E: number[];
}

export function claisenBody(S: ClaisenSpec): ReactionBody {
  const ring = S.ring;
  const rb = ring ? 'C5' : 'C2b';
  const F: Pos[] = [];
  let u3: Vec3 = [0, -1, 0];
  let u2: Vec3 = [0, -1, 0];
  for (let s = 0; s < N; s++) {
    const p: Pos = {};
    p.C2a = [0, 0, 0];
    p.C1a = [-CC[s], 0, 0];
    p.O1a = vfrom(p.C1a, [Math.cos(125 * D2R), 0, Math.sin(125 * D2R)], CO[s]);
    p.Oa2 = vfrom(p.C1a, fill1(p.C1a, p.C2a, p.O1a), 1.34);
    p.Cea1 = nerf(p.C2a, p.C1a, p.Oa2, 1.45, 116, 180);
    p.Cea2 = nerf(p.C1a, p.Oa2, p.Cea1, 1.52, 109, 180);
    p[ring ? 'C3' : 'Ha1'] = nerf(p.O1a, p.C1a, p.C2a, ring ? 1.53 : 1.09, HANG[s], HA1[s]);
    if (s < 7) p.Ha2 = nerf(p.O1a, p.C1a, p.C2a, 1.09, HANG[s], HA2[s]);
    /* ring: the four-bond tether keeps the chain end closer than in the intermolecular case */
    p.C1b = nerf(p.O1a, p.C1a, p.C2a, ring && s <= 2 ? [3.05, 2.95, 2.6][s] : D2[s], A2[s], T2[s]);
    p.O1b = nerf(p.C1a, p.C2a, p.C1b, OB[s], AO[s], TO[s]);
    p[rb] = nerf(p.C1a, p.C2a, p.C1b, 1.51, AR[s], TR[s]);
    if (s < 6) p.Oy = nerf(p.C1a, p.C2a, p.C1b, LY[s], AY[s], TY[s]);
    /* base EtO⁻ → EtOH */
    if (s === 0) u3 = vnorm(vsub(nerf(p.O1a, p.C1a, p.C2a, 1.09, 109.5, 270), p.C2a));
    if (s <= 1) {
      const dCH = s === 0 ? 1.09 : 1.38;
      p.Ha3 = vfrom(p.C2a, u3, dCH);
      p.Ow = vfrom(p.C2a, u3, dCH + (s === 0 ? 1.95 : 1.28));
    } else {
      /* the EtOH formed drifts toward the A side, out of the way of the second proton transfer */
      p.Ow = vadd(vfrom(p.C2a, u3, 3.15), vmul([1, 0.3, 1], s === 2 ? 0 : 2.5));
      p.Ha3 = vfrom(p.Ow, vmul(u3, -1), 0.97);
    }
    p.Cw1 = vfrom(p.Ow, bent(vmul(u3, -1), [1, 0, 0], 112), 1.42);
    p.Cw2 = nerf(p.C2a, p.Ow, p.Cw1, 1.52, 109.5, 180);
    if (s === 6) u2 = vnorm(vsub(p.Ha2, p.C2a));
    F[s] = p;
  }
  /* released EtO⁻ (Oy): from C1b toward the doubly activated C–H (Ha2) */
  {
    const T4 = vfrom(F[7].C2a, u2, 1.38 + 1.3);
    const dY = vnorm(vsub(F[5].Oy, F[5].C1b));
    F[6].Oy = vlerp(vfrom(F[6].C1b, dY, 2.9), T4, 0.35);
    F[7].Oy = T4;
    F[7].Ha2 = vfrom(F[7].C2a, u2, 1.38);
    F[8].Oy = vfrom(F[8].C2a, u2, 3.05);
    F[8].Ha2 = vfrom(F[8].Oy, vmul(u2, -1), 0.97);
    for (let s = 0; s < N; s++) {
      const p = F[s];
      if (s < 6) {
        p.Cy1 = nerf(p.O1b, p.C1b, p.Oy, 1.45, 116, s < 4 ? 0 : 20);
        p.Cy2 = nerf(p.C1b, p.Oy, p.Cy1, 1.52, 109.5, 180);
      } else {
        /* the free ethoxide turns as a rigid body so that its ethyl points away from C2a */
        const a = vnorm(vsub(F[5].Cy1, F[5].Oy));
        const tgt = bent(vnorm(vsub(p.C2a, p.Oy)), vsub(p.Oy, p.C1b), 125);
        const b = s === 6 ? vnorm(vadd(a, tgt)) : tgt;
        const ax = vcross(a, b);
        const sn = Math.hypot(...ax);
        const cs = vdot(a, b);
        const rotv = (v: Vec3): Vec3 => {
          if (sn < 1e-6) return v;
          const k = vmul(ax, 1 / sn);
          return vadd(vadd(vmul(v, cs), vmul(vcross(k, v), sn)), vmul(k, vdot(k, v) * (1 - cs)));
        };
        p.Cy1 = vadd(p.Oy, rotv(vsub(F[5].Cy1, F[5].Oy)));
        p.Cy2 = vadd(p.Oy, rotv(vsub(F[5].Cy2, F[5].Oy)));
      }
    }
  }
  /* Dieckmann tether C2a–C3–C4–C5–C1b: C3, C4, C5 relaxed with every other atom fixed */
  if (ring)
    F.forEach((p, s) => {
      const seed = { ...p, C4: vadd(vlerp(p.C3, p.C5, 0.5), vmul(vnorm(vsub(vlerp(p.C3, p.C5, 0.5), p.C2a)), 0.8)) };
      const free = ['C3', 'C4', 'C5'];
      const fixed = Object.keys(seed).filter((k) => !free.includes(k));
      const b: DistC[] = [
        ['C2a', 'C3', 1.53], ['C3', 'C4', 1.53], ['C4', 'C5', 1.53], ['C5', 'C1b', 1.51],
        ['C2a', 'C1a', CC[s]], ['C2a', 'Ha2', 1.09], ['C1b', 'O1b', OB[s]],
        ...(s < 7 ? ([['C2a', 'Ha2', 1.09]] as DistC[]) : []), ...(s <= 1 ? ([['C2a', 'Ha3', 1.09]] as DistC[]) : []), ...(s < 6 ? ([['C1b', 'Oy', LY[s]]] as DistC[]) : []),
        ...(s >= 4 ? ([['C2a', 'C1b', D2[s]]] as DistC[]) : []),
      ];
      const sp2b = s <= 3 || s >= 6;
      const r = relax(seed, b, { fixed, iters: 1500, rep: 2.4, ring: s >= 4 ? ['C2a', 'C3', 'C4', 'C5', 'C1b'] : [], noAngle: s >= 4 ? ['C2a', 'C1b'] : s === 1 ? ['C4', 'C2a'] : ['C4'], ang: { C2a: HANG[s], C1b: sp2b ? 120 : 109.5 } });
      p.C3 = r.C3;
      p.C4 = r.C4;
      p.C5 = r.C5;
    });
  /* hydrogens */
  const memo: Record<string, Vec3> = {};
  const HS: Record<string, string[]> = { Cea1: ['He1', 'He2'], Cea2: ['He3', 'He4', 'He5'], Cy1: ['Hy1', 'Hy2'], Cy2: ['Hy3', 'Hy4', 'Hy5'], Cw1: ['Hw1', 'Hw2'], Cw2: ['Hw3', 'Hw4', 'Hw5'] };
  if (ring) Object.assign(HS, { C3: ['H3a', 'H3b'], C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'] });
  else HS.C2b = ['Hb1', 'Hb2', 'Hb3'];
  F.forEach((p, s) => {
    const hv: [string, string][] = [['C1a', 'Oa2'], ['Oa2', 'Cea1'], ['Cea1', 'Cea2'], ['C1a', 'C2a'], ['C1b', rb], ['Ow', 'Cw1'], ['Cw1', 'Cw2'], ['Oy', 'Cy1'], ['Cy1', 'Cy2'], ['C1b', 'O1b']];
    if (s < 6) hv.push(['C1b', 'Oy']);
    if (s >= 4) hv.push(['C2a', 'C1b']);
    if (ring) hv.push(['C2a', 'C3'], ['C3', 'C4'], ['C4', 'C5']);
    Object.assign(p, addH(p, hv, HS, memo));
  });

  const hIds = Object.values(HS).flat();
  const atoms: AtomDef[] = [
    ...['C1a', 'O1a', 'Oa2', 'Cea1', 'Cea2', 'C2a', 'C1b', 'O1b', 'Oy', 'Cy1', 'Cy2', 'Ow', 'Cw1', 'Cw2', ...(ring ? ['C3', 'C4', 'C5'] : ['C2b'])].map((id) => ({ id, el: id[0] === 'O' ? 'O' : 'C' })),
    ...[...(ring ? [] : ['Ha1']), 'Ha2', 'Ha3', ...hIds].map((id) => ({ id, el: 'H' })),
  ];
  const bonds: BondDef[] = [
    { a: 'C1a', b: 'O1a', o: 2 }, { a: 'C1a', b: 'Oa2', o: 1 }, { a: 'Oa2', b: 'Cea1', o: 1 }, { a: 'Cea1', b: 'Cea2', o: 1 }, { a: 'C1a', b: 'C2a', o: 1 },
    ...(ring ? [{ a: 'C2a', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }] : [{ a: 'C2a', b: 'Ha1', o: 1 }]),
    { a: 'C2a', b: 'Ha2', o: 1 }, { a: 'C2a', b: 'Ha3', o: 1 }, { a: 'C2a', b: 'C1b', o: 0 },
    { a: 'C1b', b: 'O1b', o: 2 }, { a: 'C1b', b: 'Oy', o: 1 }, { a: 'C1b', b: rb, o: 1 }, { a: 'Oy', b: 'Cy1', o: 1 }, { a: 'Cy1', b: 'Cy2', o: 1 },
    { a: 'Ow', b: 'Cw1', o: 1 }, { a: 'Cw1', b: 'Cw2', o: 1 }, { a: 'Ow', b: 'Ha3', o: 0 }, { a: 'Oy', b: 'Ha2', o: 0 },
    ...Object.entries(HS).flatMap(([c, hs]) => hs.map((h) => ({ a: c, b: h, o: 1 }))),
  ];
  const lps: LpDef[] = [
    { id: 'a1', atom: 'O1a', away: 'C1a', ang: 60, az: 0, ref: 'C2a' }, { id: 'a2', atom: 'O1a', away: 'C1a', ang: 60, az: 180, ref: 'C2a' },
    { id: 'a3', atom: 'O1a', away: 'C1a', ang: 90, az: 90, ref: 'C2a', on: 0 },
    { id: 'e1', atom: 'Oa2', tet: ['C1a', 'Cea1'], k: 0 }, { id: 'e2', atom: 'Oa2', tet: ['C1a', 'Cea1'], k: 1 },
    { id: 'b1', atom: 'O1b', away: 'C1b', ang: 60, az: 0, ref: rb }, { id: 'b2', atom: 'O1b', away: 'C1b', ang: 60, az: 180, ref: rb },
    { id: 'b3', atom: 'O1b', away: 'C1b', ang: 90, az: 90, ref: rb, on: 0 },
    { id: 'y1', atom: 'Oy', tet: ['C1b', 'Cy1'], k: 0 }, { id: 'y2', atom: 'Oy', tet: ['C1b', 'Cy1'], k: 1 }, { id: 'y3', atom: 'Oy', toward: 'C1b', on: 0 },
    { id: 'w1', atom: 'Ow', toward: 'Ha3' }, { id: 'w2', atom: 'Ow', away: 'Cw1', ang: 70.5, az: 120, ref: 'Ha3' }, { id: 'w3', atom: 'Ow', away: 'Cw1', ang: 70.5, az: 240, ref: 'Ha3' },
  ];
  const tet = (a: string, b: string, ids: [string, string]): Record<string, LpMode> => ({ [ids[0]]: { tet: [a, b], k: 0 }, [ids[1]]: { tet: [a, b], k: 1 } });
  const dn = (v: Vec3): Vec3 => vmul(v, -1);
  const nA = vnorm(vcross(vsub(F[2].C1a, F[2].C2a), vsub(F[2][ring ? 'C3' : 'Ha1'], F[2].C2a)));
  const up = vdot(nA, vsub(F[2].C1b, F[2].C2a)) > 0 ? nA : dn(nA);
  let nB = vnorm(vcross(vsub(F[3].O1b, F[3].C1b), vsub(F[3].Oy, F[3].C1b)));
  if (vdot(nB, vsub(F[3].C2a, F[3].C1b)) < 0) nB = dn(nB);
  const pz2 = (at: string, d: Vec3, w: number, ph: 1 | -1, len = 0.8) => [{ at, dir: d, len, w, ph }, { at, dir: dn(d), len: len * 0.85, w: w * 0.9, ph: (-ph) as 1 | -1 }];
  const orbitals = [
    { id: 'deprot', lobes: [...pz2('C1a', up, 0.5, 1), ...pz2('O1a', up, 0.4, -1, 0.6), { between: ['C2a', 'Ha3'] as [string, string], w: 0.42, ph: -1 as const }], nodes: [{ between: ['C1a', 'O1a'] as [string, string], f: 0.45, r: 0.42 }] },
    { id: 'add', lobes: [...pz2('C2a', up, 0.56, 1, 0.95), ...pz2('O1a', up, 0.38, -1, 0.55), ...pz2('C1b', nB, 0.5, 1, 0.85), ...pz2('O1b', nB, 0.4, -1, 0.6)], nodes: [{ between: ['C1b', 'O1b'] as [string, string], f: 0.45, r: 0.42 }] },
    {
      id: 'collapse',
      lobes: [
        { at: 'O1b', toward: 'C1b', len: 0.6, w: 0.42, ph: 1 as const },
        { at: 'C1b', away: 'Oy', len: 0.75, w: 0.46, ph: 1 as const }, { at: 'C1b', toward: 'Oy', len: 0.45, w: 0.32, ph: -1 as const },
        { at: 'Oy', toward: 'C1b', len: 0.5, w: 0.36, ph: 1 as const }, { at: 'Oy', away: 'C1b', len: 0.65, w: 0.42, ph: -1 as const },
      ],
      nodes: [{ between: ['C1b', 'Oy'] as [string, string], f: 0.45, r: 0.45 }],
    },
  ];
  const B2 = (a: string, b: string) => [a, b] as [string, string];
  const arrows = [
    { id: 'd1', from: { lp: 'w1' }, to: { atom: 'Ha3' } },
    { id: 'd2', from: { bond: B2('C2a', 'Ha3') }, to: { bond: B2('C1a', 'C2a') }, bend: 0.45 },
    { id: 'd3', from: { bond: B2('C1a', 'O1a') }, to: { atom: 'O1a' }, bend: 0.45 },
    { id: 'n1', from: { lp: 'a3' }, to: { bond: B2('C1a', 'O1a') } },
    { id: 'n2', from: { bond: B2('C1a', 'C2a') }, to: { bond: B2('C2a', 'C1b') }, bend: 0.45 },
    { id: 'n3', from: { bond: B2('C1b', 'O1b') }, to: { atom: 'O1b' }, bend: 0.45 },
    { id: 'k1', from: { lp: 'b3' }, to: { bond: B2('C1b', 'O1b') } },
    { id: 'k2', from: { bond: B2('C1b', 'Oy') }, to: { atom: 'Oy' }, bend: 0.45 },
    { id: 'g1', from: { lp: 'y3' }, to: { atom: 'Ha2' } },
    { id: 'g2', from: { bond: B2('C2a', 'Ha2') }, to: { bond: B2('C2a', 'C1b') }, bend: 0.45 },
    { id: 'g3', from: { bond: B2('C1b', 'O1b') }, to: { atom: 'O1b' }, bend: 0.45 },
  ];
  const T = S.titles;
  const X = S.texts;
  const keyframes: Keyframe[] = [
    { title: T[0], pos: F[0], q: { Ow: '−' }, arrows: ['d1', 'd2', 'd3'], orbs: ['deprot'], ep: 0, text: X[0], orb: S.orb[0] },
    { title: T[1], ts: true, pos: F[1], bonds: { 'C2a-Ha3': 0.5, 'Ow-Ha3': 0.5, 'C1a-C2a': 1.5, 'C1a-O1a': 1.5 }, lp: { w1: 0.5, a3: 0.5 }, q: { Ow: 'δ−', O1a: 'δ−' }, arrows: ['d1', 'd2', 'd3'], orbs: ['deprot'], ep: 0.125, text: X[1] },
    { title: T[2], pos: F[2], bonds: { 'C2a-Ha3': 0, 'Ow-Ha3': 1, 'C1a-C2a': 2, 'C1a-O1a': 1 }, lp: { w1: 0, a3: 1 }, lpSpec: { w2: { tet: ['Cw1', 'Ha3'], k: 0 }, w3: { tet: ['Cw1', 'Ha3'], k: 1 } }, q: { O1a: '−' }, arrows: ['n1', 'n2', 'n3'], orbs: ['add'], ep: 0.25, text: X[2], orb: S.orb[1] },
    { title: T[3], ts: true, pos: F[3], bonds: { 'C2a-C1b': 0.5, 'C1a-C2a': 1.5, 'C1a-O1a': 1.5, 'C1b-O1b': 1.5 }, lp: { a3: 0.5, b3: 0.5 }, q: { O1a: 'δ−', O1b: 'δ−' }, arrows: ['n1', 'n2', 'n3'], orbs: ['add'], ep: 0.375, text: X[3] },
    {
      title: T[4], pos: F[4], bonds: { 'C2a-C1b': 1, 'C1a-C2a': 1, 'C1a-O1a': 2, 'C1b-O1b': 1 }, lp: { a3: 0, b3: 1 },
      lpSpec: { b1: { away: 'C1b', ang: 70.5, az: 120, ref: 'Oy' }, b2: { away: 'C1b', ang: 70.5, az: 240, ref: 'Oy' }, b3: { away: 'C1b', ang: 70.5, az: 0, ref: 'Oy' } },
      q: { O1b: '−' }, arrows: ['k1', 'k2'], orbs: ['collapse'], ep: 0.5, text: X[4], orb: S.orb[2],
    },
    { title: T[5], ts: true, pos: F[5], bonds: { 'C1b-O1b': 1.5, 'C1b-Oy': 0.5 }, lp: { b3: 0.5, y3: 0.5 }, q: { O1b: 'δ−', Oy: 'δ−' }, arrows: ['k1', 'k2'], orbs: ['collapse'], ep: 0.625, text: X[5] },
    {
      title: T[6], pos: F[6], bonds: { 'C1b-O1b': 2, 'C1b-Oy': 0 }, lp: { b3: 0, y3: 1 },
      lpSpec: { b1: { away: 'C1b', ang: 60, az: 0, ref: rb }, b2: { away: 'C1b', ang: 60, az: 180, ref: rb }, y3: { toward: 'Ha2' }, y1: { away: 'Cy1', ang: 70.5, az: 120, ref: 'Ha2' }, y2: { away: 'Cy1', ang: 70.5, az: 240, ref: 'Ha2' } },
      q: { Oy: '−' }, arrows: ['g1', 'g2', 'g3'], ep: 0.75, text: X[6],
    },
    { title: T[7], ts: true, pos: F[7], bonds: { 'C2a-Ha2': 0.5, 'Oy-Ha2': 0.5, 'C2a-C1b': 1.5, 'C1b-O1b': 1.5 }, lp: { y3: 0.5, b3: 0.5 }, q: { Oy: 'δ−', O1b: 'δ−' }, arrows: ['g1', 'g2', 'g3'], ep: 0.875, text: X[7] },
    {
      title: T[8], pos: F[8], bonds: { 'C2a-Ha2': 0, 'Oy-Ha2': 1, 'C2a-C1b': 2, 'C1b-O1b': 1 }, lp: { y3: 0, b3: 1 },
      lpSpec: { ...tet('Cy1', 'Ha2', ['y1', 'y2']), b1: { away: 'C1b', ang: 60, az: 0, ref: rb }, b2: { away: 'C1b', ang: 60, az: 180, ref: rb } },
      q: { O1b: '−' }, ep: 1, text: X[8],
    },
  ];
  const ids = ['R', 'TS1', 'I1', 'TS2', 'I2', 'TS3', 'I3', 'TS4', 'P'];
  return {
    equation: S.equation,
    netCharge: -1,
    atoms,
    bonds,
    lps,
    orbitals,
    arrows,
    keyframes,
    profile: { points: ids.map((id, i) => ({ id, x: i / 8, E: S.E[i], type: (i === 0 ? 'R' : i === 8 ? 'P' : i % 2 ? 'TS' : 'I') as 'R' | 'TS' | 'I' | 'P', label: S.labels[i] })) },
  } as ReactionBody;
}

const rx: Reaction = {
  id: 'claisen-condensation',
  module: 'carbonyl',
  ...claisenBody({
    ring: false,
    equation: '2 CH₃CO₂Et + NaOEt → 乙酰乙酸乙酯的钠盐 + EtOH；H₃O⁺ 酸化后得到 CH₃COCH₂CO₂Et（Na⁺ 未画出）',
    titles: [
      '2 CH₃CO₂Et + EtO⁻', '过渡态 TS1‡（α-去质子化）', '酯烯醇负离子 + EtOH', '过渡态 TS2‡（进攻另一分子酯）', '四面体中间体（烷氧负离子）', '过渡态 TS3‡（EtO⁻ 离去）',
      '乙酰乙酸乙酯 + EtO⁻', '过渡态 TS4‡（夺取两个羰基之间的 H）', '乙酰乙酸乙酯烯醇负离子 + EtOH',
    ],
    texts: [
      '乙酸乙酯的 α-H 酸性很弱（pKa ≈ 25），EtO⁻（EtOH 的 pKa ≈ 16）只能生成极少量的酯烯醇负离子；碱用与酯相同的醇盐，避免酯交换生成混合产物。',
      '被夺取的 C–H 与酯 C=O 的 π 体系平行。',
      '酯烯醇负离子（亲核试剂）进攻另一分子乙酸乙酯的羰基碳（亲电试剂）。',
      '烯醇负离子的 α-C 以 Bürgi–Dunitz 角进攻酯羰基，C=O 的 π 电子移到氧上。',
      '四面体中间体：碳上连着一个好的离去基团 EtO⁻，所以与羟醛反应不同，这里不是质子化，而是 C=O 重新形成、EtO⁻ 离去（亲核酰基取代：加成–消除）。',
      '氧负离子的电子回推形成 C=O，C–OEt 键断开。',
      '得到 β-酮酸酯（乙酰乙酸乙酯）。到这一步为止的各步平衡都不利（整体吸能）。',
      '两个羰基之间的 CH₂ 酸性强得多（pKa ≈ 11），EtO⁻ 几乎完全把它去质子化。这一步强烈放能，把前面所有的平衡拉向产物，是 Claisen 缩合的驱动力。',
      '负电荷离域在两个羰基氧和中间碳上的稳定烯醇负离子。因此需要 1 当量（而不是催化量）的碱，最后用酸处理得到乙酰乙酸乙酯。α-位只有一个 H 的酯（如 2-甲基丙酸乙酯）不能形成这种稳定的盐，Claisen 缩合用 NaOEt 难以进行。',
    ],
    orb: [
      'α-C–H 的 σ 轨道与酯 C=O 的 π* 平行（定性示意）。酯中 OEt 的孤对电子已经与 C=O 共轭，π* 较高，所以酯的 α-H 酸性比酮弱。',
      '酯烯醇负离子的 HOMO（α-C 系数大）与另一分子酯 C=O 的 π* 同相重叠（定性示意）。',
      '氧负离子的孤对电子推向碳，填入 C–OEt 的 σ*（定性示意），使 EtO⁻ 离去、C=O 重新形成。',
    ],
    labels: ['2 酯 + EtO⁻', 'TS1‡', '酯烯醇负离子', 'TS2‡', '四面体中间体', 'TS3‡', 'β-酮酸酯 + EtO⁻', 'TS4‡', '稳定烯醇负离子'],
    E: [0.36, 0.66, 0.6, 0.78, 0.56, 0.7, 0.5, 0.56, 0.16],
  }),
  view: { target: [0, -0.6, -0.6], dir: [0.3, 0.68, -0.67], dist: 19 },
  caveats: ['Na⁺ 和溶剂未画出；最后的酸化只在说明中描述。', '各步能量高低为定性示意。'],
  factors: [
    {
      id: 'sub', label: '底物 α-H 数（Substrate）', def: 0,
      options: [
        { label: 'α-位有两个 H（乙酸乙酯，本例）', text: '产物的 CH₂ 可被去质子化，最后一步强烈放能，推动整个反应。' },
        { label: 'α-位只有一个 H（2-甲基丙酸乙酯）', dE: { TS4: 0.3, P: 0.42 }, text: '产物 β-酮酸酯的中间碳上没有 H，不能生成稳定的烯醇负离子，平衡不利，用 NaOEt 时反应基本不发生；需要更强的碱（如 Ph₃CNa、LDA）使第一步不可逆。' },
      ],
    },
    {
      id: 'base', label: '碱（Base）', def: 0,
      options: [
        { label: 'NaOEt（与酯的 OEt 相同）', text: '酯交换不改变产物。' },
        { label: 'NaOMe（与酯不匹配）', dE: {}, text: '会发生酯交换，得到甲酯 / 乙酯的混合物。' },
        { label: 'NaOH', dE: { TS1: 0.04 }, text: 'HO⁻ 会把酯皂化成羧酸盐（不可逆），羧酸盐不再反应，所以不能用 NaOH。' },
      ],
    },
    {
      id: 'intra', label: '分子内 / 交叉（Variants）', def: 0,
      options: [
        { label: '分子间（本例）', text: '两分子同一种酯的自身缩合。' },
        { label: '分子内（Dieckmann）', text: '同一分子中的两个酯基反应，生成五元或六元环 β-酮酸酯。', jump: 'dieckmann' },
      ],
    },
  ],
};
export default rx;
