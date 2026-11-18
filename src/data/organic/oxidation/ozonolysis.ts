import type { LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { coneDir, fill1, fill2, tet3, vadd, vdot, vfrom, vlen, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { cyclohexene } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const dist = (a: Vec3, b: Vec3) => vlen(vsub(a, b));
const lerpPos = (A: Pos, B: Pos, t: number): Pos => Object.fromEntries(Object.keys(A).map((k) => [k, vlerp(A[k], B[k], t)]));

/* methyl hydrogens with the roll matched to the previous frame of the same key */
const lastM: Record<string, Vec3[]> = {};
function methyl(key: string, C: Vec3, d: Vec3, hint: Vec3 = Y): Pos {
  let best = tet3(d, hint, 0);
  const prev = lastM[key];
  if (prev) {
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const t = tet3(d, hint, r);
      const sc = t.reduce((s, x, i) => s + vdot(x, prev[i]), 0);
      if (sc > bs) [bs, best] = [sc, t];
    }
  }
  lastM[key] = best;
  return { [key + '1']: vfrom(C, best[0], 1.09), [key + '2']: vfrom(C, best[1], 1.09), [key + '3']: vfrom(C, best[2], 1.09) };
}

/*
 * Heavy-atom relaxation for the stable structures: bond lengths, 1–3 distances from ideal angles
 * (120 deg at atoms carrying a double bond, 105 deg inside the five-membered rings, 109.5 deg otherwise)
 * and a soft repulsion between non-bonded heavy atoms. Hydrogens are added afterwards.
 */
type B = [string, string, number];
function relax(start: Pos, bonds: B[], ring: string[], iters = 800, extra: B[] = []): Pos {
  const p: Pos = Object.fromEntries(Object.entries(start).map(([k, v]) => [k, [...v] as Vec3]));
  const ids = Object.keys(p);
  const nb: Record<string, [string, number][]> = {};
  const dbl = new Set<string>();
  bonds.forEach(([a, b, l]) => {
    (nb[a] ??= []).push([b, l]);
    (nb[b] ??= []).push([a, l]);
    if (l < 1.345) [a, b].forEach((x) => dbl.add(x));
  });
  const cons: [string, string, number][] = [...bonds, ...extra].map(([a, b, l]) => [a, b, l]);
  const near = new Set<string>();
  [...bonds, ...extra].forEach(([a, b]) => near.add(a + '|' + b).add(b + '|' + a));
  for (const c in nb) {
    const L = nb[c];
    for (let i = 0; i < L.length; i++)
      for (let j = i + 1; j < L.length; j++) {
        const [a, la] = L[i];
        const [b, lb] = L[j];
        const inRing = ring.includes(c) && ring.includes(a) && ring.includes(b);
        const th = ((dbl.has(c) ? 120 : inRing ? 105 : 109.5) * Math.PI) / 180;
        cons.push([a, b, Math.sqrt(la * la + lb * lb - 2 * la * lb * Math.cos(th))]);
        near.add(a + '|' + b).add(b + '|' + a);
      }
  }
  for (let it = 0; it < iters; it++) {
    for (const [a, b, l] of cons) {
      const d = vsub(p[b], p[a]);
      const r = vlen(d) || 1e-6;
      const f = (0.5 * (r - l)) / r;
      p[a] = vadd(p[a], vmul(d, f));
      p[b] = vsub(p[b], vmul(d, f));
    }
    for (let i = 0; i < ids.length; i++)
      for (let j = i + 1; j < ids.length; j++) {
        const a = ids[i];
        const b = ids[j];
        if (near.has(a + '|' + b)) continue;
        const d = vsub(p[b], p[a]);
        const r = vlen(d) || 1e-6;
        if (r < 2.7) {
          const f = (0.25 * (r - 2.7)) / r;
          p[a] = vadd(p[a], vmul(d, f));
          p[b] = vsub(p[b], vmul(d, f));
        }
      }
  }
  return p;
}

const CHAIN: B[] = [['C1', 'C6', 1.53], ['C6', 'C5', 1.53], ['C5', 'C4', 1.53], ['C4', 'C3', 1.53], ['C3', 'C2', 1.53], ['C1', 'Cm', 1.52]];
/* add the ring/chain hydrogens; c2 = the heavy neighbours of C2 other than C3 */
function hydrogens(p: Pos, c2: string[], key: string): Pos {
  const o: Pos = { ...p };
  const hh = (c: string, a: string, b: string) => {
    const [u, v] = fill2(p[c], p[a], p[b]);
    o['H' + c.slice(1) + 'a'] = vfrom(p[c], u, 1.09);
    o['H' + c.slice(1) + 'b'] = vfrom(p[c], v, 1.09);
  };
  hh('C3', 'C2', 'C4');
  hh('C4', 'C3', 'C5');
  hh('C5', 'C4', 'C6');
  hh('C6', 'C5', 'C1');
  o.H2 = vfrom(p.C2, fill1(p.C2, p.C3, ...c2.map((k) => p[k])), c2.length === 1 ? 1.1 : 1.09);
  const dm = vnorm(vsub(p.Cm, p.C1));
  Object.assign(o, methyl('Hm' + key, p.Cm, dm));
  for (const k of ['1', '2', '3']) {
    o['Hm' + k] = o['Hm' + key + k];
    delete o['Hm' + key + k];
  }
  return o;
}

/* ---------- k0: 1-methylcyclohexene + O3 (ozone plane parallel to the alkene, above it) ---------- */
function alkeneFrame(L: number, m: number) {
  const { p, g } = cyclohexene(L, m, 1, m, 1);
  const q: Pos = { ...p, Cm: vfrom(p.C1, vsub(p.H1, p.C1), 1.51) };
  delete q.H1;
  return { q, g };
}
const R0 = alkeneFrame(1.34, 0).q;
const k0Heavy: Pos = { ...R0 };
const xm = (R0.C1[0] + R0.C2[0]) / 2;
const OZ: Pos = { Oa: [R0.C1[0] - 0.42, 3.1, 0], Ob: [R0.C2[0] + 0.42, 3.1, 0], Oc: [xm, 3.1, 0.67] };
const K0: Pos = { ...hydrogens(k0Heavy, ['C1'], 'x'), ...OZ };
K0.H2 = R0.H2;

/* ---------- k2: primary ozonide (1,2,3-trioxolane), cis-fused ---------- */
const P1 = alkeneFrame(1.55, 1);
const OaP = vfrom(P1.q.C1, P1.g.aX, 1.43);
const ObP = vfrom(P1.q.C2, P1.g.bX, 1.43);
const OcP = vadd(vlerp(OaP, ObP, 0.5), vmul(vnorm([0, 0.75, 0.66]), Math.sqrt(Math.max(0.05, 1.46 ** 2 - (dist(OaP, ObP) / 2) ** 2))));
const POZ_B: B[] = [...CHAIN, ['C1', 'C2', 1.55], ['C1', 'Oa', 1.43], ['C2', 'Ob', 1.43], ['Oa', 'Oc', 1.46], ['Oc', 'Ob', 1.46]];
const HEAVY = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Cm', 'Oa', 'Ob', 'Oc'];
const pick = (P: Pos) => Object.fromEntries(HEAVY.map((k) => [k, P[k]])) as Pos;
const POZ = relax(pick({ ...P1.q, Oa: OaP, Ob: ObP, Oc: OcP }), POZ_B, ['C1', 'C2', 'Oa', 'Ob', 'Oc']);

/* ---------- k6: secondary ozonide (1,2,4-trioxolane) bridging C1 and C2 ---------- */
const SOZ_B: B[] = [...CHAIN, ['C1', 'Oa', 1.42], ['Oa', 'Oc', 1.47], ['Oc', 'C2', 1.42], ['C2', 'Ob', 1.42], ['Ob', 'C1', 1.42]];
const sozGuess: Pos = {
  ...POZ,
  C1: vadd(POZ.C1, [-0.45, 0, 0]),
  C2: vadd(POZ.C2, [0.45, 0, 0]),
  Ob: [(POZ.C1[0] + POZ.C2[0]) / 2, 0.75, 0.95],
  Oa: vadd(POZ.Oa, [-0.2, 0.2, -0.5]),
  Oc: vadd(POZ.Ob, [0.2, 0.2, -0.5]),
};
const SOZ = relax(sozGuess, SOZ_B, ['C1', 'C2', 'Oa', 'Ob', 'Oc']);

/* ---------- k4: carbonyl oxide (on the methyl-bearing C1) + aldehyde, still tethered ---------- */
const CO_B: B[] = [...CHAIN, ['C1', 'Oa', 1.27], ['Oa', 'Oc', 1.35], ['C2', 'Ob', 1.21]];
/* the aldehyde has to turn about C2–C3 between the primary (O up) and the secondary ozonide (O down, bridging):
   start the intermediate half-way so that no frame-to-frame interpolation swaps O and H */
function turnOb(P: Pos): Pos {
  const ax = vnorm(vsub(P.C2, P.C3));
  const perp = (v: Vec3) => vnorm(vsub(v, vmul(ax, vdot(v, ax))));
  let mid = vadd(perp(vsub(POZ.Ob, POZ.C2)), perp(vsub(SOZ.Ob, SOZ.C2)));
  if (vlen(mid) < 0.3) mid = perp(vsub(P.C1, P.C2));
  return { ...P, Ob: vfrom(P.C2, vadd(vmul(ax, 0.5), vmul(vnorm(mid), 0.866)), 1.21) };
}
const CO = turnOb(relax(turnOb(lerpPos(POZ, SOZ, 0.5)), CO_B, []));

/* ---------- k8: 6-oxoheptanal (ketone at C1, aldehyde at C2) ---------- */
const PR_B: B[] = [...CHAIN, ['C1', 'Oa', 1.21], ['C2', 'Ob', 1.21]];
const PRguess: Pos = { ...SOZ, Ob: vadd(SOZ.Ob, [0.3, 0, 0.3]), Oc: vfrom(SOZ.Oc, vsub(SOZ.Oc, SOZ.Oa), 2.4) };
const PRr = relax(pick(PRguess), PR_B, []);

/* ---------- dimethyl sulfide: parked, then attacking the peroxide O (Oc) along the O–O axis ---------- */
function sulfide(S: Vec3, u: Vec3): Pos {
  /* u: direction from S toward the O it attacks (or is bonded to) */
  const d1 = coneDir(u, [0, 0, 1], 108, 0);
  const d2 = coneDir(u, [0, 0, 1], 108, 105);
  const C1 = vfrom(S, d1, 1.81);
  const C2 = vfrom(S, d2, 1.81);
  const m1 = methyl('Hs1', C1, d1);
  const m2 = methyl('Hs2', C2, d2);
  return { S, Cs1: C1, Cs2: C2, Hs11: m1.Hs11, Hs12: m1.Hs12, Hs13: m1.Hs13, Hs21: m2.Hs21, Hs22: m2.Hs22, Hs23: m2.Hs23 };
}
const dOO = vnorm(vsub(SOZ.Oc, SOZ.Oa));
const S_PARK = sulfide([4.2, -1.2, 3.2], vnorm([-1, 0.4, -0.6]));
const S_NEAR = sulfide(vfrom(SOZ.Oc, dOO, 3.1), vmul(dOO, -1));
const OcP8 = PRr.Oc;
const dP = vnorm(vsub(OcP8, SOZ.Oc));
const S_PROD = sulfide(vfrom(OcP8, dP, 1.53), vmul(dP, -1));

const F: Pos[] = [];
F[0] = { ...K0, ...S_PARK };
F[2] = { ...hydrogens(POZ, ['C1', 'Ob'], 'p'), ...S_PARK };
F[4] = { ...hydrogens(CO, ['Ob'], 'c'), ...S_PARK };
F[6] = { ...hydrogens(SOZ, ['Ob', 'Oc'], 's'), ...S_NEAR };
F[8] = { ...hydrogens(PRr, ['Ob'], 'q'), ...S_PROD };
/* transition states: relaxed from the midpoint with partial bonds as distance-only constraints */
const ts = (A: Pos, Bp: Pos, full: B[], part: B[]) => relax(lerpPos(pick(A), pick(Bp), 0.5), full, [], 500, part);
const T1 = ts(K0, POZ, [...CHAIN, ['C1', 'C2', 1.4], ['Oa', 'Oc', 1.32], ['Oc', 'Ob', 1.3]], [['C1', 'Oa', 2.15], ['C2', 'Ob', 2.15]]);
const T2 = ts(POZ, CO, [...CHAIN, ['C1', 'Oa', 1.33], ['Oa', 'Oc', 1.4], ['C2', 'Ob', 1.3]], [['C1', 'C2', 2.1], ['Ob', 'Oc', 1.95]]);
const T3 = ts(CO, SOZ, [...CHAIN, ['C1', 'Oa', 1.31], ['Oa', 'Oc', 1.38], ['C2', 'Ob', 1.25]], [['C2', 'Oc', 2.15], ['C1', 'Ob', 2.15]]);
const T4 = ts(SOZ, PRr, [...CHAIN, ['C1', 'Oa', 1.3], ['C2', 'Ob', 1.3]], [['Oa', 'Oc', 1.9], ['C1', 'Ob', 1.75], ['C2', 'Oc', 1.75]]);
F[1] = { ...hydrogens(T1, ['C1', 'Ob'], 't1'), ...S_PARK };
F[3] = { ...hydrogens(T2, ['C1', 'Ob'], 't2'), ...S_PARK };
F[5] = { ...hydrogens(T3, ['Ob', 'Oc'], 't3'), ...S_PARK };
{
  const dT = vnorm(vsub(T4.Oc, T4.Oa));
  F[7] = { ...hydrogens(T4, ['Ob', 'Oc'], 't4'), ...sulfide(vfrom(T4.Oc, dT, 2.0), vmul(dT, -1)) };
}
/* parked sulfide stays put for k0–k5 (interpolated frames already equal) */

const LP_POZ: Record<string, LpMode> = {
  oa1: { tet: ['C1', 'Oc'], k: 0 }, oa2: { tet: ['C1', 'Oc'], k: 1 }, ob1: { tet: ['C2', 'Oc'], k: 0 }, ob2: { tet: ['C2', 'Oc'], k: 1 },
  oc1: { tet: ['Oa', 'Ob'], k: 0 }, oc2: { tet: ['Oa', 'Ob'], k: 1 },
};
const LP_CO: Record<string, LpMode> = {
  oa1: { opp: ['C1', 'Oc'] }, ob1: { away: 'C2', ang: 60, az: 90, ref: 'C3' }, ob2: { away: 'C2', ang: 60, az: 270, ref: 'C3' },
  oc1: { away: 'Oa', ang: 70.5, az: 0, ref: 'C1' }, oc2: { away: 'Oa', ang: 70.5, az: 120, ref: 'C1' }, oc3: { away: 'Oa', ang: 70.5, az: 240, ref: 'C1' },
};
const LP_SOZ: Record<string, LpMode> = {
  oa1: { tet: ['C1', 'Oc'], k: 0 }, oa2: { tet: ['C1', 'Oc'], k: 1 }, ob1: { tet: ['C1', 'C2'], k: 0 }, ob2: { tet: ['C1', 'C2'], k: 1 },
  oc1: { tet: ['Oa', 'C2'], k: 0 }, oc2: { tet: ['Oa', 'C2'], k: 1 }, s1: { toward: 'Oc' }, s2: { opp: ['Cs1', 'Cs2', 'Oc'] },
};
const LP_P: Record<string, LpMode> = {
  oa1: { away: 'C1', ang: 60, az: 90, ref: 'C6' }, oa2: { away: 'C1', ang: 60, az: 270, ref: 'C6' },
  ob1: { away: 'C2', ang: 60, az: 90, ref: 'C3' }, ob2: { away: 'C2', ang: 60, az: 270, ref: 'C3' },
  oc1: { away: 'S', ang: 70.5, az: 0, ref: 'Cs1' }, oc2: { away: 'S', ang: 70.5, az: 120, ref: 'Cs1' }, oc3: { away: 'S', ang: 70.5, az: 240, ref: 'Cs1' },
  s2: { opp: ['Cs1', 'Cs2', 'Oc'] },
};

const CH2 = ['3', '4', '5', '6'];
const rx: Reaction = {
  id: 'ozonolysis',
  module: 'oxidation',
  netCharge: 0,
  equation: '1-甲基环己烯 + O₃ → 初级臭氧化物 → 羰基氧化物 + 醛 → 次级臭氧化物；+ Me₂S → 6-氧代庚醛 + DMSO',
  view: { target: [0.4, 0.8, -0.3], dir: [0.15, 0.55, 0.82], dist: 18 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Cm'].map((id) => ({ id, el: 'C' })),
    { id: 'H2', el: 'H' }, ...CH2.flatMap((k) => [{ id: 'H' + k + 'a', el: 'H' }, { id: 'H' + k + 'b', el: 'H' }]), ...['Hm1', 'Hm2', 'Hm3'].map((id) => ({ id, el: 'H' })),
    ...['Oa', 'Ob', 'Oc'].map((id) => ({ id, el: 'O' })),
    { id: 'S', el: 'S' }, { id: 'Cs1', el: 'C' }, { id: 'Cs2', el: 'C' }, ...['Hs11', 'Hs12', 'Hs13', 'Hs21', 'Hs22', 'Hs23'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2, ref: 'C4' }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
    { a: 'C1', b: 'Cm', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, ...['1', '2', '3'].map((k) => ({ a: 'Cm', b: 'Hm' + k, o: 1 })),
    ...CH2.flatMap((k) => [{ a: 'C' + k, b: 'H' + k + 'a', o: 1 }, { a: 'C' + k, b: 'H' + k + 'b', o: 1 }]),
    { a: 'Oa', b: 'Oc', o: 2 }, { a: 'Oc', b: 'Ob', o: 1 },
    { a: 'C1', b: 'Oa', o: 0 }, { a: 'C2', b: 'Ob', o: 0 }, { a: 'C2', b: 'Oc', o: 0 }, { a: 'C1', b: 'Ob', o: 0 },
    { a: 'S', b: 'Cs1', o: 1 }, { a: 'S', b: 'Cs2', o: 1 }, ...['1', '2', '3'].flatMap((k) => [{ a: 'Cs1', b: 'Hs1' + k, o: 1 }, { a: 'Cs2', b: 'Hs2' + k, o: 1 }]),
    { a: 'S', b: 'Oc', o: 0 },
  ],
  lps: [
    { id: 'oa1', atom: 'Oa', away: 'Oc', ang: 60, az: 90, ref: 'Ob' }, { id: 'oa2', atom: 'Oa', away: 'Oc', ang: 60, az: 270, ref: 'Ob' },
    { id: 'ob1', atom: 'Ob', away: 'Oc', ang: 70.5, az: 0, ref: 'Oa' }, { id: 'ob2', atom: 'Ob', away: 'Oc', ang: 70.5, az: 120, ref: 'Oa' }, { id: 'ob3', atom: 'Ob', toward: 'C2' },
    { id: 'oc1', atom: 'Oc', opp: ['Oa', 'Ob'] }, { id: 'oc2', atom: 'Oc', perp: ['Oa', 'Ob'], on: 0 }, { id: 'oc3', atom: 'Oc', toward: 'C2', on: 0 },
    { id: 's1', atom: 'S', tet: ['Cs1', 'Cs2'], k: 0 }, { id: 's2', atom: 'S', tet: ['Cs1', 'Cs2'], k: 1 },
  ],
  orbitals: [
    {
      /* ozone LUMO (allyl-type ψ3: terminal lobes in phase, centre opposite) with the alkene HOMO (π) */
      id: 'oz',
      lobes: [
        { at: 'C1', toward: 'Oa', len: 0.95, w: 0.58, ph: 1 }, { at: 'C1', away: 'Oa', len: 0.75, w: 0.5, ph: -1 },
        { at: 'C2', toward: 'Ob', len: 0.95, w: 0.58, ph: 1 }, { at: 'C2', away: 'Ob', len: 0.75, w: 0.5, ph: -1 },
        { at: 'Oa', toward: 'C1', len: 0.8, w: 0.5, ph: 1 }, { at: 'Oa', away: 'C1', len: 0.65, w: 0.44, ph: -1 },
        { at: 'Ob', toward: 'C2', len: 0.8, w: 0.5, ph: 1 }, { at: 'Ob', away: 'C2', len: 0.65, w: 0.44, ph: -1 },
        { at: 'Oc', dir: [0, -1, 0], len: 0.6, w: 0.4, ph: -1 }, { at: 'Oc', dir: [0, 1, 0], len: 0.6, w: 0.4, ph: 1 },
      ],
    },
    {
      /* recombination: carbonyl-oxide HOMO (termini C1 and Oc out of phase) with the aldehyde π* (C2 and Ob out of phase) */
      id: 'rc',
      lobes: [
        { at: 'C1', toward: 'Ob', len: 0.85, w: 0.52, ph: 1 }, { at: 'Ob', toward: 'C1', len: 0.75, w: 0.48, ph: 1 },
        { at: 'Oc', toward: 'C2', len: 0.85, w: 0.52, ph: -1 }, { at: 'C2', toward: 'Oc', len: 0.85, w: 0.52, ph: -1 },
      ],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'ob3' }, to: { bond: ['Ob', 'C2'] }, side: [1, 0, 0] },
    { id: 'a2', from: { bond: ['C1', 'C2'] }, to: { bond: ['C1', 'Oa'] }, side: [-1, 0, 0.5], bend: 0.45 },
    { id: 'a3', from: { bond: ['Oa', 'Oc'] }, to: { atom: 'Oc' }, side: [0, 1, 0], bend: 0.45 },
    { id: 'r1', from: { lp: 'oa2' }, to: { bond: ['C1', 'Oa'] }, side: [-1, 0, 0] },
    { id: 'r2', from: { bond: ['C1', 'C2'] }, to: { bond: ['C2', 'Ob'] }, side: [0, -1, 0.5], bend: 0.45 },
    { id: 'r3', from: { bond: ['Ob', 'Oc'] }, to: { atom: 'Oc' }, side: [0, 1, 0], bend: 0.45 },
    { id: 'k1', from: { lp: 'oc3' }, to: { bond: ['Oc', 'C2'] }, side: [0, 1, 0] },
    { id: 'k2', from: { bond: ['C2', 'Ob'] }, to: { bond: ['Ob', 'C1'] }, side: [0, -1, 0.5], bend: 0.45 },
    { id: 'k3', from: { bond: ['C1', 'Oa'] }, to: { atom: 'Oa' }, side: [-1, 0, 0], bend: 0.45 },
    { id: 'd1', from: { lp: 's1' }, to: { bond: ['S', 'Oc'] }, side: [0, 1, 0] },
    { id: 'd2', from: { bond: ['Oa', 'Oc'] }, to: { bond: ['C1', 'Oa'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'd3', from: { bond: ['C1', 'Ob'] }, to: { bond: ['Ob', 'C2'] }, side: [0, -1, 0.5], bend: 0.45 },
    { id: 'd4', from: { bond: ['C2', 'Oc'] }, to: { atom: 'Oc' }, side: [1, 0, 0], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '1-甲基环己烯 + O₃（Reactants）', pos: F[0], q: { Oc: '+', Ob: '−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['oz'], ep: 0,
      text: '臭氧是 1,3-偶极体（O=O⁺–O⁻，两种共振式），4 个 π 电子分布在三个 O 上。它与 C=C 发生 1,3-偶极环加成（Criegee 机理第一步）。',
      orb: '臭氧 LUMO（类烯丙基 ψ₃：两端 O 同相、中心 O 反相）与烯烃 HOMO（π）两端同时同相重叠：[π4s + π2s]，6 电子芳香过渡态，热允许。',
    },
    {
      title: '过渡态 1（TS1‡，[3+2] 环加成）', ts: true, pos: F[1], bonds: { 'C1-C2': 1.5, 'C1-Oa': 0.5, 'C2-Ob': 0.5, 'Oa-Oc': 1.5 }, lp: { ob3: 0.5, oc2: 0.5 }, q: { Oc: 'δ+', Ob: 'δ−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['oz'], ep: 0.1,
      text: '两根 C–O 键在 C=C 的同一面同时形成，速度极快（−78 °C 即可）。',
    },
    {
      title: '初级臭氧化物（Primary ozonide，1,2,3-三氧杂环戊烷）', pos: F[2], bonds: { 'C1-C2': 1, 'C1-Oa': 1, 'C2-Ob': 1, 'Oa-Oc': 1 }, lp: { ob3: 0, oc2: 1 }, lpSpec: LP_POZ, arrows: ['r1', 'r2', 'r3'], ep: 0.22,
      text: '初级臭氧化物有两根弱的 O–O 键，很不稳定，立即发生逆 [3+2]（环逆转）：C–C 键和一根 O–O 键断裂。',
    },
    {
      title: '过渡态 2（TS2‡，逆 [3+2] 裂解）', ts: true, pos: F[3], bonds: { 'C1-C2': 0.5, 'Ob-Oc': 0.5, 'C1-Oa': 1.5, 'C2-Ob': 1.5 }, lp: { oa2: 0.5, oc3: 0.5 }, lpSpec: LP_POZ, q: { Oa: 'δ+', Oc: 'δ−' }, arrows: ['r1', 'r2', 'r3'], ep: 0.34,
      text: '断裂方向：羰基氧化物留在能更好稳定正电荷的、取代较多的 C1（带甲基）上，醛留在 C2 上。',
    },
    {
      title: '羰基氧化物 + 醛（Criegee 中间体）', pos: F[4], bonds: { 'C1-C2': 0, 'Ob-Oc': 0, 'C1-Oa': 2, 'C2-Ob': 2 }, lp: { oa2: 0, oc3: 1 }, lpSpec: LP_CO, q: { Oa: '+', Oc: '−' }, arrows: ['k1', 'k2', 'k3'], orbs: ['rc'], ep: 0.46,
      text: '羰基氧化物（Criegee 中间体，R₂C=O⁺–O⁻）是新的 1,3-偶极体。环状烯烃断开后，它和醛仍连在同一条碳链两端，于是在分子内重新环加成。',
      orb: '羰基氧化物 HOMO（两端 C1 与 Oc 反相）与醛的 π*（C2 与 Ob 反相）对称性匹配：C1 与 Ob、Oc 与 C2 同时成键。',
    },
    {
      title: '过渡态 3（TS3‡，[3+2] 再结合）', ts: true, pos: F[5], bonds: { 'C2-Oc': 0.5, 'C1-Ob': 0.5, 'C2-Ob': 1.5, 'C1-Oa': 1.5 }, lp: { oc3: 0.5, oa2: 0.5 }, lpSpec: LP_CO, q: { Oa: 'δ+', Oc: 'δ−' }, arrows: ['k1', 'k2', 'k3'], orbs: ['rc'], ep: 0.56,
      text: '方向与第一次环加成相反：这次是 C–O–O 偶极体的端点 O 加到醛的碳上。',
    },
    {
      title: '次级臭氧化物（Secondary ozonide，1,2,4-三氧杂环戊烷）', pos: F[6], bonds: { 'C2-Oc': 1, 'C1-Ob': 1, 'C2-Ob': 1, 'C1-Oa': 1 }, lp: { oc3: 0, oa2: 1 }, lpSpec: LP_SOZ, arrows: ['d1', 'd2', 'd3', 'd4'], ep: 0.68,
      text: '次级臭氧化物只有一根 O–O 键，比初级臭氧化物稳定得多，可以在低温下积累（干燥时易爆）。加入 Me₂S 后进行还原处理。',
    },
    {
      title: '过渡态 4（TS4‡，Me₂S 还原，决速）', ts: true, pos: F[7], bonds: { 'S-Oc': 0.5, 'Oa-Oc': 0.5, 'C1-Oa': 1.5, 'C1-Ob': 0.5, 'C2-Ob': 1.5, 'C2-Oc': 0.5 }, lp: { s1: 0.5, oc3: 0.5 }, lpSpec: LP_SOZ, q: { S: 'δ+', Oc: 'δ−' }, arrows: ['d1', 'd2', 'd3', 'd4'], ep: 0.82,
      text: 'S 的孤对电子沿 O–O 轴进攻过氧 O，O–O 键断裂，环随之碎裂成两个 C=O（这里画成一步，实际可能分步进行——待核实）。',
    },
    {
      title: '6-氧代庚醛 + DMSO', pos: F[8], bonds: { 'S-Oc': 1, 'Oa-Oc': 0, 'C1-Oa': 2, 'C1-Ob': 0, 'C2-Ob': 2, 'C2-Oc': 0 }, lp: { s1: 0, oc3: 1 }, lpSpec: LP_P, q: { S: '+', Oc: '−' }, ep: 1,
      text: '还原性后处理得到甲基酮和醛：原来的 C1=C2 双键被完全切断，环打开成链。DMSO 写作 S⁺–O⁻（也可写成 S=O）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.72, type: 'R', label: '烯烃 + O₃' },
      { id: 'TS1', x: 0.1, E: 0.8, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.22, E: 0.32, type: 'I', label: '初级臭氧化物' },
      { id: 'TS2', x: 0.34, E: 0.5, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.46, E: 0.42, type: 'I', label: '羰基氧化物 + 醛' },
      { id: 'TS3', x: 0.56, E: 0.48, type: 'TS', label: 'TS3‡' },
      { id: 'I3', x: 0.68, E: 0.12, type: 'I', label: '次级臭氧化物' },
      { id: 'TS4', x: 0.82, E: 0.62, type: 'TS', label: 'TS4‡（还原，决速）' },
      { id: 'P', x: 1, E: 0.02, type: 'P', label: '酮醛 + DMSO' },
    ],
  },
  factors: [
    {
      id: 'work', label: '后处理（Workup）', def: 0,
      options: [
        { label: 'Me₂S（本例）', text: '还原性后处理：醛不会被进一步氧化，得到 6-氧代庚醛。' },
        { label: 'Zn / AcOH 或 PPh₃', text: '同样是还原性后处理，产物相同。' },
        { label: 'H₂O₂（氧化性）', text: '醛被氧化为羧酸，得到 6-氧代庚酸；酮不变。产物改变。' },
        { label: 'NaBH₄', text: '臭氧化物和两个羰基都被还原，得到庚-1,6-二醇。产物改变。' },
      ],
    },
    {
      id: 'solv', label: '溶剂（Solvent）', def: 0,
      options: [
        { label: 'CH₂Cl₂（本例）', text: '羰基氧化物在分子内与醛再结合，生成次级臭氧化物。' },
        { label: 'CH₂Cl₂ / MeOH', dE: { TS3: 0.15 }, text: 'MeOH 抢先捕获羰基氧化物，生成 α-甲氧基氢过氧化物，不再形成次级臭氧化物；还原后产物相同（示意）。' },
      ],
    },
    {
      id: 'alk', label: '烯烃（Alkene）', def: 0,
      options: [
        { label: '1-甲基环己烯（本例）', text: '三取代：一端成酮，一端成醛。' },
        { label: '环己烯', text: '两端都成醛：己二醛。' },
        { label: '1,2-二甲基环己烯', text: '两端都成酮：辛-2,7-二酮。' },
      ],
    },
  ],
  caveats: [
    '为了显示弯箭头，臭氧和 DMSO 各画成一种电荷分离的共振式。',
    '能量剖面图把 −78 °C 的臭氧化和随后的还原画在一张图上，只表示定性高低。',
    'Me₂S 还原次级臭氧化物画成一步协同过程，实际细节待核实。',
  ],
};
export default rx;
