import type { ArrowDef, BondDef, Keyframe, LpDef, LpMode, NoteDef, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { bent, fill2, tet3, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { lerpPos } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const D2R = Math.PI / 180;
const Z: Vec3 = [0, 0, 1];
function rot(v: Vec3, ax: Vec3, deg: number): Vec3 {
  const k = vnorm(ax);
  const a = deg * D2R;
  return vadd(vadd(vmul(v, Math.cos(a)), vmul(vcross(k, v), Math.sin(a))), vmul(k, vdot(k, v) * (1 - Math.cos(a))));
}
const rotSet = (p: Pos, keys: string[], C: Vec3, ax: Vec3, deg: number): Pos => {
  const o = { ...p };
  keys.forEach((k) => (o[k] = vadd(C, rot(vsub(p[k], C), ax, deg))));
  return o;
};

/*
 * Model: propene (stands in for 1-decene) on Pd(II) chloride. Pd at the origin, square plane = xz:
 * Cl1 at −x, Cl2 at −z (trans to the organic ligand), the organic ligand at +z, and the +x site that holds Cl3
 * (anti path) or OH (syn path) and later becomes the vacant site used for β-H elimination.
 * Anti path (high [Cl−]): external water attacks C2 from the face opposite Pd → Cl− dissociates → β-H
 * elimination → re-insertion (Pd to C2, H to C1) → C=O formation releases acetone and Pd(0).
 * Syn path (low [Cl−]): Pd–OH inserts the alkene (cis migratory insertion) and joins the same sequence.
 */
const PD: Vec3 = [0, 0, 0];
const SITE = { cl1: [-2.3, 0, 0] as Vec3, cl2: [0, 0, -2.3] as Vec3, x: [1, 0, 0] as Vec3 };
const C2GROUP = ['C2', 'Ow', 'Hw2', 'C3', 'C3a', 'C3b', 'C3c', 'H2'];

/* methyl hydrogens on C3 (roll kept continuous) */
let lastMe: Vec3[] | null = null;
function methylH(p: Pos, C: string, from: string, ids: string[]): Pos {
  const d = vnorm(vsub(p[C], p[from]));
  let best = tet3(d, [0, 1, 0], 0);
  if (lastMe) {
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const t = tet3(d, [0, 1, 0], r);
      const sc = t.reduce((s, x, i) => s + vdot(x, lastMe![i]), 0);
      if (sc > bs) [bs, best] = [sc, t];
    }
  }
  lastMe = best;
  const o = { ...p };
  ids.forEach((h, i) => (o[h] = vfrom(p[C], best[i], 1.09)));
  return o;
}
/* the two hydrogens of C1 as an sp3 CH2 (neighbours a, b); assignment kept continuous with the previous call */
let lastCH2: Vec3 | null = null;
const ch2 = (p: Pos, a: Vec3, b: Vec3): Pos => {
  const [u, v] = fill2(p.C1, a, b);
  const ref = lastCH2 ?? vsub(p.H1a ?? vadd(p.C1, [1, 0, 0]), p.C1);
  const [ua, ub] = vdot(u, ref) >= vdot(v, ref) ? [u, v] : [v, u];
  lastCH2 = ua;
  return { ...p, H1a: vfrom(p.C1, ua, 1.09), H1b: vfrom(p.C1, ub, 1.09) };
};
/* methyl hydrogens on C (bond direction d) with the roll that best matches previous H positions */
function matchMethyl(C: Vec3, d: Vec3, prev: Vec3[]): Vec3[] {
  let best = tet3(d, [0, 1, 0], 0);
  let bs = -Infinity;
  for (let r = 0; r < 120; r += 3) {
    const t = tet3(d, [0, 1, 0], r);
    const sc = t.reduce((s, x, i) => s + vdot(x, vnorm(vsub(prev[i], C))), 0);
    if (sc > bs) [bs, best] = [sc, t];
  }
  return best.map((x) => vfrom(C, x, 1.09));
}
/* water / hydronium hydrogens on Ox, pointing away from `away` */
function hydronium(O: Vec3, toward: Vec3, n: 2 | 3, hId: string | null): Pos {
  const d = vnorm(vsub(toward, O));
  const t = tet3(vmul(d, -1), [0, 1, 0], 30);
  const o: Pos = { Ox: O, Hx1: vfrom(O, t[0], 0.98), Hx2: vfrom(O, t[1], 0.98) };
  if (n === 3 && hId) o[hId] = vfrom(O, t[2], 0.98);
  return o;
}
const OX_PARK: Vec3 = [-2.4, -2.6, 4.2];
const CL3_PARK: Vec3 = [3.6, 2.2, -1.0];

/* ---------- σ-alkyl with C1 on +z: C2 at −y (anti attack product, Ow antiperiplanar to Pd) ---------- */
const C1s: Vec3 = [0, 0, 2.03];
function sigmaA(): Pos {
  const C2 = vfrom(C1s, [0, -0.94, 0.342], 1.52);
  const u = vnorm(vsub(C2, C1s));
  const toPd = vsub(PD, C2);
  const hint = vmul(vnorm(vsub(toPd, vmul(u, vdot(toPd, u)))), -1);
  const t = tet3(u, hint, 0);
  const [dH2, dC3] = t[1][0] > t[2][0] ? [t[1], t[2]] : [t[2], t[1]];
  const p: Pos = { C1: C1s, C2, Ow: vfrom(C2, t[0], 1.43), H2: vfrom(C2, dH2, 1.1), C3: vfrom(C2, dC3, 1.52) };
  p.Hw2 = vfrom(p.Ow, bent(vnorm(vsub(p.Ow, C2)), dC3, 180 - 108), 0.97);
  return p;
}

/* ---------- anti path ---------- */
lastMe = null;
const SA = sigmaA();
/* k0: [PdCl3(η2-propene)]−, alkene perpendicular to the square plane, + two waters */
const A0: Pos = (() => {
  const M: Vec3 = [0, 0, 2.05];
  const C1 = vadd(M, [0, 0.69, 0]);
  const C2 = vadd(M, [0, -0.69, 0]);
  const p: Pos = {
    Pd: PD, Cl1: SITE.cl1, Cl2: SITE.cl2, Cl3: [2.3, 0, 0], C1, C2,
    H1a: vfrom(C1, [0.866, 0.5, 0.25], 1.08), H1b: vfrom(C1, [-0.866, 0.5, 0.25], 1.08),
    H2: vfrom(C2, [0.866, -0.5, 0.25], 1.08), C3: vfrom(C2, [-0.866, -0.5, 0.25], 1.5),
  };
  p.Ow = vfrom(SA.Ow, vsub(SA.Ow, SA.C2), 1.5);
  return p;
})();
const OX_A: Vec3 = vadd(A0.Ow, [-1.6, -1.9, 1.0]);
function waterA0(p: Pos): Pos {
  const o = { ...p };
  o.Hw1 = vfrom(p.Ow, vsub(OX_A, p.Ow), 0.97);
  o.Hw2 = vfrom(p.Ow, bent(vnorm(vsub(o.Hw1, p.Ow)), [0, 1, 0.3], 104.5), 0.97);
  return { ...o, ...hydronium(OX_A, p.Ow, 2, null) };
}
const FA: Pos[] = [];
FA[0] = methylH(waterA0(A0), 'C3', 'C2', ['C3a', 'C3b', 'C3c']);
/* k2: σ-alkyl (anti-hydroxypalladation done), Cl3 still bound, H3O+ next to Ow */
FA[2] = (() => {
  let p: Pos = { Pd: PD, Cl1: SITE.cl1, Cl2: SITE.cl2, Cl3: [2.3, 0, 0], ...SA };
  p = ch2(p, PD, p.C2);
  p = { ...p, ...hydronium(OX_A, p.Ow, 3, 'Hw1') };
  return methylH(p, 'C3', 'C2', ['C3a', 'C3b', 'C3c']);
})();
/* conformer with H2 syn-coplanar to Pd on the +x side: turn the C2 group 90 deg about z, then about C1–C2 */
function toSynCoplanar(p: Pos, fz: number, fc: number): Pos {
  let q = rotSet(p, C2GROUP, PD, Z, 90 * fz);
  const ax = vsub(q.C2, q.C1);
  /* choose the C1–C2 rotation sense that brings H2 toward −z */
  const tryA = rotSet(q, C2GROUP.filter((k) => k !== 'C2'), q.C2, ax, 120 * fc);
  const tryB = rotSet(q, C2GROUP.filter((k) => k !== 'C2'), q.C2, ax, -120 * fc);
  const full = (s: Pos) => s.H2[2];
  q = fc === 0 ? q : full(rotSet(q, C2GROUP.filter((k) => k !== 'C2'), q.C2, ax, 120)) < full(rotSet(q, C2GROUP.filter((k) => k !== 'C2'), q.C2, ax, -120)) ? tryA : tryB;
  return ch2(q, PD, q.C2);
}
const parkA = (p: Pos): Pos => ({ ...p, Cl3: CL3_PARK, ...hydronium(OX_PARK, [0, 0, 2], 3, 'Hw1') });
FA[4] = parkA(toSynCoplanar(FA[2], 1, 1));
FA[3] = { ...toSynCoplanar(FA[2], 0.5, 0.5), Cl3: [2.95, 0.3, -0.2], ...hydronium(vlerp(OX_A, OX_PARK, 0.5), [0, 0, 2], 3, 'Hw1') };

/* ---------- common tail (β-H elimination → re-insertion → ketone release), from a syn-coplanar conformer ---------- */
function tail(P4: Pos): Pos[] {
  const out: Pos[] = [];
  const ys = Math.sign(P4.Ow[1]) || 1; /* face of C2 carrying OH stays on this side of the xz plane */
  /* k6: H–Pd(Cl)2(η2-enol), enol C=C in the square plane */
  const M = vfrom(PD, [0.35, 0, 0.94], 2.05);
  const out1 = vnorm(M);
  const axis = vnorm([0.94, 0, -0.35]);
  const C1 = vfrom(M, axis, -0.68);
  const C2 = vfrom(M, axis, 0.68);
  const sub = (s: number, y: number) => vnorm(vadd(vadd(vmul(axis, 0.5 * s), [0, 0.866 * y, 0]), vmul(out1, 0.3)));
  let p6: Pos = {
    ...P4, C1, C2, H2: [1.55, 0, 0],
    H1a: vfrom(C1, sub(-1, 1), 1.08), H1b: vfrom(C1, sub(-1, -1), 1.08),
    Ow: vfrom(C2, sub(1, ys), 1.36), C3: vfrom(C2, sub(1, -ys), 1.5),
  };
  p6.Hw2 = vfrom(p6.Ow, bent(vnorm(vsub(p6.Ow, C2)), out1, 180 - 109), 0.97);
  p6 = methylH(p6, 'C3', 'C2', ['C3a', 'C3b', 'C3c']);
  /* k8: Pd–C(OH)Me2, vacant +x site; C1 is now a methyl that took H2 */
  const C2b = vfrom(PD, [0.35, 0, 0.94], 2.05);
  const u = vnorm(C2b);
  const t = tet3(u, [-1, 0, 0], 0); /* t[0] in the square plane (−x side) → C1; t[1], t[2] on ±y */
  const dC1 = t[0];
  const [dOw, dC3] = Math.sign(t[1][1]) === ys ? [t[1], t[2]] : [t[2], t[1]];
  let p8: Pos = { ...p6, C2: C2b, C1: vfrom(C2b, dC1, 1.52), Ow: vfrom(C2b, dOw, 1.43), C3: vfrom(C2b, dC3, 1.52) };
  {
    const d = vnorm(vsub(p8.C1, C2b));
    let best = tet3(d, [0, 1, 0], 0);
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 3) {
      const tt = tet3(d, [0, 1, 0], r);
      const sc = 2 * vdot(tt[2], vnorm(vsub(p6.H2, p8.C1))) + vdot(tt[0], vnorm(vsub(p6.H1a, p6.C1))) + vdot(tt[1], vnorm(vsub(p6.H1b, p6.C1)));
      if (sc > bs) [bs, best] = [sc, tt];
    }
    p8 = { ...p8, H1a: vfrom(p8.C1, best[0], 1.09), H1b: vfrom(p8.C1, best[1], 1.09), H2: vfrom(p8.C1, best[2], 1.09) };
  }
  /* O–H points sideways (away from Pd and from the C2–O axis), toward where Cl− waits */
  const lat = vnorm(vadd(vsub(dOw, vmul(u, vdot(dOw, u))), vmul(u, 0.25)));
  p8.Hw2 = vfrom(p8.Ow, bent(vnorm(vsub(p8.Ow, C2b)), lat, 180 - 108), 0.97);
  [p8.C3a, p8.C3b, p8.C3c] = matchMethyl(p8.C3, dC3, [p6.C3a, p6.C3b, p6.C3c].map((h) => vadd(p8.C3, vsub(h, p6.C3))));
  p8.Cl3 = vfrom(p8.Hw2, vsub(p8.Hw2, p8.Ow), 2.1);
  /* k10: acetone pushed out along +u (the three C2 substituents flattened into the plane ⟂ u), Pd(0)Cl2 left behind, H–Cl */
  const flat = (d: Vec3) => vnorm(vsub(d, vmul(u, vdot(d, u))));
  const C2c = vfrom(C2b, u, 1.4);
  const dc1 = flat(dC1);
  const dc3 = flat(dC3);
  const p10: Pos = { ...p8, C2: C2c, Ow: vfrom(C2c, flat(dOw), 1.22), C1: vfrom(C2c, dc1, 1.51), C3: vfrom(C2c, dc3, 1.51) };
  for (const [C, ids, from] of [['C1', ['H1a', 'H1b', 'H2'], dc1], ['C3', ['C3a', 'C3b', 'C3c'], dc3]] as [string, string[], Vec3][]) {
    const H = matchMethyl(p10[C], from, ids.map((h) => vadd(p10[C], vsub(p8[h], p8[C]))));
    ids.forEach((h, i) => (p10[h] = H[i]));
  }
  p10.Cl3 = vfrom(p8.Cl3, vsub(p8.Cl3, p8.Ow), 0.4);
  p10.Hw2 = vfrom(p10.Cl3, vsub(p8.Ow, p8.Cl3), 1.28);
  /* transition states */
  const p5 = lerpPos(P4, p6, 0.5);
  p5.H2 = vlerp(vlerp(P4.H2, p6.H2, 0.5), P4.C2, 0.15);
  const p7 = lerpPos(p6, p8, 0.5);
  const p9 = lerpPos(p8, p10, 0.5);
  p9.Hw2 = vlerp(p9.Ow, p9.Cl3, 0.5);
  out.push(p5, p6, p7, p8, p9, p10);
  return out;
}
FA.push(...tail(FA[4]));
FA[1] = lerpPos(FA[0], FA[2], 0.5);
FA[1].Hw1 = vlerp(FA[1].Ow, OX_A, 0.5);

lastCH2 = null;
/* ---------- syn path: [PdCl2(OH)(η2-propene)]−, alkene in the square plane, OH on the +x site ---------- */
lastMe = null;
const S0: Pos = (() => {
  const C1: Vec3 = [-0.68, 0, 2.05];
  const C2: Vec3 = [0.68, 0, 2.05];
  const p: Pos = {
    Pd: PD, Cl1: SITE.cl1, Cl2: SITE.cl2, Cl3: CL3_PARK, C1, C2, Ow: [2.05, 0, 0],
    H1a: vfrom(C1, [-0.5, 0.82, 0.3], 1.08), H1b: vfrom(C1, [-0.5, -0.82, 0.3], 1.08),
    H2: vfrom(C2, [0.5, -0.82, 0.3], 1.08), C3: vfrom(C2, [0.5, 0.82, 0.3], 1.5),
  };
  p.Hw2 = vfrom(p.Ow, [0.34, -0.2, -0.92], 0.97);
  return methylH({ ...p, ...hydronium(OX_PARK, [0, 0, 2], 3, 'Hw1') }, 'C3', 'C2', ['C3a', 'C3b', 'C3c']);
})();
/* k2s: after cis insertion: Pd–C1 on +z, OH on C2 syn-coplanar to Pd (where Pd–OH was), vacant +x site */
const S2: Pos = (() => {
  const C2 = vfrom(C1s, [0.94, 0, 0.342], 1.52);
  const toC1 = vnorm(vsub(C1s, C2));
  const inPl = [rot(toC1, [0, 1, 0], 109.5), rot(toC1, [0, 1, 0], -109.5)];
  const dOw = inPl[0][2] < inPl[1][2] ? inPl[0] : inPl[1];
  const [a, b] = fill2(C2, C1s, vadd(C2, dOw));
  const [dC3, dH2] = a[1] > b[1] ? [a, b] : [b, a]; /* C3 on +y, H2 on −y, as in S0 */
  let p: Pos = { ...S0, C1: C1s, C2, Ow: vfrom(C2, dOw, 1.43), C3: vfrom(C2, dC3, 1.52), H2: vfrom(C2, dH2, 1.1) };
  p.Hw2 = vfrom(p.Ow, bent(vnorm(vsub(p.Ow, C2)), [0, -1, 0], 180 - 108), 0.97);
  p = ch2(p, PD, C2);
  return methylH(p, 'C3', 'C2', ['C3a', 'C3b', 'C3c']);
})();
/* rotate the C2 substituents about C1–C2 (two 60 deg steps) to bring H2 into the syn-coplanar position */
function turn(p: Pos, deg: number): Pos {
  const q = rotSet(p, C2GROUP.filter((k) => k !== 'C2'), p.C2, vsub(p.C2, p.C1), deg);
  return methylH(q, 'C3', 'C2', ['C3a', 'C3b', 'C3c']);
}
const sense = turn(S2, 120).H2[2] < turn(S2, -120).H2[2] ? 1 : -1;
lastMe = null;
const FS: Pos[] = [S0];
FS[1] = lerpPos(S0, S2, 0.5);
FS[2] = S2;
FS[3] = turn(S2, 60 * sense);
FS[4] = turn(S2, 120 * sense);
FS.push(...tail(FS[4]));

/* ---------- topology ---------- */
const ATOMS = [
  { id: 'Pd', el: 'Pd' }, { id: 'Cl1', el: 'Cl' }, { id: 'Cl2', el: 'Cl' }, { id: 'Cl3', el: 'Cl' },
  { id: 'C1', el: 'C' }, { id: 'C2', el: 'C' }, { id: 'C3', el: 'C' },
  ...['H1a', 'H1b', 'H2', 'C3a', 'C3b', 'C3c'].map((id) => ({ id, el: 'H' })),
  { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' }, { id: 'Ox', el: 'O' }, { id: 'Hx1', el: 'H' }, { id: 'Hx2', el: 'H' },
];
const bondsFor = (syn: boolean): BondDef[] => [
  { a: 'Pd', b: 'Cl1', o: 1 }, { a: 'Pd', b: 'Cl2', o: 1 }, { a: 'Pd', b: 'Cl3', o: syn ? 0 : 1 },
  { a: 'C1', b: 'C2', o: 2 }, { a: 'Pd', b: 'C1', o: 0.5 }, { a: 'Pd', b: 'C2', o: 0.5 },
  { a: 'C2', b: 'C3', o: 1 }, { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
  { a: 'C3', b: 'C3a', o: 1 }, { a: 'C3', b: 'C3b', o: 1 }, { a: 'C3', b: 'C3c', o: 1 },
  { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'Ow', b: 'Hw1', o: syn ? 0 : 1 }, { a: 'Ox', b: 'Hw1', o: syn ? 1 : 0 },
  { a: 'Ox', b: 'Hx1', o: 1 }, { a: 'Ox', b: 'Hx2', o: 1 },
  { a: 'C2', b: 'Ow', o: 0 }, { a: 'Pd', b: 'Ow', o: syn ? 1 : 0 },
  { a: 'Pd', b: 'H2', o: 0 }, { a: 'C1', b: 'H2', o: 0 }, { a: 'Cl3', b: 'Hw2', o: 0 },
];
const lpsFor = (syn: boolean): LpDef[] => [
  ...['Cl1', 'Cl2'].flatMap((c) => [0, 120, 240].map((az, i) => ({ id: c.toLowerCase() + (i + 1), atom: c, away: 'Pd', ang: 70.5, az, hint: [0, 1, 0] as Vec3 }))),
  ...[0, 120, 240].map((az, i) => ({ id: 'cl3' + (i + 1), atom: 'Cl3', away: 'Pd', ang: 70.5, az, hint: [0, 1, 0] as Vec3 })),
  { id: 'cl3d', atom: 'Cl3', toward: 'Pd', on: syn ? 1 : 0 },
  { id: 'ow1', atom: 'Ow', toward: 'C2', on: syn ? 0 : 1 }, { id: 'ow2', atom: 'Ow', tet: ['Hw2', syn ? 'Pd' : 'Hw1'] as [string, string], k: 1 },
  { id: 'ow3', atom: 'Ow', tet: ['Hw2', syn ? 'Pd' : 'Hw1'] as [string, string], k: 0, on: syn ? 1 : 0 },
  { id: 'ox1', atom: 'Ox', toward: 'Hw1', on: syn ? 0 : 1 }, { id: 'ox2', atom: 'Ox', opp: ['Hx1', 'Hx2', 'Hw1'] },
];
const centers = { eta: ['C1', 'C2'] };
const pdNote = (t: string): NoteDef[] => [{ id: 'ox', at: 'Pd', off: [-1.6, 1.8, -1.2], text: t }];

const ARROWS: ArrowDef[] = [
  { id: 'a1', from: { lp: 'ow1' }, to: { bond: ['C2', 'Ow'] }, side: [1, 0, 0] },
  { id: 'a2', from: { bond: ['C1', 'C2'] }, to: { bond: ['Pd', 'C1'] }, side: [1, 0, 0], bend: 0.45 },
  { id: 'a3', from: { lp: 'ox1' }, to: { bond: ['Ox', 'Hw1'] }, side: [0, -1, 0] },
  { id: 'a4', from: { bond: ['Ow', 'Hw1'] }, to: { atom: 'Ow' }, side: [0, 1, 0], bend: 0.45 },
  { id: 'd1', from: { bond: ['Pd', 'Cl3'] }, to: { atom: 'Cl3' }, side: [0, 1, 0], bend: 0.45 },
  { id: 'b1', from: { bond: ['C2', 'H2'] }, to: { bond: ['Pd', 'H2'] }, side: [0, 1, 0], bend: 0.45 },
  { id: 'b2', from: { bond: ['Pd', 'C1'] }, to: { bond: ['C1', 'C2'] }, side: [0, 1, 0], bend: 0.45 },
  { id: 'r1', from: { bond: ['Pd', 'H2'] }, to: { bond: ['C1', 'H2'] }, side: [0, 1, 0], bend: 0.45 },
  { id: 'r2', from: { bond: ['C1', 'C2'] }, to: { bond: ['Pd', 'C2'] }, side: [0, -1, 0], bend: 0.45 },
  { id: 'e1', from: { lp: 'cl3d' }, to: { bond: ['Cl3', 'Hw2'] }, side: [0, 1, 0] },
  { id: 'e2', from: { bond: ['Ow', 'Hw2'] }, to: { bond: ['C2', 'Ow'] }, side: [0, 1, 0], bend: 0.45 },
  { id: 'e3', from: { bond: ['Pd', 'C2'] }, to: { atom: 'Pd' }, side: [0, -1, 0], bend: 0.45 },
  { id: 's1', from: { bond: ['Pd', 'Ow'] }, to: { bond: ['Ow', 'C2'] }, side: [0, 1, 0], bend: 0.45 },
  { id: 's2', from: { bond: ['C1', 'C2'] }, to: { bond: ['Pd', 'C1'] }, side: [0, 1, 0], bend: 0.45 },
];
const ORBITALS = [
  {
    /* alkene π → empty Pd d (σ donation) and filled Pd d → π* (back-donation); qualitative, η2 complex */
    id: 'dcd',
    lobes: [
      { between: ['C1', 'C2'] as [string, string], w: 0.55, ph: 1 as const },
      { at: 'Pd', toward: 'C1', len: 0.85, w: 0.45, ph: 1 as const }, { at: 'Pd', toward: 'C2', len: 0.85, w: 0.45, ph: 1 as const },
      { at: 'Pd', away: 'C1', len: 0.7, w: 0.4, ph: -1 as const }, { at: 'Pd', away: 'C2', len: 0.7, w: 0.4, ph: -1 as const },
    ],
  },
  {
    /* β-H elimination: C2–H σ into the empty Pd d orbital on the vacant cis site */
    id: 'bh',
    lobes: [{ between: ['C2', 'H2'] as [string, string], w: 0.45, ph: 1 as const }, { at: 'Pd', dir: [1, 0, 0] as Vec3, len: 0.95, w: 0.5, ph: 1 as const }, { at: 'Pd', dir: [-1, 0, 0] as Vec3, len: 0.6, w: 0.4, ph: 1 as const }],
  },
];

/* lone-pair directions for the later states (shared) */
const LP_ALKYL: Record<string, LpMode> = { ow2: { tet: ['C2', 'Hw2'], k: 0 }, ow3: { tet: ['C2', 'Hw2'], k: 1 } };
const LP_KET: Record<string, LpMode> = { ow2: { away: 'C2', ang: 60, az: 90, ref: 'C1' }, ow3: { away: 'C2', ang: 60, az: 270, ref: 'C1' } };
const CL3_FREE: Record<string, LpMode> = { cl31: { dir: [1, 0, 0] }, cl32: { dir: [0, 1, 0] }, cl33: { dir: [0, 0, 1] }, cl3d: { dir: [-0.6, -0.6, 0.3] } };
const CL3_HCL: Record<string, LpMode> = { cl31: { away: 'Hw2', ang: 70.5, az: 0 }, cl32: { away: 'Hw2', ang: 70.5, az: 120 }, cl33: { away: 'Hw2', ang: 70.5, az: 240 } };

/* tail keyframes; `e0` = ep of the conformer frame, the rest spread to 1 */
function tailKF(F: Pos[], i0: number, ep: number[], pre: Record<string, LpMode>): Keyframe[] {
  const q = { Pd: '−', Cl3: '−', Ox: '+' };
  return [
    {
      title: '过渡态（β-H 消除‡）', ts: true, pos: F[i0], bonds: { 'C2-H2': 0.5, 'Pd-H2': 0.5, 'Pd-C1': 0.75, 'C1-C2': 1.5 }, lpSpec: { ...pre, ...CL3_FREE }, q: { Pd: 'δ−', Cl3: '−', Ox: '+' }, arrows: ['b1', 'b2'], orbs: ['bh'], notes: pdNote('Pd(II)'), ep: ep[0],
      text: 'C2–H 与 Pd 在同一平面、同一侧（顺式共平面），H 带着电子对转移到 Pd 的空位上，C1=C2 双键重新生成。',
    },
    {
      title: 'H–Pd(II)(烯醇) π 络合物', pos: F[i0 + 1], bonds: { 'C2-H2': 0, 'Pd-H2': 1, 'Pd-C1': 0.5, 'Pd-C2': 0.5, 'C1-C2': 2 }, lpSpec: { ...LP_KET, ...CL3_FREE, ow2: { tet: ['C2', 'Hw2'], k: 0 }, ow3: { tet: ['C2', 'Hw2'], k: 1 } }, q, arrows: ['r1', 'r2'], notes: pdNote('Pd(II) · 16 e⁻'), ep: ep[1],
      text: '烯醇并不离开 Pd，而是在原处重新插入：H 回到 C1、Pd 改连到 C2（同位素标记表明酮中的 H 不来自溶剂）。',
    },
    {
      title: '过渡态（重新插入‡）', ts: true, pos: F[i0 + 2], bonds: { 'Pd-H2': 0.5, 'C1-H2': 0.5, 'Pd-C1': 0.25, 'Pd-C2': 0.75, 'C1-C2': 1.5 }, lpSpec: { ...LP_ALKYL, ...CL3_FREE }, q: { Pd: 'δ−', Cl3: '−', Ox: '+' }, arrows: ['r1', 'r2'], notes: pdNote('Pd(II)'), ep: ep[2],
      text: 'Pd–H 对 C=C 的迁移插入，这次 H 加到末端碳上。',
    },
    {
      title: 'α-羟烷基钯 Pd–C(OH)Me₂', pos: F[i0 + 3], bonds: { 'Pd-H2': 0, 'C1-H2': 1, 'Pd-C1': 0, 'Pd-C2': 1, 'C1-C2': 1 }, lpSpec: { ...LP_ALKYL, cl31: { away: 'Pd', ang: 70.5, az: 0 }, cl32: { away: 'Pd', ang: 70.5, az: 120 }, cl33: { away: 'Pd', ang: 70.5, az: 240 }, cl3d: { toward: 'Hw2' } }, q, arrows: ['e1', 'e2', 'e3'], notes: pdNote('Pd(II) · 14 e⁻'), ep: ep[3],
      text: 'O 上的孤对电子推动 C=O 形成，Pd–C 键的电子对留给 Pd；O–H 质子被 Cl⁻ 带走。',
    },
    {
      title: '过渡态（生成酮、Pd 还原‡）', ts: true, pos: F[i0 + 4], bonds: { 'Pd-C2': 0.5, 'C2-Ow': 1.5, 'Ow-Hw2': 0.5, 'Cl3-Hw2': 0.5 }, lp: { cl3d: 0.5 }, lpSpec: { ...LP_KET, cl3d: { toward: 'Hw2' } }, q: { Pd: '−', Cl3: 'δ−', Ox: '+' }, arrows: ['e1', 'e2', 'e3'], notes: pdNote('Pd(II) → Pd(0)'), ep: ep[4],
      text: 'Pd(II) 得到两个电子，被还原为 Pd(0)。',
    },
    {
      title: '丙酮 + Pd(0) + HCl', pos: F[i0 + 5], bonds: { 'Pd-C2': 0, 'C2-Ow': 2, 'Ow-Hw2': 0, 'Cl3-Hw2': 1 }, lp: { cl3d: 0 }, lpSpec: { ...LP_KET, ...CL3_HCL }, q: { Pd: '2−', Ox: '+' }, notes: pdNote('Pd(0) · d¹⁰ · 14 e⁻'), ep: 1,
      text: '得到甲基酮（Markovnikov 产物，本例丙酮；1-癸烯得到 2-癸酮）。Pd(0) 被 CuCl₂ 氧化回 Pd(II)，生成的 CuCl 再被 O₂ 氧化（见催化循环图）：总反应只消耗 O₂。',
    },
  ];
}
const tailCycle = (first: { label: string; e: number }, ep: number[]) => ({
  title: '催化循环（Catalytic cycle）',
  nodes: [
    { id: 'pi', label: first.label, ox: 'Pd(II)', e: first.e, ep: 0 },
    { id: 'alk', label: 'β-羟烷基钯（三配位）', ox: 'Pd(II)', e: 14, ep: ep[0] },
    { id: 'h', label: 'H–Pd(烯醇)', ox: 'Pd(II)', e: 16, ep: ep[1] },
    { id: 'oh', label: 'Pd–C(OH)Me₂', ox: 'Pd(II)', e: 14, ep: ep[2] },
    { id: 'pd0', label: 'Pd(0)', ox: 'Pd(0)', e: 14, ep: ep[3] },
  ],
  steps: [first.label.includes('OH') ? '顺式迁移插入' : '水进攻（反式）、Cl⁻ 解离', 'β-H 消除', '重新插入', '生成酮', '2 CuCl₂ 再氧化（+ 2 Cl⁻ + 烯烃 + H₂O）；CuCl + O₂ 再生 CuCl₂'],
});

/* anti keyframes */
const KA: Keyframe[] = [
  {
    title: '[PdCl₃(丙烯)]⁻ π 络合物 + H₂O', pos: FA[0], q: { Pd: '−' }, arrows: ['a1', 'a2', 'a3', 'a4'], orbs: ['dcd'], notes: pdNote('Pd(II) · d⁸ · 16 e⁻'), ep: 0,
    text: 'Pd(II) 与烯烃形成 π 络合物，烯烃被活化而带部分正电荷。高 [Cl⁻] 时，溶液中的水从 Pd 的对面进攻取代较多的 C2（Markovnikov），同时把质子交给另一分子水。',
    orb: 'Dewar–Chatt–Duncanson 模型（定性示意）：烯烃 π 电子给予 Pd 的空 d 轨道，Pd 的满 d 轨道反馈到 π*。对 Pd(II) 来说给予为主，所以配位后的烯烃缺电子，可被水进攻。',
  },
  {
    title: '过渡态 1（TS1‡，反式羟基钯化）', ts: true, pos: FA[1], bonds: { 'C2-Ow': 0.5, 'Pd-C1': 0.75, 'Pd-C2': 0.25, 'C1-C2': 1.5, 'Ow-Hw1': 0.5, 'Ox-Hw1': 0.5 }, lp: { ow1: 0.5, ow3: 0.5, ox1: 0.5 }, q: { Pd: 'δ−', Ow: 'δ+' }, arrows: ['a1', 'a2', 'a3', 'a4'], orbs: ['dcd'], notes: pdNote('Pd(II)'), ep: 0.1,
    text: '存在争议：高 [Cl⁻] 下多数证据支持外层水的反式进攻；低 [Cl⁻] 下可能是配位 OH 的顺式插入（见影响因素）。图中把进攻和失去质子画成一步。',
  },
  {
    title: 'β-羟烷基钯（σ 络合物）', pos: FA[2], bonds: { 'C2-Ow': 1, 'Pd-C1': 1, 'Pd-C2': 0, 'C1-C2': 1, 'Ow-Hw1': 0, 'Ox-Hw1': 1 }, lp: { ow1: 0, ow3: 1, ox1: 0 }, lpSpec: LP_ALKYL, q: { Pd: '2−', Ox: '+' }, arrows: ['d1'], notes: pdNote('Pd(II) · 16 e⁻'), ep: 0.2,
    text: 'Pd 与 OH 加在原双键的两侧（反式加成）。β-H 消除需要 Pd 上有一个顺式空位，所以先解离一个 Cl⁻。',
  },
  {
    title: '过渡态 2（TS2‡，Cl⁻ 解离、C–C 旋转）', ts: true, pos: FA[3], bonds: { 'Pd-Cl3': 0.5 }, lp: { cl3d: 0.5 }, lpSpec: LP_ALKYL, q: { Pd: '2−', Ox: '+' }, arrows: ['d1'], notes: pdNote('Pd(II)'), ep: 0.3,
    text: '同时 C1–C2 键旋转，使 C2 上的 H 与 Pd 处于同侧、同一平面。',
  },
  {
    title: '三配位烷基钯（β-H 消除构象）', pos: FA[4], bonds: { 'Pd-Cl3': 0 }, lp: { cl3d: 1 }, lpSpec: { ...LP_ALKYL, ...CL3_FREE }, q: { Pd: '−', Cl3: '−', Ox: '+' }, arrows: ['b1', 'b2'], orbs: ['bh'], notes: pdNote('Pd(II) · 14 e⁻'), ep: 0.4,
    text: 'Pd 上空出的位置正对 C2–H。',
    orb: 'C2–H σ 电子进入 Pd 在空位方向的空 d 轨道（定性示意），这是 β-H 消除的轨道要求：Pd、C1、C2、H 四原子共平面且 H 与 Pd 同侧。',
  },
  ...tailKF(FA, 5, [0.5, 0.6, 0.7, 0.8, 0.9], LP_ALKYL),
];
const PA = [
  { id: 'R', x: 0, E: 0.55, type: 'R' as const, label: 'π 络合物 + H₂O' },
  { id: 'TS1', x: 0.1, E: 0.86, type: 'TS' as const, label: 'TS1‡（羟基钯化，决速）' },
  { id: 'I1', x: 0.2, E: 0.42, type: 'I' as const, label: 'β-羟烷基钯' },
  { id: 'TS2', x: 0.3, E: 0.6, type: 'TS' as const, label: 'TS2‡' },
  { id: 'I2', x: 0.4, E: 0.52, type: 'I' as const, label: '三配位' },
  { id: 'TS3', x: 0.5, E: 0.66, type: 'TS' as const, label: 'TS3‡' },
  { id: 'I3', x: 0.6, E: 0.44, type: 'I' as const, label: 'H–Pd(烯醇)' },
  { id: 'TS4', x: 0.7, E: 0.58, type: 'TS' as const, label: 'TS4‡' },
  { id: 'I4', x: 0.8, E: 0.36, type: 'I' as const, label: 'Pd–C(OH)Me₂' },
  { id: 'TS5', x: 0.9, E: 0.55, type: 'TS' as const, label: 'TS5‡' },
  { id: 'P', x: 1, E: 0.08, type: 'P' as const, label: '酮 + Pd(0)' },
];

/* syn keyframes */
const KS: Keyframe[] = [
  {
    title: '[PdCl₂(OH)(丙烯)]⁻（低 [Cl⁻]）', pos: FS[0], q: { Pd: '−', Cl3: '−', Ox: '+' }, lpSpec: { ow2: { tet: ['Hw2', 'Pd'], k: 0 }, ow3: { tet: ['Hw2', 'Pd'], k: 1 }, ...CL3_FREE }, arrows: ['s1', 's2'], orbs: ['dcd'], notes: pdNote('Pd(II) · d⁸ · 16 e⁻'), ep: 0,
    text: '低 [Cl⁻] 时，配位的水失去质子成为 Pd–OH，与烯烃处于顺式位置（H₃O⁺ 和 Cl⁻ 已在溶液中）。',
    orb: 'Dewar–Chatt–Duncanson 模型（定性示意）：烯烃 π 给予 Pd 的空 d 轨道，Pd 满 d 轨道反馈到 π*。',
  },
  {
    title: '过渡态（TS1‡，顺式迁移插入）', ts: true, pos: FS[1], bonds: { 'Pd-Ow': 0.5, 'C2-Ow': 0.5, 'Pd-C1': 0.75, 'Pd-C2': 0.25, 'C1-C2': 1.5 }, lpSpec: { ow2: { tet: ['Hw2', 'C2'], k: 0 }, ow3: { tet: ['Hw2', 'C2'], k: 1 }, ...CL3_FREE }, q: { Pd: 'δ−', Cl3: '−', Ox: '+' }, arrows: ['s1', 's2'], orbs: ['dcd'], notes: pdNote('Pd(II)'), ep: 0.12,
    text: '存在争议：OH 从 Pd 迁移到 C2，Pd 与 OH 加在双键同侧（顺式）。四中心过渡态。',
  },
  {
    title: 'β-羟烷基钯（顺式加成产物）', pos: FS[2], bonds: { 'Pd-Ow': 0, 'C2-Ow': 1, 'Pd-C1': 1, 'Pd-C2': 0, 'C1-C2': 1 }, lpSpec: { ...LP_ALKYL, ...CL3_FREE }, q: { Pd: '−', Cl3: '−', Ox: '+' }, notes: pdNote('Pd(II) · 14 e⁻'), ep: 0.26,
    text: '插入后 Pd 上直接留下一个空位，不需要先解离 Cl⁻。',
  },
  {
    title: 'C1–C2 旋转', pos: FS[3], lpSpec: { ...LP_ALKYL, ...CL3_FREE }, q: { Pd: '−', Cl3: '−', Ox: '+' }, notes: pdNote('Pd(II) · 14 e⁻'), ep: 0.33,
    text: '单键旋转（构象变化，不是基元反应步骤），使 C2–H 转到与 Pd 同侧、同一平面。',
  },
  {
    title: '三配位烷基钯（β-H 消除构象）', pos: FS[4], lpSpec: { ...LP_ALKYL, ...CL3_FREE }, q: { Pd: '−', Cl3: '−', Ox: '+' }, arrows: ['b1', 'b2'], orbs: ['bh'], notes: pdNote('Pd(II) · 14 e⁻'), ep: 0.4,
    text: '与反式路径汇合：此后的步骤完全相同。',
    orb: 'C2–H σ 电子进入 Pd 空位方向的空 d 轨道（定性示意）。',
  },
  ...tailKF(FS, 5, [0.5, 0.6, 0.7, 0.8, 0.9], LP_ALKYL),
];
const PS = [
  { id: 'R', x: 0, E: 0.5, type: 'R' as const, label: 'Pd–OH π 络合物' },
  { id: 'TS1', x: 0.12, E: 0.86, type: 'TS' as const, label: 'TS1‡（插入，决速）' },
  { id: 'I2', x: 0.4, E: 0.52, type: 'I' as const, label: '三配位' },
  ...PA.slice(5),
];

const SYN: Partial<ReactionBody> = {
  equation: '低 [Cl⁻]：[PdCl₂(OH)(丙烯)]⁻ → 顺式迁移插入 → … → 丙酮 + Pd(0)（Pd(0) 由 CuCl₂ / O₂ 再氧化）',
  bonds: bondsFor(true),
  lps: lpsFor(true),
  keyframes: KS,
  profile: { points: PS },
  cycle: tailCycle({ label: 'PdCl₂(OH)(烯烃)⁻', e: 16 }, [0.26, 0.6, 0.8, 0.95]),
};

const rx: Reaction = {
  id: 'wacker',
  module: 'oxidation',
  netCharge: -1,
  equation: '丙烯 + H₂O →（PdCl₂ 催化，CuCl₂ / O₂ 再氧化）丙酮；图中用丙烯代替 1-癸烯（1-癸烯 → 2-癸酮）',
  view: { target: [0.6, 0, 1.4], dir: [0.45, 0.75, 0.5], dist: 17 },
  atoms: ATOMS,
  bonds: bondsFor(false),
  centers,
  lps: lpsFor(false),
  orbitals: ORBITALS,
  arrows: ARROWS,
  keyframes: KA,
  profile: { points: PA },
  cycle: tailCycle({ label: 'PdCl₃(烯烃)⁻', e: 16 }, [0.4, 0.6, 0.8, 0.95]),
  factors: [
    {
      id: 'path', label: '羟基钯化方式（存在争议）', def: 0,
      options: [
        { label: '高 [Cl⁻]：外层水反式进攻（本例）', variant: '', text: '水从 Pd 对面进攻配位的烯烃，Pd 与 OH 反式加成；之后需先解离 Cl⁻ 才能 β-H 消除。动力学速率与 [Cl⁻]² 成反比（示意）。' },
        { label: '低 [Cl⁻]：顺式迁移插入', variant: 'syn', text: 'Pd–OH 对烯烃顺式插入（内层机理）。两条路径的产物相同，只有用氘代烯烃等立体探针才能区分；哪种条件下走哪条路至今仍有讨论。' },
      ],
    },
    {
      id: 'reox', label: '再氧化剂（Re-oxidant）', def: 0,
      options: [
        { label: 'CuCl₂ / O₂（本例）', text: 'Cu(II) 把 Pd(0) 氧化回 Pd(II)，O₂ 再把 Cu(I) 氧化为 Cu(II)；Pd 和 Cu 都只需催化量。' },
        { label: '对苯醌（BQ）', text: '苯醌直接氧化 Pd(0)，自身被还原为氢醌，适合实验室条件。' },
        { label: '无再氧化剂', text: 'Pd(0) 以钯黑析出，PdCl₂ 必须用化学计量。' },
      ],
    },
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '末端烯烃（本例）', text: '水进攻取代较多的内碳（Markovnikov），得到甲基酮。' },
        { label: '1,2-二取代内烯烃', dE: { TS1: 0.12 }, text: '配位和进攻都更慢，且两种区域选择性的酮混合（示意）。' },
        { label: '乙烯（工业 Wacker 法）', text: '得到乙醛：这是 Wacker 法的原始工业应用。' },
      ],
    },
  ],
  caveats: [
    '用丙烯代替 1-癸烯；高 [Cl⁻] 路径用 [PdCl₃(烯烃)]⁻ 表示，Pd 周围几何为示意。',
    'η²-烯烃配位画成两根半键（虚线），不表示正在成键。',
    '外层进攻与失去质子、生成酮与 Pd 还原分别画成一步；β-H 消除–重新插入的顺序按主流教材写法。',
    '价电子数按离子法：Pd(II) d⁸ + 每个二电子配体 2 e⁻。',
  ],
  variantFactor: 'path',
  variants: { syn: SYN },
};
export default rx;
