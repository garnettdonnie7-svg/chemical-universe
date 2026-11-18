// Shared builders for reaction data files (geometry of common fragments, standard orbitals).
import type { BondDef, LpDef, LpMode, Lobe, Vec3 } from '../../engine/types.ts';
import { D2R, basis, bent, fill1, fill2, tet3, vadd, vcross, vdot, vfrom, vlen, vlerp, vmul, vnorm, vsub } from '../../engine/geom.ts';

/** three tetrahedral lone pairs on a terminal atom, pointing away from `from` */
export const lp3 = (atom: string, from: string, hint: Vec3 = [0, 0, 1]): LpDef[] =>
  [0, 120, 240].map((az, i) => ({ id: `${atom}L${i + 1}`, atom, away: from, ang: 70.5, az, hint }));
/** the same three lone pairs re-pointed away from another atom (for lpSpec) */
export const lp3Spec = (atom: string, from: string, hint: Vec3 = [0, 0, 1]): Record<string, LpMode> => {
  const o: Record<string, LpMode> = {};
  [0, 120, 240].forEach((az, i) => {
    o[`${atom}L${i + 1}`] = { away: from, ang: 70.5, az, hint };
  });
  return o;
};

/** p orbital (two lobes along ±y) */
export const pz = (at: string, ph: 1 | -1, len: number, w: number): Lobe[] => [
  { at, dir: [0, 1, 0], len, w, ph },
  { at, dir: [0, -1, 0], len, w, ph: -ph as 1 | -1 },
];

/** methyl hydrogens on carbon C bonded along direction d from its parent */
export const methylH = (C: Vec3, d: Vec3, pre: string, hint: Vec3 = [0, 0, 1]): Record<string, Vec3> => {
  const o: Record<string, Vec3> = {};
  tet3(d, hint).forEach((h, k) => {
    o[pre + (k + 1)] = vfrom(C, h, 1.09);
  });
  return o;
};

/* ---------- benzene ring in the xz plane (normal +y), C1 on +x ---------- */
export const RING = (() => {
  const R = 1.39;
  const ang = (k: number) => (k - 1) * 60 * D2R;
  const rh = (k: number): Vec3 => [Math.cos(ang(k)), 0, Math.sin(ang(k))];
  const Cp = (k: number): Vec3 => vmul(rh(k), R);
  const tan = (k: number): Vec3 => [-Math.sin(ang(k)), 0, Math.cos(ang(k))];
  const ringBonds = (kek: number[]): BondDef[] => [1, 2, 3, 4, 5, 6].map((k) => ({ a: 'C' + k, b: 'C' + ((k % 6) + 1), o: kek[k - 1], ref: '@ring' }));
  return { R, rh, Cp, tan, ringBonds, dUp: vnorm([0.577, 0.816, 0]) as Vec3, dDn: vnorm([0.577, -0.816, 0]) as Vec3 };
})();

/* ---------- electrophilic aromatic substitution kit ---------- */
export const AR = (() => {
  const { rh, Cp, ringBonds, dDn } = RING;
  const C1 = Cp(1);
  const ring = (hs: number[]) => {
    const p: Record<string, Vec3> = {};
    for (let k = 1; k <= 6; k++) p['C' + k] = Cp(k);
    hs.forEach((k) => {
      p['H' + k] = vfrom(Cp(k), rh(k), 1.08);
    });
    return p;
  };
  const atoms = (hs: number[]) => [1, 2, 3, 4, 5, 6].map((k) => ({ id: 'C' + k, el: 'C' })).concat(hs.map((k) => ({ id: 'H' + k, el: 'H' })));
  const bonds = (hs: number[]): BondDef[] => ringBonds([2, 1, 2, 1, 2, 1]).concat(hs.map((k) => ({ a: 'C' + k, b: 'H' + k, o: 1 })));
  const HOMO = [2, 1, -1, -2, -1, 1];
  const orb = {
    homo: () => ({
      id: 'homo',
      lobes: HOMO.flatMap((c, i) => pz('C' + (i + 1), Math.sign(c) as 1 | -1, 0.5 + 0.32 * Math.abs(c), 0.42 + 0.12 * Math.abs(c))),
      nodes: [{ at: '@ring', normal: [1, 0, 0] as Vec3, r: 1.9 }],
    }),
    wh: () => ({ id: 'wh', lobes: [2, 3, 4, 5, 6].flatMap((k) => pz('C' + k, 1, 0.95, 0.6)) }),
    aro: () => ({ id: 'aro', lobes: [1, 2, 3, 4, 5, 6].flatMap((k) => pz('C' + k, 1, 0.95, 0.6)) }),
    ch: (H: string) => ({ id: 'ch', lobes: [{ between: [ 'C1', H ] as [string, string], w: 0.5, ph: 1 as const }, ...pz('C2', -1, 0.85, 0.55), ...pz('C6', -1, 0.85, 0.55)] }),
  };
  const H1: [Vec3, Vec3, Vec3] = [vfrom(C1, [1, 0, 0], 1.08), vfrom(C1, vnorm([0.86, -0.5, 0]), 1.09), vfrom(C1, dDn, 1.1)];
  return {
    C1,
    ring,
    atoms,
    bonds,
    orb,
    H1,
    centers: { ring: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'], pd: ['C2', 'C3', 'C4', 'C5', 'C6'] },
    wh: { 'C1-C2': 1, 'C2-C3': 1.5, 'C3-C4': 1.5, 'C4-C5': 1.5, 'C5-C6': 1.5 },
    kek: { 'C1-C2': 2, 'C2-C3': 1, 'C3-C4': 2, 'C4-C5': 1, 'C5-C6': 2 },
    qW: { '@pd': '+', C2: 'δ+', C4: 'δ+', C6: 'δ+' } as Record<string, string>,
    whText: 'C1 变为 sp³，脱离共轭；C2–C6 五个 p 轨道组成戊二烯基正离子 π 体系（4 个 π 电子），正电荷主要在 C2、C4、C6。p 轨道画成上叶同相，只表示连续重叠。',
    chText: 'C1–H σ 键与相邻 C2、C6 的 p 轨道几乎平行（超共轭），σ 电子能顺利流入环 π 体系，所以去质子化很容易。',
    aroText: '六个 p 轨道重新形成连续的芳香 π 体系（6 个 π 电子），这一稳定化使反应走取代而不是加成。',
  };
})();

/* ---------- HSO4- base (rigid, oriented so its O points at the ring H on C1) ---------- */
export const BISULF = (() => {
  const Y: Vec3 = [0, 1, 0];
  const Z: Vec3 = [0, 0, 1];
  const a = vmul(RING.dDn, -1);
  const sDir = bent(a, Z, 115);
  const T: Record<string, Vec3> = { Ob: [0, 0, 0] };
  T.Sb = vmul(sDir, 1.5);
  const td = tet3(sDir, Y);
  T.Oc = vfrom(T.Sb, td[0], 1.43);
  T.Od = vfrom(T.Sb, td[1], 1.43);
  T.Oe = vfrom(T.Sb, td[2], 1.57);
  T.He = vfrom(T.Oe, bent(vnorm([T.Sb[0] - T.Oe[0], T.Sb[1] - T.Oe[1], T.Sb[2] - T.Oe[2]]), Y, 108), 0.97);
  return {
    at: (Ob: Vec3) => {
      const o: Record<string, Vec3> = {};
      for (const k in T) o[k] = vadd(Ob, T[k]);
      return o;
    },
    atoms: [
      { id: 'Ob', el: 'O' },
      { id: 'Sb', el: 'S' },
      { id: 'Oc', el: 'O' },
      { id: 'Od', el: 'O' },
      { id: 'Oe', el: 'O' },
      { id: 'He', el: 'H' },
    ],
    bonds: [
      { a: 'Ob', b: 'H1', o: 0 },
      { a: 'Sb', b: 'Ob', o: 1 },
      { a: 'Sb', b: 'Oc', o: 2 },
      { a: 'Sb', b: 'Od', o: 2 },
      { a: 'Sb', b: 'Oe', o: 1 },
      { a: 'Oe', b: 'He', o: 1 },
    ] as BondDef[],
    lps: [
      { id: 'obN', atom: 'Ob', toward: 'H1' },
      { id: 'ob2', atom: 'Ob', tet: ['Sb', 'H1'], k: 0 },
      { id: 'ob3', atom: 'Ob', tet: ['Sb', 'H1'], k: 1 },
      { id: 'oc1', atom: 'Oc', away: 'Sb', ang: 60, az: 0, hint: Y },
      { id: 'oc2', atom: 'Oc', away: 'Sb', ang: 60, az: 180, hint: Y },
      { id: 'od1', atom: 'Od', away: 'Sb', ang: 60, az: 0, hint: Y },
      { id: 'od2', atom: 'Od', away: 'Sb', ang: 60, az: 180, hint: Y },
      { id: 'oe1', atom: 'Oe', tet: ['Sb', 'He'], k: 0 },
      { id: 'oe2', atom: 'Oe', tet: ['Sb', 'He'], k: 1 },
    ] as LpDef[],
  };
})();

/**
 * MX3 unit: centre M with three ligands. a = direction from M toward a fourth ligand;
 * m = 0 trigonal planar, 1 tetrahedral (ligands bent away from a). ids = [M, X1, X2, X3].
 */
export function MX3(M: Vec3, a: Vec3, m: number, ids: string[], d: number): Record<string, Vec3> {
  const [U, V, W] = basis(vmul(vnorm(a), -1), [0.2, 1, 0.3]);
  const s8 = Math.sqrt(8 / 9);
  const o: Record<string, Vec3> = { [ids[0]]: M };
  for (let k = 0; k < 3; k++) {
    const g = 120 * k * D2R;
    const sl = vadd(vmul(V, Math.cos(g)), vmul(W, Math.sin(g)));
    o[ids[k + 1]] = vfrom(M, vlerp(sl, vadd(vmul(U, 1 / 3), vmul(sl, s8)), m), d);
  }
  return o;
}

/* ---------- AlCl3 Lewis acid bound (or not yet bound) to a halogen Cl0 ---------- */
export const AL = (() => {
  const ids = ['Al', 'Cx1', 'Cx2', 'Cx3'];
  return {
    /** Cl0 position, e = direction Cl0 -> Al, d = Cl0···Al distance, m = pyramidalisation of AlCl3 */
    grp: (Cl: Vec3, e: Vec3, d: number, m: number) => ({ Cl0: Cl, ...MX3(vfrom(Cl, e, d), vmul(vnorm(e), -1), m, ids, 2.12) }),
    ids,
    atoms: [{ id: 'Cl0', el: 'Cl' }, { id: 'Al', el: 'Al' }, { id: 'Cx1', el: 'Cl' }, { id: 'Cx2', el: 'Cl' }, { id: 'Cx3', el: 'Cl' }],
    bonds: [{ a: 'Cl0', b: 'Al', o: 0 }, { a: 'Al', b: 'Cx1', o: 1 }, { a: 'Al', b: 'Cx2', o: 1 }, { a: 'Al', b: 'Cx3', o: 1 }] as BondDef[],
    lps: (): LpDef[] => [...lp3('Cx1', 'Al'), ...lp3('Cx2', 'Al'), ...lp3('Cx3', 'Al')],
  };
})();

/** XH2 group (NH2⁻, H2O, ...): heavy atom at O, its two H lean away from T (so its lone pair points at T) */
export function XH2(O: Vec3, T: Vec3, ids: [string, string, string], d = 1.01, roll = 0): Record<string, Vec3> {
  const t = tet3(vnorm([O[0] - T[0], O[1] - T[1], O[2] - T[2]]), [0, 1, 0], roll);
  return { [ids[0]]: O, [ids[1]]: vfrom(O, t[0], d), [ids[2]]: vfrom(O, t[1], d) };
}

/** π* (LUMO) coefficients of a nitro/halo-arene used for SNAr-type attack (C1..C6), qualitative */
export const SNAR_LUMO = [2, -1, -1, 2, -1, -1];

/** positions part-way between two frames (atoms missing from B keep their A position) */
export const avgPos = (A: Record<string, Vec3>, B: Record<string, Vec3>, t: number): Record<string, Vec3> => {
  const o: Record<string, Vec3> = {};
  for (const k in A) o[k] = B[k] ? vlerp(A[k], B[k], t) : A[k];
  return o;
};

/* ---------- allyl skeleton C1=C2–C3(H)–C4H3 in the xy plane, π normal along z ---------- */
export const ALLYL = (() => {
  const dl = vnorm([-0.883, -0.469, 0]);
  const dr = vnorm([0.883, -0.469, 0]);
  const rot = (v: Vec3, deg: number): Vec3 => {
    const a = deg * D2R;
    const c = Math.cos(a);
    const s = Math.sin(a);
    return [v[0] * c - v[1] * s, v[0] * s + v[1] * c, v[2]];
  };
  const s1: [Vec3, Vec3] = [rot(vmul(dl, -1), 120), rot(vmul(dl, -1), -120)]; // C1 slots: upper-left, lower
  const s3: [Vec3, Vec3] = [rot(vmul(dr, -1), -120), rot(vmul(dr, -1), 120)]; // C3 slots: upper-right (C4), lower (H3)
  /* substituent directions at a carbon bonded along -uIn; m = sp3 character (0 planar, 1 tetrahedral);
     f = face (±z) of the fourth substituent X when sp3 */
  function subs(uIn: Vec3, f: number, m: number, slots: [Vec3, Vec3]) {
    const t = tet3(uIn, [0, 0, f], 0);
    const first = vdot(t[1], slots[0]) > vdot(t[2], slots[0]);
    const ta = first ? t[1] : t[2];
    const tb = first ? t[2] : t[1];
    return { X: t[0], a: vnorm(vlerp(slots[0], ta, m)), b: vnorm(vlerp(slots[1], tb, m)) };
  }
  /** L1/L3: C1–C2 / C2–C3 lengths; m1/m3: sp3 character of C1/C3; f1/f3: face of the 4th group */
  function build(o: { L1: number; L3: number; f1: number; m1: number; f3: number; m3: number }) {
    const p: Record<string, Vec3> = { C2: [0, 0, 0], H2: [0, 1.08, 0] };
    p.C1 = vmul(dl, o.L1);
    p.C3 = vmul(dr, o.L3);
    const a = subs(dl, o.f1, o.m1, s1);
    p.H1a = vfrom(p.C1, a.a, 1.09);
    p.H1b = vfrom(p.C1, a.b, 1.09);
    const b = subs(dr, o.f3, o.m3, s3);
    p.C4 = vfrom(p.C3, b.a, 1.51);
    p.H3 = vfrom(p.C3, b.b, 1.09);
    tet3(b.a, [0, 0, 1], 0).forEach((d, k) => (p['H4' + (k + 1)] = vfrom(p.C4, d, 1.09)));
    return { p, X1: a.X, X3: b.X };
  }
  const atoms = [
    ...['C1', 'C2', 'C3', 'C4'].map((id) => ({ id, el: 'C' })),
    ...['H1a', 'H1b', 'H2', 'H3', 'H41', 'H42', 'H43'].map((id) => ({ id, el: 'H' })),
  ];
  const bonds = (o12: number, o23: number): BondDef[] => [
    { a: 'C1', b: 'C2', o: o12, ref: 'C3' }, { a: 'C2', b: 'C3', o: o23, ref: 'C1' }, { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
    { a: 'C3', b: 'H3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'H41', o: 1 }, { a: 'C4', b: 'H42', o: 1 }, { a: 'C4', b: 'H43', o: 1 },
  ];
  return { build, atoms, bonds, subs, dl, dr, s1, s3 };
})();

/**
 * Two-carbon alkene core for addition reactions: Ca (left, at -L) = Cb (right, at the origin) on
 * the x axis, molecular plane xz, π normal +y. For each carbon m = sp3 character (0 trigonal,
 * 1 tetrahedral) and f = face (+1 / -1 along y) of the group being added. Returns the carbon
 * positions, the two remaining substituent directions of each carbon (a1/b1 point to the back,
 * -z; a2/b2 to the front, +z) and the direction aX / bX of the added group.
 */
export function alkenePair(L: number, ma: number, fa: number, mb: number, fb: number) {
  // built with the π normal along z (ALLYL convention), then rotated so that it lies along y
  const r = (v: Vec3): Vec3 => [v[0], v[2], -v[1]];
  const rz = (v: Vec3, deg: number): Vec3 => {
    const a = deg * D2R;
    return [v[0] * Math.cos(a) - v[1] * Math.sin(a), v[0] * Math.sin(a) + v[1] * Math.cos(a), v[2]];
  };
  const sa = ALLYL.subs([-1, 0, 0], fa, ma, [rz([1, 0, 0], 120), rz([1, 0, 0], -120)]);
  const sb = ALLYL.subs([1, 0, 0], fb, mb, [rz([-1, 0, 0], -120), rz([-1, 0, 0], 120)]);
  return { Ca: [-L, 0, 0] as Vec3, Cb: [0, 0, 0] as Vec3, a1: r(sa.a), a2: r(sa.b), aX: r(sa.X), b1: r(sb.a), b2: r(sb.b), bX: r(sb.X) };
}

/** alkyl substituents grown from a centre (Me, Et, Pr chains with hydrogens) */
export const SUBST = (() => {
  const X: Vec3 = [1, 0, 0];
  const N: Record<string, number> = { Me: 1, Et: 2, Pr: 3, Bu: 4 };
  const sd = (th: number, ph: number): Vec3 => [Math.cos(th * D2R), Math.sin(th * D2R) * Math.cos(ph * D2R), Math.sin(th * D2R) * Math.sin(ph * D2R)];
  /** roll: rotation (deg) of each chain carbon's substituents about the incoming bond, measured from `hint`;
      the defaults (roll 90, hint +x) give the original conformation */
  function grow(p: Record<string, Vec3>, id: string, at: Vec3, u: Vec3, kind: 'H' | 'Me' | 'Et' | 'Pr' | 'Bu', L0?: number, roll = 90, hint: Vec3 = X) {
    if (kind === 'H') {
      p[id] = vfrom(at, u, L0 ?? 1.09);
      return;
    }
    const n = N[kind];
    let pos = vfrom(at, u, L0 ?? 1.53);
    let dir = vnorm(u);
    let h = 0;
    for (let k = 1; k <= n; k++) {
      p[id + k] = pos;
      const t = tet3(dir, hint, roll);
      if (k < n) {
        p[id + 'h' + ++h] = vfrom(pos, t[1], 1.09);
        p[id + 'h' + ++h] = vfrom(pos, t[2], 1.09);
        pos = vfrom(pos, t[0], 1.53);
        dir = t[0];
      } else t.forEach((d) => (p[id + 'h' + ++h] = vfrom(pos, d, 1.09)));
    }
  }
  function atoms(id: string, kind: 'H' | 'Me' | 'Et' | 'Pr' | 'Bu') {
    if (kind === 'H') return [{ id, el: 'H' }];
    const n = N[kind];
    const L = [];
    for (let k = 1; k <= n; k++) L.push({ id: id + k, el: 'C' });
    for (let h = 1; h <= 2 * n + 1; h++) L.push({ id: id + 'h' + h, el: 'H' });
    return L;
  }
  function bonds(center: string, id: string, kind: 'H' | 'Me' | 'Et' | 'Pr' | 'Bu'): BondDef[] {
    if (kind === 'H') return [{ a: center, b: id, o: 1 }];
    const n = N[kind];
    const L: BondDef[] = [{ a: center, b: id + '1', o: 1 }];
    for (let k = 1; k <= n; k++) {
      if (k < n) L.push({ a: id + k, b: id + (k + 1), o: 1 });
      (k < n ? [2 * k - 1, 2 * k] : [2 * k - 1, 2 * k, 2 * k + 1]).forEach((h) => L.push({ a: id + k, b: id + 'h' + h, o: 1 }));
    }
    return L;
  }
  return { sd, grow, atoms, bonds };
})();

/**
 * Cyclohexene: C1 (left) = C2 (origin), ring carbons C6 / C3 on the back slots, C4 / C5 completing a
 * half-chair (later chair). f1 / f2 = face (±y) of the group added to C1 / C2.
 */
export function cyclohexene(L: number, m1: number, f1: number, m2: number, f2: number) {
  const g = alkenePair(L, m1, f1, m2, f2);
  const p: Record<string, Vec3> = { C1: g.Ca, C2: g.Cb };
  p.H1 = vfrom(g.Ca, g.a2, 1.09);
  p.H2 = vfrom(g.Cb, g.b2, 1.09);
  p.C6 = vfrom(g.Ca, g.a1, 1.51);
  p.C3 = vfrom(g.Cb, g.b1, 1.51);
  const D = vlen(vsub(p.C3, p.C6));
  const e = vnorm(vsub(p.C3, p.C6));
  const M = vlerp(p.C3, p.C6, 0.5);
  const w0 = vsub(M, vlerp(p.C1, p.C2, 0.5));
  const n = vnorm(vcross(e, w0));
  const w = vnorm(vcross(n, e));
  const h = 0.45;
  const B = 1.53;
  const s = Math.sqrt(B * B - 4 * h * h);
  const d = Math.sqrt(B * B - h * h - ((D - s) / 2) ** 2);
  const base = vadd(M, vmul(w, d));
  p.C4 = vadd(vadd(base, vmul(e, s / 2)), vmul(n, h));
  p.C5 = vadd(vadd(base, vmul(e, -s / 2)), vmul(n, -h));
  const hh = (c: string, a: string, b: string) => {
    const [u, v] = fill2(p[c], p[a], p[b]);
    p['H' + c.slice(1) + 'a'] = vfrom(p[c], u, 1.09);
    p['H' + c.slice(1) + 'b'] = vfrom(p[c], v, 1.09);
  };
  hh('C3', 'C2', 'C4');
  hh('C4', 'C3', 'C5');
  hh('C5', 'C4', 'C6');
  hh('C6', 'C5', 'C1');
  return { p, g };
}
export const CYHEX_ATOMS = [
  ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6'].map((id) => ({ id, el: 'C' })),
  ...['H1', 'H2', 'H3a', 'H3b', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b'].map((id) => ({ id, el: 'H' })),
];
export const cyhexBonds = (o12: number): BondDef[] => [
  { a: 'C1', b: 'C2', o: o12, ref: 'C4' }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
  { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
  ...['3', '4', '5', '6'].flatMap((k) => [{ a: 'C' + k, b: 'H' + k + 'a', o: 1 }, { a: 'C' + k, b: 'H' + k + 'b', o: 1 }]),
];

/**
 * cis-2-butene on the alkenePair core (C1 left, C2 at the origin, π normal +y): both methyls on the back slots,
 * hydrogens in front. m1 / m2 = sp3 character, f = face of the added group, rot2 = rotation (deg) of C2's
 * substituents about the C1–C2 axis (used for the stepwise, triplet pathway).
 */
export function cisButene(L: number, m1: number, m2: number, f = 1, rot2 = 0, trans = false): Record<string, Vec3> {
  const g = alkenePair(L, m1, f, m2, f);
  const Y: Vec3 = [0, 1, 0];
  const p: Record<string, Vec3> = { C1: g.Ca, C2: g.Cb };
  p.Cm1 = vfrom(g.Ca, g.a1, 1.5);
  p.H1 = vfrom(g.Ca, g.a2, 1.09);
  tet3(g.a1, Y, 30).forEach((h, k) => (p['Hm1' + (k + 1)] = vfrom(p.Cm1, h, 1.09)));
  const [sMe, sH] = trans ? [g.b2, g.b1] : [g.b1, g.b2]; // trans: C2's methyl in front instead
  p.Cm2 = vfrom(g.Cb, sMe, 1.5);
  p.H2 = vfrom(g.Cb, sH, 1.09);
  tet3(sMe, Y, 90).forEach((h, k) => (p['Hm2' + (k + 1)] = vfrom(p.Cm2, h, 1.09)));
  if (rot2) {
    const a = rot2 * D2R;
    const rx = (v: Vec3): Vec3 => [v[0], v[1] * Math.cos(a) - v[2] * Math.sin(a), v[1] * Math.sin(a) + v[2] * Math.cos(a)];
    ['Cm2', 'H2', 'Hm21', 'Hm22', 'Hm23'].forEach((k) => (p[k] = rx(p[k])));
  }
  return p;
}
export const BUTENE_ATOMS = [
  ...['C1', 'C2', 'Cm1', 'Cm2'].map((id) => ({ id, el: 'C' })),
  ...['H1', 'H2', 'Hm11', 'Hm12', 'Hm13', 'Hm21', 'Hm22', 'Hm23'].map((id) => ({ id, el: 'H' })),
];
export const buteneBonds = (o12: number): BondDef[] => [
  { a: 'C1', b: 'C2', o: o12, ref: 'Cm1' }, { a: 'C1', b: 'Cm1', o: 1 }, { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'Cm2', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
  ...['1', '2', '3'].flatMap((k) => [{ a: 'Cm1', b: 'Hm1' + k, o: 1 }, { a: 'Cm2', b: 'Hm2' + k, o: 1 }]),
];

/* ---------- geometry kit for open-chain / ring structures (oxidation module onward) ---------- */
type Pos = Record<string, Vec3>;
/** distance constraint [a, b, length] */
export type DistC = [string, string, number];
export const lerpPos = (A: Pos, B: Pos, t: number): Pos => Object.fromEntries(Object.keys(A).map((k) => [k, vlerp(A[k], B[k] ?? A[k], t)]));

/**
 * Heavy-atom relaxation: bond lengths, 1–3 distances from ideal angles (120 deg at atoms carrying a bond
 * shorter than 1.345 A, 105 deg inside `ring`, 109.5 deg otherwise, or `ang[atom]`), a soft repulsion between
 * non-bonded atoms (`rep`, default 2.7 A) and optional distance-only constraints (`extra`, e.g. partial bonds
 * of a transition state). Atoms in `fixed` do not move; atoms in `noAngle` get no angle terms.
 */
export function relax(
  start: Pos,
  bonds: DistC[],
  o: { ring?: string[]; iters?: number; extra?: DistC[]; fixed?: string[]; noAngle?: string[]; ang?: Record<string, number>; rep?: number } = {},
): Pos {
  const ring = o.ring ?? [];
  const extra = o.extra ?? [];
  const fixed = new Set(o.fixed ?? []);
  const rep = o.rep ?? 2.7;
  const p: Pos = Object.fromEntries(Object.entries(start).map(([k, v]) => [k, [...v] as Vec3]));
  const ids = Object.keys(p);
  const nb: Record<string, [string, number][]> = {};
  const dbl = new Set<string>();
  bonds.forEach(([a, b, l]) => {
    (nb[a] ??= []).push([b, l]);
    (nb[b] ??= []).push([a, l]);
    if (l < 1.345) [a, b].forEach((x) => dbl.add(x));
  });
  const cons: DistC[] = [...bonds, ...extra].map(([a, b, l]) => [a, b, l]);
  const near = new Set<string>();
  [...bonds, ...extra].forEach(([a, b]) => near.add(a + '|' + b).add(b + '|' + a));
  for (const c in nb) {
    if (o.noAngle?.includes(c)) continue;
    const L = nb[c];
    for (let i = 0; i < L.length; i++)
      for (let j = i + 1; j < L.length; j++) {
        const [a, la] = L[i];
        const [b, lb] = L[j];
        const inRing = ring.includes(c) && ring.includes(a) && ring.includes(b);
        const th = (o.ang?.[c] ?? (dbl.has(c) ? 120 : inRing ? 105 : 109.5)) * D2R;
        cons.push([a, b, Math.sqrt(la * la + lb * lb - 2 * la * lb * Math.cos(th))]);
        near.add(a + '|' + b).add(b + '|' + a);
      }
  }
  const move = (a: string, b: string, f: number, d: Vec3) => {
    const fa = fixed.has(a);
    const fb = fixed.has(b);
    if (fa && fb) return;
    const k = fa || fb ? 2 : 1;
    if (!fa) p[a] = vadd(p[a], vmul(d, f * k));
    if (!fb) p[b] = vsub(p[b], vmul(d, f * k));
  };
  for (let it = 0; it < (o.iters ?? 800); it++) {
    for (const [a, b, l] of cons) {
      const d = vsub(p[b], p[a]);
      const r = vlen(d) || 1e-6;
      move(a, b, (0.5 * (r - l)) / r, d);
    }
    for (let i = 0; i < ids.length; i++)
      for (let j = i + 1; j < ids.length; j++) {
        const a = ids[i];
        const b = ids[j];
        if (near.has(a + '|' + b)) continue;
        const d = vsub(p[b], p[a]);
        const r = vlen(d) || 1e-6;
        if (r < rep) move(a, b, (0.25 * (r - rep)) / r, d);
      }
  }
  return p;
}

/**
 * Adds hydrogens to heavy-atom positions. `hs` maps a parent atom to its hydrogen ids; `heavy` lists the
 * heavy-atom bonds of this structure (neighbour lists come from it). Directions: 3 heavy neighbours → fill1;
 * 2 heavy + 1 H → fill1 (trigonal or the 4th tetrahedral slot); 2 heavy + 2 H → fill2; 1 heavy + 3 H →
 * staggered methyl; 1 heavy + 1 H (O–H) → 107 deg off the bond, azimuth `hint`. `memo` keeps the H assignment
 * continuous from frame to frame (pass the same object for every frame of a reaction).
 */
export function addH(p: Pos, heavy: [string, string][], hs: Record<string, string[]>, memo: Record<string, Vec3>, hint: Record<string, Vec3> = {}): Pos {
  const o: Pos = { ...p };
  const nb: Record<string, string[]> = {};
  heavy.forEach(([a, b]) => {
    (nb[a] ??= []).push(b);
    (nb[b] ??= []).push(a);
  });
  for (const c in hs) {
    const H = hs[c];
    const N = (nb[c] ?? []).map((k) => p[k]);
    const len = c[0] === 'O' ? 0.97 : c[0] === 'N' ? 1.01 : 1.09;
    let dirs: Vec3[] = [];
    if (H.length === 1 && N.length >= 2) dirs = [fill1(p[c], ...N)];
    else if (H.length === 2 && N.length === 2) dirs = fill2(p[c], N[0], N[1]);
    else if (H.length === 3 && N.length === 1) {
      const d = vnorm(vsub(p[c], N[0]));
      let best = tet3(d, [0, 1, 0], 0);
      let bs = -Infinity;
      for (let r = 0; r < 120; r += 5) {
        const t = tet3(d, [0, 1, 0], r);
        const sc = t.reduce((s, x, i) => s + (memo[H[i]] ? vdot(x, memo[H[i]]) : 0), 0) - (memo[H[0]] ? 0 : Math.abs(r - 60) * 1e-3);
        if (sc > bs) [bs, best] = [sc, t];
      }
      dirs = best;
    } else if (H.length === 1 && N.length === 1) {
      const ax = vnorm(vsub(p[c], N[0]));
      const want = memo[H[0]] ?? hint[H[0]] ?? [0, 1, 0];
      dirs = [bent(ax, vsub(want, vmul(ax, vdot(want, ax))), 180 - 107)];
    } else throw new Error(`addH: unsupported centre ${c} (${N.length} heavy, ${H.length} H)`);
    if (dirs.length === 2 && memo[H[0]] && memo[H[1]] && vdot(dirs[0], memo[H[0]]) + vdot(dirs[1], memo[H[1]]) < vdot(dirs[1], memo[H[0]]) + vdot(dirs[0], memo[H[1]])) dirs = [dirs[1], dirs[0]];
    H.forEach((h, i) => {
      o[h] = vfrom(p[c], dirs[i], len);
      memo[h] = dirs[i];
    });
  }
  return o;
}
