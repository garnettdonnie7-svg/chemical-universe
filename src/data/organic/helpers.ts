// Shared builders for reaction data files (geometry of common fragments, standard orbitals).
import type { BondDef, LpDef, LpMode, Lobe, Vec3 } from '../../engine/types.ts';
import { D2R, bent, tet3, vfrom, vmul, vnorm, vadd } from '../../engine/geom.ts';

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

/** alkyl substituents grown from a centre (Me, Et, Pr chains with hydrogens) */
export const SUBST = (() => {
  const X: Vec3 = [1, 0, 0];
  const N: Record<string, number> = { Me: 1, Et: 2, Pr: 3 };
  const sd = (th: number, ph: number): Vec3 => [Math.cos(th * D2R), Math.sin(th * D2R) * Math.cos(ph * D2R), Math.sin(th * D2R) * Math.sin(ph * D2R)];
  function grow(p: Record<string, Vec3>, id: string, at: Vec3, u: Vec3, kind: 'H' | 'Me' | 'Et' | 'Pr', L0?: number) {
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
      const t = tet3(dir, X, 90);
      if (k < n) {
        p[id + 'h' + ++h] = vfrom(pos, t[1], 1.09);
        p[id + 'h' + ++h] = vfrom(pos, t[2], 1.09);
        pos = vfrom(pos, t[0], 1.53);
        dir = t[0];
      } else t.forEach((d) => (p[id + 'h' + ++h] = vfrom(pos, d, 1.09)));
    }
  }
  function atoms(id: string, kind: 'H' | 'Me' | 'Et' | 'Pr') {
    if (kind === 'H') return [{ id, el: 'H' }];
    const n = N[kind];
    const L = [];
    for (let k = 1; k <= n; k++) L.push({ id: id + k, el: 'C' });
    for (let h = 1; h <= 2 * n + 1; h++) L.push({ id: id + 'h' + h, el: 'H' });
    return L;
  }
  function bonds(center: string, id: string, kind: 'H' | 'Me' | 'Et' | 'Pr'): BondDef[] {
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
