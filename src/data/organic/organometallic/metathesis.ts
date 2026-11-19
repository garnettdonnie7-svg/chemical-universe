import type { AtomDef, BondDef, CycleDef, LpDef, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, fill1, fill2, tet3, vadd, vcross, vdot, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
/*
 * Ring-closing metathesis (Chauvin mechanism): 1,7-octadiene →（Grubbs, Ru=CH2 propagating species）cyclohexene + ethylene.
 * 14-electron active species RuCl2(L)(=CH2); L (NHC / PCy3) drawn as PMe3; Cl axial (±z), the metallacyclobutane
 * lies in the equatorial xy plane with L at 180°.
 * Steps: [2+2] (Ru=CH2 + C1=C2) → MCB1 → retro-[2+2] (ethylene leaves, Ru=C2HR) →
 *        intramolecular [2+2] (with C7=C8) → bicyclic MCB2 → retro-[2+2] (cyclohexene leaves, Ru=C8H2).
 * Alkene π-coordination before each [2+2] is folded into the cycloaddition steps.
 */
const Z: Vec3 = [0, 0, 1];
const O: Vec3 = [0, 0, 0];
const dir = (a: number): Vec3 => [Math.cos(a * D2R), Math.sin(a * D2R), 0];
const lerpV = (a: Vec3, b: Vec3, t: number): Vec3 => vadd(vmul(a, 1 - t), vmul(b, t));

/* Rodrigues rotation of p about the axis through c along k by ang degrees */
const rot = (p: Vec3, c: Vec3, k: Vec3, ang: number): Vec3 => {
  const K = vnorm(k);
  const v = vsub(p, c);
  const a = ang * D2R;
  return vadd(c, vadd(vadd(vmul(v, Math.cos(a)), vmul(vcross(K, v), Math.sin(a))), vmul(K, vdot(K, v) * (1 - Math.cos(a)))));
};
/* sp2 CH2 on C bonded to X; H in the plane spanned by C→X and hint */
const ch2 = (C: Vec3, X: Vec3, hint: Vec3): [Vec3, Vec3] => {
  const u = vnorm(vsub(X, C));
  const v = vnorm(vsub(hint, vmul(u, vdot(hint, u))));
  return [vfrom(C, vadd(vmul(u, -0.5), vmul(v, 0.866)), 1.09), vfrom(C, vadd(vmul(u, -0.5), vmul(v, -0.866)), 1.09)];
};

/* ---------- key sites (equatorial plane) ---------- */
const A1 = dir(42); // Cα site 1 (methylidene / C8)
const A2 = dir(-42); // Cα site 2 (C2)
const CA1 = vmul(A1, 1.98);
const CA2 = vmul(A2, 1.98);
const CB: Vec3 = [2.42, 0, 0]; // Cβ
const CAR1 = vmul(A1, 1.84); // Ru=C
const CAR2 = vmul(A2, 1.84);

const TILT = 40;
const PK = 0.6;
/* cyclohexane / cyclohexene ring fused at C2–C7, in the xy plane, pointing away from Ru (template hexagon, half-chair puckers) */
function ring(C2: Vec3, C7: Vec3): Pos {
  const ex = vnorm(vsub(C7, C2));
  let ey = vnorm(vcross(Z, ex));
  const mid = vmul(vadd(C2, C7), 0.5);
  if (vdot(ey, mid) < 0) ey = vmul(ey, -1);
  /* tilt the ring out of the MCB plane about C2–C7 so C3 / C6 sit on one face (cis-fused) */
  const T = TILT * D2R;
  const ez0 = vcross(ex, ey);
  const ey2 = vadd(vmul(ey, Math.cos(T)), vmul(ez0, Math.sin(T)));
  const ez = vcross(ex, ey2);
  const L = vlen2(C2, C7) / 2;
  const at = (x: number, y: number, z: number): Vec3 => vadd(vadd(vadd(mid, vmul(ex, x)), vmul(ey2, y)), vmul(ez, z));
  return { C3: at(-L - 0.72, 1.28, 0.1), C4: at(-0.76, 2.52, PK), C5: at(0.76, 2.52, -PK), C6: at(L + 0.72, 1.28, -0.1) };
}
function vlen2(a: Vec3, b: Vec3) {
  const d = vsub(a, b);
  return Math.hypot(d[0], d[1], d[2]);
}
/* ring for the closed bicyclic / product geometry, built at the MCB2 position */
const RING = ring(CA2, CB);

/* open chain: the C7=C8 vinyl swung away from C2 about the C5–C6 axis */
const vinylOpen = (a: number, b: number): Pos => {
  const ax1 = vsub(RING.C5, RING.C4);
  const r1 = (p: Vec3) => rot(p, RING.C5, ax1, a);
  const C6 = r1(RING.C6);
  const C7c = r1(CB);
  const C8c = r1(vfrom(CB, vsub(CA1, CB), 1.34));
  const ax2 = vsub(C6, RING.C5);
  return { C6, C7: rot(C7c, C6, ax2, b), C8: rot(C8c, C6, ax2, b) };
};

/* ---------- per-frame heavy-atom positions ---------- */
const shift = (o: Pos, d: Vec3): Pos => Object.fromEntries(Object.entries(o).map(([k, v]) => [k, vadd(v, d)]));
const VA = -90;
const VB = -20;
const VIN = vinylOpen(VA, VB);
/* early frames (C1 at the β site): swing C5–C8 further about the C3–C4 axis */
const W = 45;
const swing = (w: number): Pos => {
  const ax = vsub(RING.C4, RING.C3);
  const o: Pos = { C5: rot(RING.C5, RING.C4, ax, w) };
  for (const k of ['C6', 'C7', 'C8']) o[k] = rot(VIN[k], RING.C4, ax, w);
  return o;
};
/* substrate (C1..C8) in the MCB1-ready orientation, shifted outward in R */
const sub1 = (C1: Vec3, C2: Vec3): Pos => ({ C1, C2, ...RING, ...swing(W) });
const away: Vec3 = [1.2, -1.6, 0];
const C1R = vfrom(CA2, vsub(CB, CA2), 1.34);
const ETH_OUT: Vec3 = [4.3, 3.4, 0.6];
const ethylene = (c: Vec3): Pos => ({ Cm: vfrom(c, dir(-60), -0.67), C1: vfrom(c, dir(-60), 0.67) });
const RING_P = ring(vadd(CA2, [1.6, -2.4, 0]), vadd(vfrom(CA2, vsub(CB, CA2), 1.34), [1.6, -2.4, 0]));
const FR: Pos[] = [
  { Cm: CAR1, ...shift(sub1(C1R, CA2), away) },
  { Cm: vmul(A1, 1.9), ...shift(sub1(vfrom(CA2, vsub(CB, CA2), 1.45), CA2), vmul(away, 0.45)) },
  { Cm: CA1, ...sub1(CB, CA2) },
  { ...ethylene(lerpV(vmul(vadd(CA1, CB), 0.5), ETH_OUT, 0.35)), C2: vmul(A2, 1.9), ...RING, ...swing(W / 2) },
  { ...ethylene(ETH_OUT), C2: CAR2, ...RING, ...VIN },
  { ...ethylene(vadd(ETH_OUT, [0.6, 0.6, 0.3])), C2: vmul(A2, 1.9), ...RING, ...((): Pos => { const v = vinylOpen(VA * 0.4, VB * 0.4); return { C6: v.C6, C7: lerpV(v.C7, CB, 0.3), C8: lerpV(v.C8, CA1, 0.3) }; })() },
  { ...ethylene(vadd(ETH_OUT, [1.2, 1.2, 0.6])), C2: CA2, ...RING, C7: CB, C8: CA1 },
  { ...ethylene(vadd(ETH_OUT, [1.8, 1.8, 0.9])), ...((): Pos => { const d: Vec3 = [0.6, -0.9, 0]; return { C2: vadd(CA2, d), ...shift(RING, d), C7: vadd(vfrom(CA2, vsub(CB, CA2), 1.42), d) }; })(), C8: vmul(A1, 1.9) },
  { ...ethylene(vadd(ETH_OUT, [2.4, 2.4, 1.2])), C2: vadd(CA2, [1.6, -2.4, 0]), ...RING_P, C7: vadd(vfrom(CA2, vsub(CB, CA2), 1.34), [1.6, -2.4, 0]), C8: CAR1 },
];

/* ---------- hydrogens ---------- */
const memo: Record<string, Vec3> = {};
/* bonded heavy neighbours (for H placement) per frame, partial bonds included in TS */
const NB: Record<string, string[]>[] = [
  { Cm: ['Ru'], C1: ['C2'], C2: ['C1', 'C3'], C7: ['C6', 'C8'], C8: ['C7'] },
  { Cm: ['Ru', 'C1'], C1: ['C2', 'Cm'], C2: ['C1', 'C3', 'Ru'], C7: ['C6', 'C8'], C8: ['C7'] },
  { Cm: ['Ru', 'C1'], C1: ['C2', 'Cm'], C2: ['C1', 'C3', 'Ru'], C7: ['C6', 'C8'], C8: ['C7'] },
  { Cm: ['Ru', 'C1'], C1: ['C2', 'Cm'], C2: ['C1', 'C3', 'Ru'], C7: ['C6', 'C8'], C8: ['C7'] },
  { Cm: ['C1'], C1: ['Cm'], C2: ['Ru', 'C3'], C7: ['C6', 'C8'], C8: ['C7'] },
  { Cm: ['C1'], C1: ['Cm'], C2: ['Ru', 'C3', 'C7'], C7: ['C6', 'C8', 'C2'], C8: ['C7', 'Ru'] },
  { Cm: ['C1'], C1: ['Cm'], C2: ['Ru', 'C3', 'C7'], C7: ['C6', 'C8', 'C2'], C8: ['C7', 'Ru'] },
  { Cm: ['C1'], C1: ['Cm'], C2: ['Ru', 'C3', 'C7'], C7: ['C6', 'C8', 'C2'], C8: ['C7', 'Ru'] },
  { Cm: ['C1'], C1: ['Cm'], C2: ['C3', 'C7'], C7: ['C6', 'C2'], C8: ['Ru'] },
];
const P = FR.map((f, i) => {
  const o: Pos = { Ru: O, ...f };
  const nb = NB[i];
  const g = (k: string) => nb[k].map((x) => o[x]);
  const twoH = (C: string, Ha: string, Hb: string, hint: Vec3) => {
    const N = g(C);
    let d: Vec3[];
    if (N.length >= 2) d = fill2(o[C], N[0], N[1]);
    else {
      const [h1, h2] = ch2(o[C], N[0], hint);
      d = [vsub(h1, o[C]), vsub(h2, o[C])];
    }
    if (memo[Ha] && vdot(d[0], memo[Ha]) + vdot(d[1], memo[Hb]) < vdot(d[1], memo[Ha]) + vdot(d[0], memo[Hb])) d = [d[1], d[0]];
    o[Ha] = vfrom(o[C], d[0], 1.09);
    o[Hb] = vfrom(o[C], d[1], 1.09);
    memo[Ha] = vnorm(d[0]);
    memo[Hb] = vnorm(d[1]);
  };
  twoH('Cm', 'Hm1', 'Hm2', Z);
  twoH('C1', 'H1a', 'H1b', Z);
  twoH('C8', 'H8a', 'H8b', i >= 8 ? Z : vsub(o.C6, o.C7));
  o.H2 = vfrom(o.C2, fill1(o.C2, ...g('C2')), 1.09);
  o.H7 = vfrom(o.C7, fill1(o.C7, ...g('C7')), 1.09);
  /* ring CH2 */
  ([['C3', 'C2', 'C4'], ['C4', 'C3', 'C5'], ['C5', 'C4', 'C6'], ['C6', 'C5', 'C7']] as const).forEach(([c, a, b]) => {
    let d = fill2(o[c], o[a], o[b]);
    const A = c.replace('C', 'H') + 'a';
    const B = c.replace('C', 'H') + 'b';
    if (memo[A] && vdot(d[0], memo[A]) < vdot(d[1], memo[A])) d = [d[1], d[0]];
    o[A] = vfrom(o[c], d[0], 1.09);
    o[B] = vfrom(o[c], d[1], 1.09);
    memo[A] = d[0];
    memo[B] = d[1];
  });
  /* RuCl2(PMe3) frame */
  o.Cl1 = [0, 0, 2.36];
  o.Cl2 = [0, 0, -2.36];
  o.P1 = [-2.35, 0, 0];
  tet3([-1, 0, 0], Z, 0).forEach((d, k) => {
    const c = 'M' + 'abc'[k];
    o[c] = vfrom(o.P1, d, 1.82);
    tet3(d, Z, 60).forEach((h, j) => (o[c + (j + 1)] = vfrom(o[c], h, 1.09)));
  });
  return o;
});

/* ---------- atoms & bonds ---------- */
const atoms: AtomDef[] = [{ id: 'Ru', el: 'Ru' }, { id: 'Cl1', el: 'Cl' }, { id: 'Cl2', el: 'Cl' }, { id: 'P1', el: 'P' }];
const bonds: BondDef[] = [{ a: 'Ru', b: 'Cl1', o: 1 }, { a: 'Ru', b: 'Cl2', o: 1 }, { a: 'Ru', b: 'P1', o: 1, dative: 'P1' }];
['a', 'b', 'c'].forEach((c) => {
  atoms.push({ id: 'M' + c, el: 'C' });
  bonds.push({ a: 'P1', b: 'M' + c, o: 1 });
  [1, 2, 3].forEach((j) => {
    atoms.push({ id: `M${c}${j}`, el: 'H' });
    bonds.push({ a: 'M' + c, b: `M${c}${j}`, o: 1 });
  });
});
['Cm', 'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'C8'].forEach((id) => atoms.push({ id, el: 'C' }));
['Hm1', 'Hm2', 'H1a', 'H1b', 'H2', 'H3a', 'H3b', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b', 'H7', 'H8a', 'H8b'].forEach((id) => atoms.push({ id, el: 'H' }));
bonds.push(
  { a: 'Ru', b: 'Cm', o: 2 }, { a: 'C1', b: 'C2', o: 2 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C7', o: 1 }, { a: 'C7', b: 'C8', o: 2 },
  { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
  { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 }, { a: 'C4', b: 'H4a', o: 1 }, { a: 'C4', b: 'H4b', o: 1 }, { a: 'C5', b: 'H5a', o: 1 }, { a: 'C5', b: 'H5b', o: 1 },
  { a: 'C6', b: 'H6a', o: 1 }, { a: 'C6', b: 'H6b', o: 1 }, { a: 'C7', b: 'H7', o: 1 }, { a: 'C8', b: 'H8a', o: 1 }, { a: 'C8', b: 'H8b', o: 1 },
  { a: 'Cm', b: 'C1', o: 0 }, { a: 'Ru', b: 'C2', o: 0 }, { a: 'C2', b: 'C7', o: 0 }, { a: 'Ru', b: 'C8', o: 0 },
);
const lps: LpDef[] = [
  ...[0, 120, 240].map((az, i) => ({ id: `c1L${i + 1}`, atom: 'Cl1', away: 'Ru', ang: 70.5, az, hint: [1, 0, 0] as Vec3 })),
  ...[0, 120, 240].map((az, i) => ({ id: `c2L${i + 1}`, atom: 'Cl2', away: 'Ru', ang: 70.5, az, hint: [1, 0, 0] as Vec3 })),
];
const nt = (t: string): NoteDef[] => [{ id: 'ox', at: 'Ru', off: [-1.6, -1.6, 1.6], text: t }];

const cycle: CycleDef = {
  title: '催化循环（Chauvin 机理，关环复分解）',
  nodes: [
    { id: 'm', label: 'Ru=CH₂', ox: 'Ru(II)', e: 14, ep: 0 },
    { id: 'mcb1', label: '金属杂环丁烷 1', ox: 'Ru(IV)', e: 14, ep: 0.24 },
    { id: 'alk', label: 'Ru=CHR', ox: 'Ru(II)', e: 14, ep: 0.48 },
    { id: 'mcb2', label: '双环金属杂环丁烷', ox: 'Ru(IV)', e: 14, ep: 0.74 },
  ],
  steps: ['[2+2] 环加成', '逆 [2+2]，放出乙烯', '分子内 [2+2]', '逆 [2+2]，放出环己烯'],
};

const rx: Reaction = {
  id: 'metathesis',
  module: 'organometallic',
  netCharge: 0,
  equation: 'CH₂=CH(CH₂)₄CH=CH₂ →（Grubbs 催化剂，Ru=CH₂ 为链增长物种）环己烯 + CH₂=CH₂',
  view: { target: [1.8, -0.6, 0.4], dir: [0.1, -0.25, 0.96], dist: 22 },
  atoms,
  bonds,
  lps,
  orbitals: [
    {
      id: 'fmo',
      lobes: [
        { at: 'Ru', toward: 'C2', len: 0.85, w: 0.5, ph: 1 }, { at: 'Ru', away: 'C2', len: 0.85, w: 0.5, ph: 1 },
        { at: 'Ru', par: ['C2', 'Cm'], len: 0.7, w: 0.42, ph: -1 }, { at: 'Ru', par: ['Cm', 'C2'], len: 0.7, w: 0.42, ph: -1 },
        { at: 'Cm', toward: 'C1', len: 0.7, w: 0.42, ph: 1 }, { at: 'Cm', away: 'C1', len: 0.7, w: 0.42, ph: -1 },
        { at: 'C1', toward: 'Cm', len: 0.65, w: 0.4, ph: 1 }, { at: 'C1', away: 'Cm', len: 0.65, w: 0.4, ph: -1 },
        { at: 'C2', toward: 'Ru', len: 0.65, w: 0.4, ph: 1 }, { at: 'C2', away: 'Ru', len: 0.65, w: 0.4, ph: -1 },
      ],
    },
    {
      id: 'fmo2',
      lobes: [
        { at: 'Ru', toward: 'C8', len: 0.85, w: 0.5, ph: 1 }, { at: 'Ru', away: 'C8', len: 0.85, w: 0.5, ph: 1 },
        { at: 'Ru', par: ['C8', 'C2'], len: 0.7, w: 0.42, ph: -1 }, { at: 'Ru', par: ['C2', 'C8'], len: 0.7, w: 0.42, ph: -1 },
        { at: 'C2', toward: 'C7', len: 0.7, w: 0.42, ph: 1 }, { at: 'C2', away: 'C7', len: 0.7, w: 0.42, ph: -1 },
        { at: 'C7', toward: 'C2', len: 0.65, w: 0.4, ph: 1 }, { at: 'C7', away: 'C2', len: 0.65, w: 0.4, ph: -1 },
        { at: 'C8', toward: 'Ru', len: 0.65, w: 0.4, ph: 1 }, { at: 'C8', away: 'Ru', len: 0.65, w: 0.4, ph: -1 },
      ],
    },
  ],
  arrows: [
    { id: 'x1', from: { bond: ['Ru', 'Cm'] }, to: { bond: ['Cm', 'C1'] }, bend: 0.4 },
    { id: 'x2', from: { bond: ['C1', 'C2'] }, to: { bond: ['Ru', 'C2'] }, bend: 0.4 },
    { id: 'y1', from: { bond: ['Ru', 'C2'] }, to: { bond: ['C2', 'C7'] }, bend: 0.4 },
    { id: 'y2', from: { bond: ['C7', 'C8'] }, to: { bond: ['Ru', 'C8'] }, bend: 0.4 },
  ],
  keyframes: [
    {
      title: 'Ru=CH₂ + 1,7-辛二烯', pos: P[0], arrows: ['x1', 'x2'], orbs: ['fmo'], notes: nt('Ru(II) · 14 e⁻'), ep: 0,
      text: 'Grubbs 催化剂失去一个膦后生成 14 电子的活性物种 RuCl₂L(=CHR)；进入循环后链增长物种是亚甲基 Ru=CH₂。底物的一端 C=C 与 Ru=C 平行靠近。',
      orb: '金属卡宾与烯烃的 [2+2]：Ru 的 d 轨道有两个节面，使两端都能同相重叠，因此热反应允许（两个烯烃之间的热 [2+2] 则禁阻）。轨道为定性示意。',
    },
    { title: '[2+2] 环加成（TS1‡）', ts: true, pos: P[1], bonds: { 'Ru-Cm': 1.5, 'Cm-C1': 0.5, 'C1-C2': 1.5, 'Ru-C2': 0.5 }, arrows: ['x1', 'x2'], orbs: ['fmo'], notes: nt('Ru(II)→Ru(IV)'), ep: 0.12, text: 'Ru–C2 与 Cm–C1 两个新 σ 键同时形成。' },
    {
      title: '金属杂环丁烷 1', pos: P[2], bonds: { 'Ru-Cm': 1, 'Cm-C1': 1, 'C1-C2': 1, 'Ru-C2': 1 }, arrows: ['x1', 'x2'], notes: nt('Ru(IV) · 14 e⁻'), ep: 0.24,
      text: '四元环 Ru–Cm–C1–C2，形式上 Ru(IV)。它可以按两种方式开环：回到原物，或沿另一对键断开（逆 [2+2]）放出乙烯。',
    },
    { title: '逆 [2+2]（TS2‡）', ts: true, pos: P[3], bonds: { 'Ru-Cm': 0.5, 'Cm-C1': 1.5, 'C1-C2': 0.5, 'Ru-C2': 1.5 }, arrows: ['x1', 'x2'], notes: nt('Ru(IV)→Ru(II)'), ep: 0.36, text: 'Ru–Cm 与 C1–C2 断开，生成 Cm=C1（乙烯）与 Ru=C2。' },
    {
      title: 'Ru=CH–R + 乙烯', pos: P[4], bonds: { 'Ru-Cm': 0, 'Cm-C1': 2, 'C1-C2': 0, 'Ru-C2': 2 }, arrows: ['y1', 'y2'], orbs: ['fmo2'], notes: nt('Ru(II) · 14 e⁻'), ep: 0.48,
      text: '乙烯离开（气体逸出，推动平衡）。新的烷叉基卡宾 Ru=C2 与同一分子另一端的 C7=C8 发生分子内 [2+2]。',
    },
    { title: '分子内 [2+2]（TS3‡）', ts: true, pos: P[5], bonds: { 'Ru-C2': 1.5, 'C2-C7': 0.5, 'C7-C8': 1.5, 'Ru-C8': 0.5 }, arrows: ['y1', 'y2'], orbs: ['fmo2'], notes: nt('Ru(II)→Ru(IV)'), ep: 0.62, text: '链的另一端摆过来，C7=C8 与 Ru=C2 平行。' },
    {
      title: '双环金属杂环丁烷', pos: P[6], bonds: { 'Ru-C2': 1, 'C2-C7': 1, 'C7-C8': 1, 'Ru-C8': 1 }, arrows: ['y1', 'y2'], notes: nt('Ru(IV) · 14 e⁻'), ep: 0.74,
      text: '六元环（C2–C7）与金属杂环丁烷稠合。',
    },
    { title: '逆 [2+2]（TS4‡）', ts: true, pos: P[7], bonds: { 'Ru-C2': 0.5, 'C2-C7': 1.5, 'C7-C8': 0.5, 'Ru-C8': 1.5 }, arrows: ['y1', 'y2'], notes: nt('Ru(IV)→Ru(II)'), ep: 0.87, text: 'Ru–C2 与 C7–C8 断开：C2=C7 成为环己烯的双键，C8 留在 Ru 上。' },
    {
      title: '环己烯 + Ru=CH₂', pos: P[8], bonds: { 'Ru-C2': 0, 'C2-C7': 2, 'C7-C8': 0, 'Ru-C8': 2 }, notes: nt('Ru(II) · 14 e⁻'), ep: 1,
      text: '得到环己烯，Ru=CH₂ 再生。原来的两个末端 CH₂ 合成乙烯（Cm 来自上一轮的 Ru=CH₂，C8 成为新的 Ru=CH₂）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: 'Ru=CH₂' },
      { id: 'TS1', x: 0.12, E: 0.66, type: 'TS', label: '[2+2]‡' },
      { id: 'I1', x: 0.24, E: 0.4, type: 'I', label: 'MCB' },
      { id: 'TS2', x: 0.36, E: 0.62, type: 'TS', label: '‡' },
      { id: 'I2', x: 0.48, E: 0.44, type: 'I', label: 'Ru=CHR' },
      { id: 'TS3', x: 0.62, E: 0.6, type: 'TS', label: '[2+2]‡' },
      { id: 'I3', x: 0.74, E: 0.36, type: 'I', label: '双环 MCB' },
      { id: 'TS4', x: 0.87, E: 0.58, type: 'TS', label: '‡' },
      { id: 'P', x: 1, E: 0.3, type: 'P', label: '环己烯' },
    ],
  },
  cycle,
  caveats: [
    '活性物种：Grubbs II（RuCl₂(NHC)(PCy₃)(=CHPh)）先解离 PCy₃，得到 14 电子的 RuCl₂(NHC)(=CHR)；图中 L 画成 PMe₃，从 Ru=CH₂ 开始（第一轮的苯亚甲基引发步骤未画）。',
    '每次 [2+2] 前烯烃先 π 配位到 Ru 上（16 电子），图中并入环加成一步。金属杂环丁烷画成平面、Cl 位于轴向，属示意。',
    '复分解每一步都可逆，能量差小；关环的推动力主要是乙烯逸出（熵增）。能量图只表示定性高低。',
  ],
  factors: [
    {
      id: 'conc', label: '浓度（Concentration）', def: 0,
      options: [
        { label: '稀溶液（本例）', text: '分子内关环（RCM）占优。' },
        { label: '浓溶液', dE: { TS3: 0.15 }, text: '分子间交叉复分解增多，生成低聚物 / 聚合物（ADMET）。' },
      ],
    },
    {
      id: 'eth', label: '乙烯（Ethylene）', def: 0,
      options: [
        { label: '开口 / 通 N₂ 赶走乙烯（本例）', text: '乙烯离开体系，平衡移向环烯。' },
        { label: '密闭、乙烯积累', dE: { P: 0.25 }, text: '逆反应（乙烯解开环烯，即开环交叉复分解）变得重要，转化率下降。' },
      ],
    },
    {
      id: 'ring', label: '环大小（Ring size）', def: 0,
      options: [
        { label: '六元环（1,7-辛二烯，本例）', text: '五、六、七元环关环容易。' },
        { label: '中环（8–11 元）', dE: { TS3: 0.2, P: 0.2 }, text: '环张力和跨环作用使关环困难，需要高稀释或构象预组织。' },
      ],
    },
  ],
};
export default rx;
