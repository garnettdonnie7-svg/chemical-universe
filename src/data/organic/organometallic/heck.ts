import type { AtomDef, BondDef, CycleDef, LpDef, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, coneDir, merge, tet3, vadd, vcross, vfrom, vlen, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH, lp3, lp3Spec } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Heck reaction, neutral pathway: PhI + CH2=CHCO2Me + R3N →（Pd(0)L2）(E)-PhCH=CHCO2Me + R3NH⁺ I⁻.
 * Steps: oxidative addition → phosphine dissociation → alkene π-coordination → syn 1,2-migratory insertion
 * (Ph to the CH2 terminus) → rotation about Cα–Cβ → syn β-H elimination → alkene release → base removes HI.
 * Pd square plane = xy; Ph site at 45°, I at −45°, the remaining PMe3 (P2) at 222°.
 * PMe3 stands for PPh3, NMe3 for Et3N; Pd(OAc)2 reduction to Pd(0) is not drawn.
 */
const Z: Vec3 = [0, 0, 1];
const O: Vec3 = [0, 0, 0];
const PA = 136; // angle of the product π-complex site
const dir = (a: number): Vec3 => [Math.cos(a * D2R), Math.sin(a * D2R), 0];
function nerf(a: Vec3, b: Vec3, c: Vec3, len: number, ang: number, dih: number): Vec3 {
  const bc = vnorm(vsub(c, b));
  const n = vnorm(vcross(vsub(b, a), bc));
  const m = vcross(n, bc);
  const A = ang * D2R;
  const T = dih * D2R;
  return vadd(c, vadd(vmul(bc, -len * Math.cos(A)), vadd(vmul(m, len * Math.sin(A) * Math.cos(T)), vmul(n, len * Math.sin(A) * Math.sin(T)))));
}
const mix = (c: Vec3, p: Vec3, q: Vec3, len: number): Vec3 => vfrom(c, vadd(vnorm(p), vnorm(q)), len);

/* PMe3 with P at position P and lone-pair axis u (pointing from P back to Pd); methyls point along u */
function pme3(tag: string, P: Vec3, u: Vec3, roll: number): Pos {
  const o: Pos = { ['P' + tag]: P };
  tet3(u, Z, roll).forEach((d, k) => {
    const c = `M${tag}${'abc'[k]}`;
    o[c] = vfrom(P, d, 1.82);
    tet3(d, Z, 60).forEach((h, j) => (o[c + (j + 1)] = vfrom(o[c], h, 1.09)));
  });
  return o;
}
const onPd = (tag: string, d: Vec3, roll: number, r = 2.3) => pme3(tag, vfrom(O, d, r), vnorm(d), roll);
function ph(C: Vec3, u: Vec3, hint: Vec3 = Z): Pos {
  const [U, V] = basis(u, hint);
  const c = vfrom(C, U, 1.39);
  const o: Pos = {};
  for (let k = 1; k <= 6; k++) {
    const a = (k - 1) * 60 * D2R;
    o['A' + k] = vadd(c, vadd(vmul(U, -1.39 * Math.cos(a)), vmul(V, 1.39 * Math.sin(a))));
  }
  [2, 3, 4, 5, 6].forEach((k) => (o['HA' + k] = vfrom(o['A' + k], vsub(o['A' + k], c), 1.08)));
  return o;
}
/* ester CO2Me on Cc (bonded to Ca); s-trans C=O relative to Ca–Cb */
const ester = (Cb: Vec3, Ca: Vec3, Cc: Vec3): Pos => {
  const Oc = nerf(Cb, Ca, Cc, 1.21, 124, 180);
  const Oe = nerf(Cb, Ca, Cc, 1.34, 112, 0);
  return { Cc, Oc, Oe, Cm: nerf(Ca, Cc, Oe, 1.44, 116, 180) };
};

/* π-alkene: centre M, axis t (Ca→Cb), n towards Pd. sp2 substituents in the plane ⟂ n, bent slightly back.
   Ca: CO2Me (+s) / Ha (−s); Cb: X+ on +s, X− on −s (acrylate: Hb1 / Hb2; product: Hb2 / Ph) */
function piAlk(M: Vec3, t: Vec3, n: Vec3, cc: number, prod = false, bend = 0.15): Pos {
  const T = vnorm(t);
  const N = vnorm(n);
  const S = vnorm(vcross(N, T));
  const sub = (sx: number, ss: number) => vnorm(vadd(vadd(vmul(T, sx * 0.5), vmul(S, ss * 0.866)), vmul(N, -bend)));
  const Ca = vfrom(M, T, -cc / 2);
  const Cb = vfrom(M, T, cc / 2);
  const o: Pos = { Ca, Cb, Ha: vfrom(Ca, sub(-1, -1), 1.08) };
  merge(o, ester(Cb, Ca, vfrom(Ca, sub(-1, 1), 1.48)));
  Object.assign(o, ester(Cb, Ca, vfrom(Ca, sub(-1, 1), 1.48)));
  if (!prod) {
    o.Hb1 = vfrom(Cb, sub(1, 1), 1.08);
    o.Hb2 = vfrom(Cb, sub(1, -1), 1.08);
  } else {
    o.Hb2 = vfrom(Cb, sub(1, 1), 1.08);
    const u = sub(1, -1);
    Object.assign(o, ph(vfrom(Cb, u, 1.48), u, vcross(vmul(T, -1), u)));
  }
  return o;
}

/* ---------- σ-alkyl Pd–Ca(H)(CO2Me)–Cb(H)(H)(Ph) ---------- */
/* dihedrals about Ca–Cb measured from Pd: dPh, dH1, dH2; Ca substituents ±120° from Cb (CO2Me on +z) */
function alkyl(Ca: Vec3, Cb: Vec3, dPh: number, dH1: number, dH2: number, phHint?: Vec3): Pos {
  const o: Pos = { Ca, Cb };
  const cands = [120, -120].map((d) => nerf(Cb, O, Ca, 1.5, 109.5, d));
  const [up, dn] = cands[0][2] > cands[1][2] ? cands : [cands[1], cands[0]];
  Object.assign(o, ester(Cb, Ca, up));
  o.Ha = vfrom(Ca, vsub(dn, Ca), 1.09);
  o.Hb1 = nerf(O, Ca, Cb, 1.09, 109.5, dH1);
  o.Hb2 = nerf(O, Ca, Cb, 1.09, 109.5, dH2);
  const A1 = nerf(O, Ca, Cb, 1.51, 112, dPh);
  const u = vsub(A1, Cb);
  return merge(o, ph(A1, u, phHint ?? vcross(vsub(Ca, Cb), u)));
}
/* sign of the Cb dihedral that puts Hb1 on the +z side (same side as CO2Me) */
const CaI4 = vfrom(O, dir(150), 2.05);
const CbI4 = vfrom(CaI4, dir(75), 1.53);
const sg = nerf(O, CaI4, CbI4, 1.09, 109.5, 120)[2] > 0 ? 1 : -1;
const I4 = alkyl(CaI4, CbI4, 15, 15 + sg * 120, 15 - sg * 120);
/* rotamer with Hb1 syn-periplanar to Pd (Ph now eclipses Ha → E product) */
const CaI4b = vfrom(O, dir(150), 2.05);
const CbI4b = vfrom(CaI4b, dir(-30 + 92), 1.53);
const I4b = alkyl(CaI4b, CbI4b, -sg * 120, 0, sg * 120);
/* halfway rotamer (keeps the phenyl ring from shrinking during the 135° turn) */
const HALF = -(15 + sg * 120) / 2;
const I4m = alkyl(vfrom(O, dir(150), 2.05), vfrom(vfrom(O, dir(150), 2.05), dir(-30 + 98), 1.53), 15 + HALF, 15 + sg * 120 + HALF, 15 - sg * 120 + HALF);

/* insertion TS: planar four-centre Pd–Ph–Cb–Ca; substituent directions halfway between π and σ */
const PI3 = piAlk(vfrom(O, dir(135), 2.09), dir(45), dir(-45), 1.4);
const halfway = (C: string, X: string, a: Pos, b: Pos, c: Vec3, len: number) => mix(c, vsub(a[X], a[C]), vsub(b[X], b[C]), len);
const TS4: Pos = (() => {
  const Ca: Vec3 = [-1.95, 1.05, 0];
  const Cb: Vec3 = [-1.05, 2.25, 0];
  const A1: Vec3 = [0.88, 1.89, 0];
  const o: Pos = { Ca, Cb, Ha: halfway('Ca', 'Ha', PI3, I4, Ca, 1.09), Hb1: halfway('Cb', 'Hb1', PI3, I4, Cb, 1.09), Hb2: halfway('Cb', 'Hb2', PI3, I4, Cb, 1.09) };
  Object.assign(o, ester(Cb, Ca, halfway('Ca', 'Cc', PI3, I4, Ca, 1.49)));
  const u = vadd(vnorm(A1), vnorm(vsub(A1, Cb)));
  return merge(o, ph(A1, u, vcross(vsub(Ca, Cb), u)));
})();
/* β-H elimination TS */
const TS5: Pos = (() => {
  const Ca = vfrom(O, dir(150), 2.08);
  const Cb = vfrom(Ca, dir(58), 1.43);
  const d = vlen(Cb);
  const x = (1.75 * 1.75 - 1.45 * 1.45 + d * d) / (2 * d);
  const h = Math.sqrt(1.75 * 1.75 - x * x);
  const ex = vnorm(Cb);
  const ey = vnorm(vcross(Z, ex));
  const H1 = vadd(vmul(ex, x), vmul(ey, -h)); // on the side away from Ca
  const P5 = PI5();
  const o: Pos = { Ca, Cb, Hb1: H1, Ha: halfway('Ca', 'Ha', I4b, P5, Ca, 1.09), Hb2: halfway('Cb', 'Hb2', I4b, P5, Cb, 1.09) };
  Object.assign(o, ester(Cb, Ca, halfway('Ca', 'Cc', I4b, P5, Ca, 1.49)));
  const A1 = halfway('Cb', 'A1', I4b, P5, Cb, 1.49);
  const u = vsub(A1, Cb);
  return merge(o, ph(A1, u, vcross(vsub(Ca, Cb), u)));
})();
function PI5(): Pos {
  return piAlk(vfrom(O, dir(PA), 2.12), dir(PA - 90), dir(PA + 180), 1.4, true);
}
const I5 = PI5();
const H5 = vfrom(O, dir(72), 1.55);
const prodAt = (r: number, lift: number): Pos => piAlk(vadd(vfrom(O, dir(PA), r), [0, 0, lift]), dir(PA - 90), dir(PA + 180), r > 4 ? 1.34 : 1.37, true, r > 4 ? 0 : 0.1);

/* ---------- frames ---------- */
const I_SITE = vfrom(O, dir(-45), 2.65);
const A_SITE = ph(vfrom(O, dir(45), 2.02), dir(45), coneDir(dir(45), Z, 90, 0));
const alkFar = piAlk([-5.0, 4.6, -2.2], dir(45), dir(-45), 1.34);
const alkT3 = piAlk(vfrom(O, dir(135), 3.0), dir(45), dir(-45), 1.36);
const P1far: Vec3 = [-6.5, -1.5, 3.0];
const P1ts = vfrom(O, vnorm(vadd(dir(122), vmul(Z, 0.35))), 3.0);
const NFar: Vec3 = [3.6, 6.8, -3.4];
const R1 = 30;
const R2 = 0;
const R3 = 40;
const AP2 = 240;
const L2 = onPd('2', dir(AP2), R2);
const L1far = pme3('1', P1far, vnorm(P1far), R3);
interface Fr { b: Pos; L: Pos; N: Vec3; H?: Vec3 }
const FR: Fr[] = [
  { b: merge(ph([5.0, 1.6, 0.5], [0, 1, 0]), { Ia: vfrom([5.0, 1.6, 0.5], [0, -1, 0], 2.1) }, alkFar), L: merge(onPd('1', dir(90), R1), onPd('2', dir(270), R2)), N: NFar },
  { b: merge(ph([3.4, 0.95, 0], vnorm([0.5, 1, 0])), { Ia: vfrom([3.4, 0.95, 0], vnorm([-0.05, -1, 0.25]), 2.1) }, alkFar), L: merge(onPd('1', dir(90), R1), onPd('2', dir(270), R2)), N: NFar },
  { b: merge(ph([1.95, 1.0, 0], vnorm([0.45, 0.9, 0])), { Ia: [2.1, -1.45, 0] }, alkFar), L: merge(onPd('1', dir(115), R1), onPd('2', dir(245), R2)), N: NFar },
  { b: merge(A_SITE, { Ia: I_SITE }, alkFar), L: merge(onPd('1', dir(122), R1), L2), N: NFar },
  { b: merge(A_SITE, { Ia: I_SITE }, alkFar), L: merge(pme3('1', P1ts, vnorm(P1ts), R1), L2), N: NFar },
  { b: merge(A_SITE, { Ia: I_SITE }, alkFar), L: merge(L1far, L2), N: NFar },
  { b: merge(A_SITE, { Ia: I_SITE }, alkT3), L: merge(L1far, L2), N: NFar },
  { b: merge(A_SITE, { Ia: I_SITE }, PI3), L: merge(L1far, L2), N: NFar },
  { b: merge({ Ia: I_SITE }, TS4), L: merge(L1far, L2), N: NFar },
  { b: merge({ Ia: I_SITE }, I4), L: merge(L1far, L2), N: NFar },
  { b: merge({ Ia: I_SITE }, I4m), L: merge(L1far, L2), N: NFar },
  { b: merge({ Ia: I_SITE }, I4b), L: merge(L1far, L2), N: NFar },
  { b: merge({ Ia: I_SITE }, TS5), L: merge(L1far, L2), N: NFar },
  { b: merge({ Ia: I_SITE, Hb1: H5 }, I5, { Hb1: H5 }), L: merge(L1far, L2), N: NFar },
  { b: merge({ Ia: I_SITE }, prodAt(3.0, 0), { Hb1: H5 }), L: merge(L1far, L2), N: NFar },
  { b: merge({ Ia: I_SITE }, prodAt(6.2, 1.5), { Hb1: vfrom(O, dir(60), 1.55) }), L: merge(L1far, L2), N: vfrom(O, dir(60), 4.3) },
  { b: merge({ Ia: vfrom(O, dir(-45), 3.15) }, prodAt(6.2, 1.5), { Hb1: vfrom(O, dir(60), 2.0) }), L: merge(L1far, L2), N: vfrom(O, dir(60), 3.3) },
  { b: merge({ Ia: vadd(vfrom(O, dir(-45), 5.0), [0, 0, -1.2]) }, prodAt(6.2, 1.5), { Hb1: vfrom(O, dir(60), 3.4) }), L: merge(L1far, L2), N: vfrom(O, dir(60), 4.43) },
];
const memo: Record<string, Vec3> = {};
const P = FR.map((f, i) => {
  const o: Pos = merge(f.L, f.b, { Pd: O, N: f.N });
  const tgt = i >= 15 ? o.Hb1 : O;
  const a = vnorm(vsub(tgt, o.N));
  tet3(vmul(a, -1), Z, 0).forEach((d, k) => (o['Cn' + (k + 1)] = vfrom(o.N, d, 1.48)));
  return addH(o, [['N', 'Cn1'], ['N', 'Cn2'], ['N', 'Cn3'], ['Oe', 'Cm']], { Cn1: ['Hn1', 'Hn2', 'Hn3'], Cn2: ['Hn4', 'Hn5', 'Hn6'], Cn3: ['Hn7', 'Hn8', 'Hn9'], Cm: ['Hm1', 'Hm2', 'Hm3'] }, memo);
});

/* ---------- atoms & bonds ---------- */
const atoms: AtomDef[] = [{ id: 'Pd', el: 'Pd' }];
const bonds: BondDef[] = [];
['1', '2'].forEach((t) => {
  atoms.push({ id: 'P' + t, el: 'P' });
  bonds.push({ a: 'Pd', b: 'P' + t, o: 1, dative: 'P' + t });
  ['a', 'b', 'c'].forEach((c) => {
    const C = `M${t}${c}`;
    atoms.push({ id: C, el: 'C' });
    bonds.push({ a: 'P' + t, b: C, o: 1 });
    [1, 2, 3].forEach((j) => {
      atoms.push({ id: C + j, el: 'H' });
      bonds.push({ a: C, b: C + j, o: 1 });
    });
  });
});
for (let k = 1; k <= 6; k++) atoms.push({ id: 'A' + k, el: 'C' });
[2, 1, 2, 1, 2, 1].forEach((o, i) => bonds.push({ a: 'A' + (i + 1), b: 'A' + (((i + 1) % 6) + 1), o, ref: '@A' }));
[2, 3, 4, 5, 6].forEach((k) => {
  atoms.push({ id: 'HA' + k, el: 'H' });
  bonds.push({ a: 'A' + k, b: 'HA' + k, o: 1 });
});
atoms.push(
  { id: 'Ia', el: 'I' }, { id: 'Ca', el: 'C' }, { id: 'Cb', el: 'C' }, { id: 'Ha', el: 'H' }, { id: 'Hb1', el: 'H' }, { id: 'Hb2', el: 'H' },
  { id: 'Cc', el: 'C' }, { id: 'Oc', el: 'O' }, { id: 'Oe', el: 'O' }, { id: 'Cm', el: 'C' }, { id: 'Hm1', el: 'H' }, { id: 'Hm2', el: 'H' }, { id: 'Hm3', el: 'H' },
  { id: 'N', el: 'N' }, { id: 'Cn1', el: 'C' }, { id: 'Cn2', el: 'C' }, { id: 'Cn3', el: 'C' },
);
for (let k = 1; k <= 9; k++) atoms.push({ id: 'Hn' + k, el: 'H' });
bonds.push(
  { a: 'A1', b: 'Ia', o: 1 }, { a: 'Ca', b: 'Cb', o: 2 }, { a: 'Ca', b: 'Ha', o: 1 }, { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 },
  { a: 'Ca', b: 'Cc', o: 1 }, { a: 'Cc', b: 'Oc', o: 2 }, { a: 'Cc', b: 'Oe', o: 1 }, { a: 'Oe', b: 'Cm', o: 1 }, { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
  { a: 'N', b: 'Cn1', o: 1 }, { a: 'N', b: 'Cn2', o: 1 }, { a: 'N', b: 'Cn3', o: 1 },
  ...['Hn1', 'Hn2', 'Hn3'].map((h) => ({ a: 'Cn1', b: h, o: 1 })), ...['Hn4', 'Hn5', 'Hn6'].map((h) => ({ a: 'Cn2', b: h, o: 1 })), ...['Hn7', 'Hn8', 'Hn9'].map((h) => ({ a: 'Cn3', b: h, o: 1 })),
  { a: 'Pd', b: 'A1', o: 0 }, { a: 'Pd', b: 'Ia', o: 0 }, { a: 'Pd', b: 'Ca', o: 0 }, { a: 'Pd', b: 'Cb', o: 0 }, { a: 'Cb', b: 'A1', o: 0 }, { a: 'Pd', b: 'Hb1', o: 0 }, { a: 'N', b: 'Hb1', o: 0 },
);
const lps: LpDef[] = [
  ...lp3('Ia', 'A1'),
  { id: 'IaL4', atom: 'Ia', toward: 'Pd', on: 0 },
  { id: 'p1LP', atom: 'P1', toward: 'Pd', on: 0 },
  { id: 'nLP', atom: 'N', toward: 'Pd' },
  { id: 'pdLP', atom: 'Pd', dir: [1, 0, 0] },
  { id: 'oc1', atom: 'Oc', away: 'Cc', ang: 60, az: 0, ref: 'Oe' }, { id: 'oc2', atom: 'Oc', away: 'Cc', ang: 60, az: 180, ref: 'Oe' },
  { id: 'oe1', atom: 'Oe', tet: ['Cc', 'Cm'], k: 0 }, { id: 'oe2', atom: 'Oe', tet: ['Cc', 'Cm'], k: 1 },
];
const nt = (t: string): NoteDef[] => [{ id: 'ox', at: 'Pd', off: [1.4, -1.6, -0.6], text: t }];
const amm = { N: '+', Ia: '−' };

const cycle: CycleDef = {
  title: '催化循环（中性路径）',
  nodes: [
    { id: 'pd0', label: 'Pd(0)L₂', ox: 'Pd(0)', e: 14, ep: 0 },
    { id: 'oa', label: 'PhPd(I)L₂', ox: 'Pd(II)', e: 16, ep: 0.18 },
    { id: 'dis', label: 'PhPd(I)L', ox: 'Pd(II)', e: 14, ep: 0.3 },
    { id: 'pi', label: 'π-烯烃络合物', ox: 'Pd(II)', e: 16, ep: 0.42 },
    { id: 'al', label: 'σ-烷基钯', ox: 'Pd(II)', e: 14, ep: 0.56 },
    { id: 'hpi', label: 'HPd(I)L(η²-产物)', ox: 'Pd(II)', e: 16, ep: 0.74 },
    { id: 'hpd', label: 'HPd(I)L', ox: 'Pd(II)', e: 14, ep: 0.86 },
  ],
  steps: ['氧化加成', '膦解离', '烯烃配位', '顺式迁移插入', 'C–C 旋转 + 顺式 β-H 消除', '产物解离', '碱除去 HI（还原消除）'],
};

const rx: Reaction = {
  id: 'heck',
  module: 'organometallic',
  netCharge: 0,
  equation: 'PhI + CH₂=CHCO₂Me + R₃N →（Pd(0)L₂）(E)-PhCH=CHCO₂Me + R₃NH⁺ I⁻（PMe₃、NMe₃ 示意）',
  view: { target: [0.2, 1.8, 0.8], dir: [0.1, -0.35, 0.93], dist: 26 },
  atoms,
  bonds,
  centers: { A: ['A1', 'A2', 'A3', 'A4', 'A5', 'A6'], ene: ['Ca', 'Cb'] },
  lps,
  orbitals: [
    {
      id: 'oa',
      lobes: [
        { at: 'Pd', toward: 'A1', len: 1.0, w: 0.62, ph: 1 }, { at: 'Pd', toward: 'Ia', len: 1.0, w: 0.62, ph: -1 },
        { at: 'A1', toward: 'Ia', len: 0.55, w: 0.38, ph: 1 }, { at: 'Ia', toward: 'A1', len: 0.7, w: 0.46, ph: -1 },
      ],
      nodes: [{ between: ['A1', 'Ia'], f: 0.45, r: 0.6 }],
    },
    {
      id: 'ins',
      lobes: [
        { between: ['Pd', 'A1'], w: 0.5, ph: 1 },
        { at: 'Cb', par: ['Cb', 'A1'], len: 0.75, w: 0.45, ph: 1 }, { at: 'Cb', par: ['A1', 'Cb'], len: 0.75, w: 0.45, ph: -1 },
        { at: 'Ca', par: ['Cb', 'A1'], len: 0.6, w: 0.4, ph: -1 }, { at: 'Ca', par: ['A1', 'Cb'], len: 0.6, w: 0.4, ph: 1 },
      ],
      nodes: [{ between: ['Ca', 'Cb'], f: 0.5, r: 0.45 }],
    },
    { id: 'bh', lobes: [{ between: ['Cb', 'Hb1'], w: 0.42, ph: 1 }, { at: 'Pd', toward: 'Hb1', len: 0.9, w: 0.55, ph: 1 }] },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'pdLP' }, to: { bond: ['Pd', 'A1'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'a2', from: { bond: ['A1', 'Ia'] }, to: { bond: ['Pd', 'Ia'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'l1', from: { bond: ['Pd', 'P1'] }, to: { atom: 'P1' }, bend: 0.45 },
    { id: 'k1', from: { bond: ['Ca', 'Cb'] }, to: { atom: 'Pd' }, bend: 0.4 },
    { id: 'm1', from: { bond: ['Pd', 'A1'] }, to: { bond: ['Cb', 'A1'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'm2', from: { bond: ['Ca', 'Cb'] }, to: { bond: ['Pd', 'Ca'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'h1', from: { bond: ['Cb', 'Hb1'] }, to: { bond: ['Pd', 'Hb1'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'h2', from: { bond: ['Pd', 'Ca'] }, to: { bond: ['Ca', 'Cb'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'd1', from: { bond: ['Pd', 'Cb'] }, to: { bond: ['Ca', 'Cb'] }, bend: 0.4 },
    { id: 'b1', from: { lp: 'nLP' }, to: { bond: ['N', 'Hb1'] }, bend: 0.4 },
    { id: 'b2', from: { bond: ['Pd', 'Hb1'] }, to: { atom: 'Pd' }, bend: 0.45 },
    { id: 'b3', from: { bond: ['Pd', 'Ia'] }, to: { atom: 'Ia' }, bend: 0.45 },
  ],
  keyframes: [
    {
      title: '反应物：Pd(0)L₂、碘苯、丙烯酸甲酯与胺', pos: P[0], notes: nt('Pd(0) · 14 e⁻'), ep: 0,
      text: 'Pd(OAc)₂ 先被还原成 Pd(0)L₂（d¹⁰，14 电子；L = 膦，此处画成 PMe₃）。Et₃N（画成 NMe₃）是最后除去 HI 的碱。',
    },
    {
      title: '氧化加成（Oxidative addition）', pos: P[1], arrows: ['a1', 'a2'], orbs: ['oa'], notes: nt('Pd(0) · 14 e⁻'), ep: 0.04,
      text: 'Pd(0) 插入 C–I 键。',
      orb: 'Pd 的满 d 轨道（示意）向 C–I σ* 反馈，C–I σ 向 Pd 空轨道供电子，三中心过渡态中 C–I 断裂。',
    },
    { title: '氧化加成过渡态（TS1‡）', ts: true, pos: P[2], bonds: { 'A1-Ia': 0.5, 'Pd-A1': 0.5, 'Pd-Ia': 0.5 }, lp: { pdLP: 0.4 }, arrows: ['a1', 'a2'], orbs: ['oa'], notes: nt('Pd(0)→Pd(II)'), ep: 0.09, text: 'C、I 与 Pd 组成三中心过渡态。' },
    {
      title: '顺式 PhPd(II)(I)L₂', pos: P[3], bonds: { 'A1-Ia': 0, 'Pd-A1': 1, 'Pd-Ia': 1 }, lp: { pdLP: 0 }, lpSpec: lp3Spec('Ia', 'Pd'), arrows: ['l1'], notes: nt('Pd(II) · 16 e⁻'), ep: 0.18,
      text: 'Pd(II)（d⁸，平面四边形，16 电子）。中性路径中，与苯基顺式的一个膦先解离，空出配位位置给烯烃。',
    },
    { title: '膦解离（TS2‡）', ts: true, pos: P[4], bonds: { 'Pd-P1': 0.5 }, lp: { p1LP: 0.5 }, arrows: ['l1'], notes: nt('Pd(II)'), ep: 0.24, text: 'Pd–P 键拉长、断开，膦带走它的孤对电子。' },
    {
      title: 'T 形 PhPd(II)(I)L（14 电子）', pos: P[5], bonds: { 'Pd-P1': 0 }, lp: { p1LP: 1 }, arrows: ['k1'], notes: nt('Pd(II) · 14 e⁻'), ep: 0.3,
      text: '配位不饱和的 14 电子物种，空位与苯基顺式。',
    },
    { title: '烯烃配位（TS3‡）', ts: true, pos: P[6], bonds: { 'Pd-Ca': 0.25, 'Pd-Cb': 0.25 }, arrows: ['k1'], notes: nt('Pd(II)'), ep: 0.36, text: '丙烯酸甲酯的 C=C 从空位靠近 Pd，C=C 与 Pd–Ph 键平行。' },
    {
      title: 'π-烯烃络合物', pos: P[7], bonds: { 'Pd-Ca': 0.5, 'Pd-Cb': 0.5, 'Ca-Cb': 1.5 }, arrows: ['m1', 'm2'], orbs: ['ins'], notes: nt('Pd(II) · 16 e⁻'), ep: 0.42,
      text: 'C=C 位于 Pd 平面内，与 Pd–Ph 键平行，为顺式迁移插入做好准备。',
      orb: 'Pd–C(Ph) σ 键（满）与烯烃 π*（定性示意，CH₂ 端 Cb 的叶指向苯基）同相重叠；π* 在 Ca–Cb 之间有节面，所以苯基只与一端（Cb）成键。',
    },
    {
      title: '顺式 1,2-迁移插入（TS4‡）', ts: true, pos: P[8], bonds: { 'Pd-A1': 0.5, 'Cb-A1': 0.5, 'Pd-Cb': 0.25, 'Pd-Ca': 0.75, 'Ca-Cb': 1.25 }, arrows: ['m1', 'm2'], orbs: ['ins'], notes: nt('Pd(II)'), ep: 0.49,
      text: '平面四中心过渡态 Pd–Ph–Cb–Ca：苯基迁移到烯烃的 CH₂ 端（Cb），Pd 落到带酯基的 Ca 上。Pd 与 Ph 从同一面加成（顺式）。',
    },
    {
      title: 'σ-烷基钯（插入产物）', pos: P[9], bonds: { 'Pd-A1': 0, 'Cb-A1': 1, 'Pd-Cb': 0, 'Pd-Ca': 1, 'Ca-Cb': 1 }, notes: nt('Pd(II) · 14 e⁻'), ep: 0.56,
      text: '区域选择性：苯基加到位阻小的末端碳；Pd 与吸电子的酯基处在同一碳上（Pd–C 键的极性也有利）。新的 Cb–Ph 键与 Pd–Ca 键互为顺叠。',
    },
    { title: '绕 Ca–Cb 单键旋转', pos: P[10], notes: nt('Pd(II) · 14 e⁻'), ep: 0.59, text: '单键旋转（同一中间体的不同构象）。' },
    {
      title: '绕 Ca–Cb 旋转：β-H 与 Pd 顺叠', pos: P[11], arrows: ['h1', 'h2'], orbs: ['bh'], notes: nt('Pd(II) · 14 e⁻'), ep: 0.62,
      text: 'β-H 消除要求 Pd–Ca–Cb–H 顺叠共平面。旋转 120° 后，与 Pd 顺叠的 H 所在构象中苯基与 Ca 上的 H 相重叠、而不是与酯基相重叠，因此生成 (E)-烯烃。',
      orb: 'Cb–H σ 键向 Pd 的空轨道供电子（β-抓氢作用，示意），C–H 被削弱。',
    },
    {
      title: '顺式 β-H 消除（TS5‡）', ts: true, pos: P[12], bonds: { 'Cb-Hb1': 0.5, 'Pd-Hb1': 0.5, 'Pd-Ca': 0.75, 'Pd-Cb': 0.25, 'Ca-Cb': 1.5 }, arrows: ['h1', 'h2'], orbs: ['bh'], notes: nt('Pd(II)'), ep: 0.68,
      text: '四中心过渡态 Pd–Ca–Cb–H：H 转移到 Pd，Ca=Cb 双键重新生成。',
    },
    {
      title: 'HPd(I)L(η²-肉桂酸甲酯)', pos: P[13], bonds: { 'Cb-Hb1': 0, 'Pd-Hb1': 1, 'Pd-Ca': 0.5, 'Pd-Cb': 0.5, 'Ca-Cb': 1.5 }, arrows: ['d1'], notes: nt('Pd(II) · 16 e⁻'), ep: 0.74,
      text: '产物 (E)-肉桂酸甲酯仍以 π 方式配位在 Pd 上。β-H 消除是可逆的；若产物不及时解离，可能再插入而发生双键迁移。',
    },
    { title: '产物解离（TS6‡）', ts: true, pos: P[14], bonds: { 'Pd-Ca': 0.25, 'Pd-Cb': 0.25, 'Ca-Cb': 1.75 }, arrows: ['d1'], notes: nt('Pd(II)'), ep: 0.8, text: '烯烃离开 Pd。' },
    {
      title: 'HPd(II)(I)L + (E)-PhCH=CHCO₂Me', pos: P[15], bonds: { 'Pd-Ca': 0, 'Pd-Cb': 0, 'Ca-Cb': 2 }, arrows: ['b1', 'b2', 'b3'], notes: nt('Pd(II) · 14 e⁻'), ep: 0.86,
      text: '胺进攻 Pd–H 的氢，碘离子同时离开：形式上是 H–I 的还原消除，被碱推动。',
    },
    { title: '碱再生 Pd(0)（TS7‡）', ts: true, pos: P[16], bonds: { 'N-Hb1': 0.5, 'Pd-Hb1': 0.5, 'Pd-Ia': 0.5 }, lp: { nLP: 0.5, IaL4: 0.5, pdLP: 0.4 }, q: { N: 'δ+', Ia: 'δ−' }, arrows: ['b1', 'b2', 'b3'], notes: nt('Pd(II)→Pd(0)'), ep: 0.93, text: 'Pd–H 键的电子对留在 Pd 上，Pd 被还原。' },
    {
      title: 'Pd(0)L + R₃NH⁺ I⁻', pos: P[17], bonds: { 'N-Hb1': 1, 'Pd-Hb1': 0, 'Pd-Ia': 0 }, lp: { nLP: 0, IaL4: 1, pdLP: 1 }, q: amm, notes: nt('Pd(0) · 12 e⁻'), ep: 1,
      text: 'Pd(0)L 重新结合膦回到 Pd(0)L₂，进入下一轮循环。净反应消耗一当量胺。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: 'Pd(0)' },
      { id: 'TS1', x: 0.09, E: 0.7, type: 'TS', label: 'OA‡' },
      { id: 'I1', x: 0.18, E: 0.28, type: 'I', label: 'Pd–I' },
      { id: 'TS2', x: 0.24, E: 0.46, type: 'TS', label: '‡' },
      { id: 'I2', x: 0.3, E: 0.4, type: 'I', label: '14 e⁻' },
      { id: 'TS3', x: 0.36, E: 0.44, type: 'TS', label: '‡' },
      { id: 'I3', x: 0.42, E: 0.32, type: 'I', label: 'π' },
      { id: 'TS4', x: 0.49, E: 0.66, type: 'TS', label: '插入‡' },
      { id: 'I4', x: 0.56, E: 0.2, type: 'I', label: 'σ-烷基' },
      { id: 'TS5', x: 0.68, E: 0.38, type: 'TS', label: 'β-H‡' },
      { id: 'I5', x: 0.74, E: 0.24, type: 'I', label: 'H–Pd(π)' },
      { id: 'TS6', x: 0.8, E: 0.34, type: 'TS', label: '‡' },
      { id: 'I6', x: 0.86, E: 0.28, type: 'I', label: 'H–Pd–I' },
      { id: 'TS7', x: 0.93, E: 0.42, type: 'TS', label: '‡' },
      { id: 'P', x: 1, E: 0.04, type: 'P', label: '产物' },
    ],
  },
  cycle,
  caveats: [
    '存在争议（部分）：中性路径（膦解离，本页）与阳离子路径（卤素/三氟甲磺酸根解离，生成阳离子 Pd，常见于 ArOTf、双齿膦或加 Ag⁺ 盐时）；两者的区域选择性不同。',
    '对 ArI，决速步常被认为是迁移插入（待核实）；对 ArBr、ArCl 可能是氧化加成。',
    '为减少原子数，PPh₃ 画成 PMe₃，Et₃N 画成 NMe₃；Pd(OAc)₂ 还原为 Pd(0) 未画出。解离的膦停在上方，最后一帧的 Pd(0)L 与它重新结合即回到 Pd(0)L₂。',
    'Pd 的价电子数按离子法计数；R₃NH⁺、I⁻ 的电荷只用于记账。σ-烷基钯中旋转后的构象是额外画出的一帧（同一中间体），不对应能量图上的点。',
  ],
  factors: [
    {
      id: 'alk', label: '烯烃（Alkene）', def: 0,
      options: [
        { label: '丙烯酸甲酯（本例）', text: '缺电子末端烯烃：苯基几乎只加到 CH₂ 端，得 (E)-肉桂酸酯。' },
        { label: '苯乙烯', dE: { TS4: 0.04 }, text: '同样主要在末端芳基化，得 (E)-二苯乙烯。' },
        { label: '富电子烯烃（烯醇醚）', dE: { TS4: 0.08 }, text: '中性路径常给出 α / β 混合物；改用阳离子路径（ArOTf + 双齿膦）有利于在取代碳（α 位）上芳基化（存在争议）。' },
      ],
    },
    {
      id: 'conf', label: 'β-H 消除构象', def: 0,
      options: [
        { label: '苯基与 H 重叠 → E（本例）', text: '消除过渡态中较大的苯基与 Ca 上的小 H 重叠，张力小，得 E 构型。' },
        { label: '苯基与酯基重叠 → Z', dE: { TS5: 0.18 }, text: '若消除另一个 β-H，苯基须与酯基重叠，张力大，能垒高；Z 产物很少。' },
      ],
    },
    {
      id: 'halide', label: '卤代芳烃（Aryl halide）', def: 0,
      options: [
        { label: 'ArI（本例）', text: '氧化加成快。' },
        { label: 'ArBr', dE: { TS1: 0.15 }, text: '氧化加成较慢，常需加热或富电子膦。' },
        { label: 'ArOTf', dE: { TS2: 0.1 }, text: '三氟甲磺酸根易解离，倾向于走阳离子路径（膦不必解离）。' },
      ],
    },
    {
      id: 'base', label: '碱（Base）', def: 0,
      options: [
        { label: 'Et₃N（本例）', text: '碱除去 HI，使 Pd(0) 再生。' },
        { label: '无碱', dE: { TS7: 0.35 }, text: 'HPd(I)L 不能有效回到 Pd(0)，催化循环停止。' },
      ],
    },
  ],
};
export default rx;
