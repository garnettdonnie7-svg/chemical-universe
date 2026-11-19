import type { AtomDef, BondDef, CycleDef, LpDef, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, coneDir, fill2, merge, rotZ, tet3, vadd, vdot, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH, lp3, lp3Spec } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Buchwald–Hartwig amination: 4-BrC6H4Me + morpholine + NaOt-Bu →（L·Pd(0)）4-(p-tolyl)morpholine + t-BuOH + NaBr.
 * Monoligated L·Pd(0) (bulky phosphine, drawn as PMe3; NaOt-Bu drawn as NaOMe):
 * oxidative addition → amine coordination → deprotonation with loss of Br⁻ → C–N reductive elimination.
 * Pd plane = xy; L at 180°, Br at 0°, Ar at 90°, amine binds at 270° (trans to Ar);
 * the three-coordinate amido complex relaxes to a Y shape with Ar and N cis.
 */
const Z: Vec3 = [0, 0, 1];
const O: Vec3 = [0, 0, 0];
const dir = (a: number): Vec3 => [Math.cos(a * D2R), Math.sin(a * D2R), 0];

/* PMe3 on direction u from Pd */
function pme3(u: Vec3, roll: number): Pos {
  const P = vfrom(O, u, 2.3);
  const o: Pos = { P1: P };
  tet3(vnorm(u), Z, roll).forEach((d, k) => {
    const c = `M${'abc'[k]}`;
    o[c] = vfrom(P, d, 1.82);
    tet3(d, Z, 60).forEach((h, j) => (o[c + (j + 1)] = vfrom(o[c], h, 1.09)));
  });
  return o;
}
/* p-tolyl attached at ipso C, ring along u */
function tol(C: Vec3, u: Vec3, hint: Vec3 = Z): Pos {
  const [U, V] = basis(u, hint);
  const c = vfrom(C, U, 1.39);
  const o: Pos = {};
  for (let k = 1; k <= 6; k++) {
    const a = (k - 1) * 60 * D2R;
    o['A' + k] = vadd(c, vadd(vmul(U, -1.39 * Math.cos(a)), vmul(V, 1.39 * Math.sin(a))));
  }
  [2, 3, 5, 6].forEach((k) => (o['HA' + k] = vfrom(o['A' + k], vsub(o['A' + k], c), 1.08)));
  o.AM = vfrom(o.A4, U, 1.51);
  tet3(U, hint, 30).forEach((h, j) => (o['HM' + (j + 1)] = vfrom(o.AM, h, 1.09)));
  return o;
}

/* ---------- morpholine chair (local frame), N1 eq. direction used for Pd / Ar ---------- */
const MOR_IDS = ['N', 'Cr2', 'Cr3', 'Or', 'Cr5', 'Cr6'];
const morLocal: Pos = {};
MOR_IDS.forEach((id, k) => (morLocal[id] = [1.446 * Math.cos(k * 60 * D2R), 1.446 * Math.sin(k * 60 * D2R), k % 2 ? -0.25 : 0.25]));
const [nf1, nf2] = fill2(morLocal.N, morLocal.Cr2, morLocal.Cr6);
const nEq = Math.abs(nf1[2]) < Math.abs(nf2[2]) ? nf1 : nf2; // equatorial: Pd / aryl
const nAx = nEq === nf1 ? nf2 : nf1; // axial: N–H
morLocal.Hn = vfrom(morLocal.N, nAx, 1.01);
/* rigid placement: local N at Npos, local nEq along D, rolled about D */
function mor(Npos: Vec3, D: Vec3, roll: number, withH = true): Pos {
  const [a1, a2, a3] = basis(nEq, Z);
  const [b1, b2, b3] = basis(D, rotZ(Z, 0));
  const r = roll * D2R;
  const c2 = vadd(vmul(b2, Math.cos(r)), vmul(b3, Math.sin(r)));
  const c3 = vadd(vmul(b2, -Math.sin(r)), vmul(b3, Math.cos(r)));
  const o: Pos = {};
  for (const k of [...MOR_IDS, 'Hn']) {
    if (k === 'Hn' && !withH) continue;
    const d = vsub(morLocal[k], morLocal.N);
    o[k] = vadd(Npos, vadd(vadd(vmul(b1, vdot(d, a1)), vmul(c2, vdot(d, a2))), vmul(c3, vdot(d, a3))));
  }
  return o;
}

/* ---------- frames ---------- */
const ROLL = 0;
const LR = 60;
const MR = 0;
const L = pme3(dir(180), LR);
const r45 = (v: Vec3) => rotZ(v, 45);
const AN = 285;
const MR2 = 0;
const NI2 = vfrom(O, dir(AN), 2.12);
const morI2 = mor(NI2, dir(AN - 180), MR);
const hN = vnorm(vsub(morI2.Hn, morI2.N));
const morFar = mor(vfrom(O, dir(AN), 5.6), dir(AN - 180), MR);
const morT2 = mor(vfrom(O, dir(AN), 2.85), dir(AN - 180), MR);
/* base: MeO⁻ (for t-BuO⁻) with Na⁺ */
const OmFar = vfrom(NI2, hN, 5.4);
const X: Vec3 = [1, 0, 0];
const base = (Om: Vec3): Pos => ({ Om, Cm: vfrom(Om, coneDir(hN, X, 70, 0), 1.42) });
const NaNear = (Om: Vec3): Vec3 => vfrom(Om, coneDir(hN, X, 75, 180), 2.3);
const brSite = vfrom(O, dir(0), 2.5);
const brOut: Vec3 = [3.8, 0.5, -3.6];

const NI3 = vfrom(O, dir(-55), 2.05);
const NT4 = vfrom(O, dir(-28), 2.1);
const AT4 = vfrom(O, dir(28), 2.08);
const AI3 = vfrom(O, dir(58), 2.02);
const OmI3 = vfrom(NI2, hN, 4.3);
interface Fr { b: Pos; Hn?: Vec3; Om: Vec3; Na: Vec3 }
const tolHint = (u: Vec3) => coneDir(u, Z, 90, ROLL);
const FR: Fr[] = [
  { b: merge(tol(r45([5.0, 1.6, 0.5]), r45([0, 1, 0])), { Br: vfrom(r45([5.0, 1.6, 0.5]), r45([0, -1, 0]), 1.9) }, morFar), Om: OmFar, Na: NaNear(OmFar) },
  { b: merge(tol(r45([3.4, 0.95, 0]), r45(vnorm([0.5, 1, 0]))), { Br: vfrom(r45([3.4, 0.95, 0]), r45(vnorm([-0.05, -1, 0.25])), 1.95) }, morFar), Om: OmFar, Na: NaNear(OmFar) },
  { b: merge(tol(r45([1.95, 1.0, 0]), r45(vnorm([0.45, 0.9, 0]))), { Br: r45([2.1, -1.35, 0]) }, morFar), Om: OmFar, Na: NaNear(OmFar) },
  { b: merge(tol(vfrom(O, dir(90), 2.02), dir(90), tolHint(dir(90))), { Br: brSite }, morFar), Om: OmFar, Na: NaNear(OmFar) },
  { b: merge(tol(vfrom(O, dir(90), 2.02), dir(90), tolHint(dir(90))), { Br: brSite }, morT2), Om: OmFar, Na: NaNear(OmFar) },
  { b: merge(tol(vfrom(O, dir(90), 2.02), dir(90), tolHint(dir(90))), { Br: brSite }, morI2), Om: vfrom(NI2, hN, 3.6), Na: NaNear(vfrom(NI2, hN, 3.6)) },
  {
    b: merge(tol(vfrom(O, dir(74), 2.02), dir(74), tolHint(dir(74))), { Br: vfrom(O, dir(0), 3.05) }, mor(vfrom(O, dir(-75), 2.1), dir(105), (MR + MR2) / 2, false), { Hn: vfrom(NI2, hN, 1.32) }),
    Om: vfrom(NI2, hN, 2.6), Na: NaNear(vfrom(NI2, hN, 2.6))
  },
  { b: merge(tol(AI3, dir(58), tolHint(dir(58))), { Br: brOut }, mor(NI3, dir(125), MR2, false), { Hn: vfrom(OmI3, hN, -0.97) }), Om: OmI3, Na: NaNear(OmI3) },
  { b: merge(tol(AT4, vnorm(vadd(vnorm(AT4), vnorm(vsub(AT4, NT4)))), coneDir(vnorm(vadd(vnorm(AT4), vnorm(vsub(AT4, NT4)))), Z, 90, 30)), { Br: brOut }, mor(NT4, vnorm(vsub(O, NT4)), 40, false), { Hn: vfrom(OmI3, hN, -0.97) }), Om: OmI3, Na: NaNear(OmI3) },
  { b: merge(tol([4.4, 0.7, 0], [0, 1, 0], tolHint([0, 1, 0])), { Br: brOut }, mor([4.4, -0.7, 0], [0, 1, 0], MR2, false), { Hn: vfrom(OmI3, hN, -0.97) }), Om: OmI3, Na: NaNear(OmI3) },
];
const memo: Record<string, Vec3> = {};
const P = FR.map((f) => {
  const o: Pos = merge(L, f.b, base(f.Om), { Pd: O, Na: f.Na });
  if (f.Hn) o.Hn = f.Hn;
  return addH(
    o,
    [['N', 'Cr2'], ['Cr2', 'Cr3'], ['Cr3', 'Or'], ['Or', 'Cr5'], ['Cr5', 'Cr6'], ['Cr6', 'N'], ['Om', 'Cm']],
    { Cr2: ['H2a', 'H2b'], Cr3: ['H3a', 'H3b'], Cr5: ['H5a', 'H5b'], Cr6: ['H6a', 'H6b'], Cm: ['Hc1', 'Hc2', 'Hc3'] },
    memo,
  );
});

/* ---------- atoms & bonds ---------- */
const atoms: AtomDef[] = [{ id: 'Pd', el: 'Pd' }, { id: 'P1', el: 'P' }];
const bonds: BondDef[] = [{ a: 'Pd', b: 'P1', o: 1, dative: 'P1' }];
['a', 'b', 'c'].forEach((c) => {
  atoms.push({ id: 'M' + c, el: 'C' });
  bonds.push({ a: 'P1', b: 'M' + c, o: 1 });
  [1, 2, 3].forEach((j) => {
    atoms.push({ id: `M${c}${j}`, el: 'H' });
    bonds.push({ a: 'M' + c, b: `M${c}${j}`, o: 1 });
  });
});
for (let k = 1; k <= 6; k++) atoms.push({ id: 'A' + k, el: 'C' });
[2, 1, 2, 1, 2, 1].forEach((o, i) => bonds.push({ a: 'A' + (i + 1), b: 'A' + (((i + 1) % 6) + 1), o, ref: '@A' }));
[2, 3, 5, 6].forEach((k) => {
  atoms.push({ id: 'HA' + k, el: 'H' });
  bonds.push({ a: 'A' + k, b: 'HA' + k, o: 1 });
});
atoms.push({ id: 'AM', el: 'C' }, { id: 'HM1', el: 'H' }, { id: 'HM2', el: 'H' }, { id: 'HM3', el: 'H' });
bonds.push({ a: 'A4', b: 'AM', o: 1 }, { a: 'AM', b: 'HM1', o: 1 }, { a: 'AM', b: 'HM2', o: 1 }, { a: 'AM', b: 'HM3', o: 1 });
atoms.push({ id: 'Br', el: 'Br' }, { id: 'N', el: 'N' }, { id: 'Or', el: 'O' }, { id: 'Hn', el: 'H' }, { id: 'Om', el: 'O' }, { id: 'Cm', el: 'C' }, { id: 'Na', el: 'Na' });
['Cr2', 'Cr3', 'Cr5', 'Cr6'].forEach((c) => atoms.push({ id: c, el: 'C' }));
['H2a', 'H2b', 'H3a', 'H3b', 'H5a', 'H5b', 'H6a', 'H6b', 'Hc1', 'Hc2', 'Hc3'].forEach((h) => atoms.push({ id: h, el: 'H' }));
bonds.push(
  { a: 'A1', b: 'Br', o: 1 },
  { a: 'N', b: 'Cr2', o: 1 }, { a: 'Cr2', b: 'Cr3', o: 1 }, { a: 'Cr3', b: 'Or', o: 1 }, { a: 'Or', b: 'Cr5', o: 1 }, { a: 'Cr5', b: 'Cr6', o: 1 }, { a: 'Cr6', b: 'N', o: 1 },
  { a: 'Cr2', b: 'H2a', o: 1 }, { a: 'Cr2', b: 'H2b', o: 1 }, { a: 'Cr3', b: 'H3a', o: 1 }, { a: 'Cr3', b: 'H3b', o: 1 },
  { a: 'Cr5', b: 'H5a', o: 1 }, { a: 'Cr5', b: 'H5b', o: 1 }, { a: 'Cr6', b: 'H6a', o: 1 }, { a: 'Cr6', b: 'H6b', o: 1 },
  { a: 'N', b: 'Hn', o: 1 }, { a: 'Om', b: 'Cm', o: 1 }, { a: 'Cm', b: 'Hc1', o: 1 }, { a: 'Cm', b: 'Hc2', o: 1 }, { a: 'Cm', b: 'Hc3', o: 1 },
  { a: 'Pd', b: 'A1', o: 0 }, { a: 'Pd', b: 'Br', o: 0 }, { a: 'Pd', b: 'N', o: 0 }, { a: 'Om', b: 'Hn', o: 0 }, { a: 'A1', b: 'N', o: 0 },
);
const lps: LpDef[] = [
  ...lp3('Br', 'A1'),
  { id: 'BrL4', atom: 'Br', toward: 'Pd', on: 0 },
  { id: 'nLP', atom: 'N', toward: 'Pd' },
  { id: 'nLP2', atom: 'N', toward: 'Om', on: 0 },
  ...lp3('Om', 'Cm'),
  { id: 'or1', atom: 'Or', tet: ['Cr3', 'Cr5'], k: 0 }, { id: 'or2', atom: 'Or', tet: ['Cr3', 'Cr5'], k: 1 },
  { id: 'pdLP', atom: 'Pd', dir: [0.7, 0.7, 0] },
];
const nt = (t: string): NoteDef[] => [{ id: 'ox', at: 'Pd', off: [-1.2, 1.4, 1.4], text: t }];
const ionsR = { Na: '+', Om: '−' };
const ionsP = { Na: '+', Br: '−' };

const cycle: CycleDef = {
  title: '催化循环（单膦 L·Pd）',
  nodes: [
    { id: 'pd0', label: 'L·Pd(0)', ox: 'Pd(0)', e: 12, ep: 0 },
    { id: 'oa', label: 'L·Pd(Ar)Br', ox: 'Pd(II)', e: 14, ep: 0.26 },
    { id: 'am', label: 'L·Pd(Ar)Br(HNR₂)', ox: 'Pd(II)', e: 16, ep: 0.48 },
    { id: 'ad', label: 'L·Pd(Ar)(NR₂)', ox: 'Pd(II)', e: 14, ep: 0.72 },
  ],
  steps: ['氧化加成', '胺配位', '去质子化（NaOt-Bu）', 'C–N 还原消除'],
};

const rx: Reaction = {
  id: 'buchwald-hartwig',
  module: 'organometallic',
  netCharge: 0,
  equation: '4-BrC₆H₄Me + 吗啉 + NaOt-Bu →（L·Pd(0)）4-(对甲苯基)吗啉 + t-BuOH + NaBr（L 画成 PMe₃，碱画成 NaOMe）',
  view: { target: [0.6, -0.6, 0.8], dir: [0.15, -0.3, 0.94], dist: 24 },
  atoms,
  bonds,
  centers: { A: ['A1', 'A2', 'A3', 'A4', 'A5', 'A6'] },
  lps,
  orbitals: [
    {
      id: 'oa',
      lobes: [
        { at: 'Pd', toward: 'A1', len: 1.0, w: 0.62, ph: 1 }, { at: 'Pd', toward: 'Br', len: 1.0, w: 0.62, ph: -1 },
        { at: 'A1', toward: 'Br', len: 0.55, w: 0.38, ph: 1 }, { at: 'Br', toward: 'A1', len: 0.65, w: 0.44, ph: -1 },
      ],
      nodes: [{ between: ['A1', 'Br'], f: 0.45, r: 0.6 }],
    },
    { id: 'co', lobes: [{ at: 'N', toward: 'Pd', len: 0.8, w: 0.45, ph: 1 }, { at: 'Pd', toward: 'N', len: 0.9, w: 0.55, ph: 1 }] },
    { id: 're', lobes: [{ between: ['Pd', 'A1'], w: 0.5, ph: 1 }, { between: ['Pd', 'N'], w: 0.5, ph: 1 }] },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'pdLP' }, to: { bond: ['Pd', 'A1'] }, bend: 0.45 },
    { id: 'a2', from: { bond: ['A1', 'Br'] }, to: { bond: ['Pd', 'Br'] }, bend: 0.45 },
    { id: 'n1', from: { lp: 'nLP' }, to: { bond: ['Pd', 'N'] }, bend: 0.4 },
    { id: 'd1', from: { lp: 'OmL1' }, to: { bond: ['Om', 'Hn'] }, bend: 0.4 },
    { id: 'd2', from: { bond: ['N', 'Hn'] }, to: { atom: 'N' }, bend: 0.45 },
    { id: 'd3', from: { bond: ['Pd', 'Br'] }, to: { atom: 'Br' }, bend: 0.45 },
    { id: 'e1', from: { bond: ['Pd', 'N'] }, to: { bond: ['A1', 'N'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'e2', from: { bond: ['Pd', 'A1'] }, to: { atom: 'Pd' }, side: [-1, 0, 1], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '反应物：L·Pd(0)、4-溴甲苯、吗啉、NaOt-Bu', pos: P[0], q: ionsR, notes: nt('Pd(0) · 12 e⁻'), ep: 0,
      text: 'Pd₂(dba)₃ 与大位阻膦生成单膦 L·Pd(0)（d¹⁰，12 电子），这是氧化加成的活性物种。大位阻、富电子的配体（如联芳基膦）在图中画成 PMe₃。',
    },
    {
      title: '氧化加成（Oxidative addition）', pos: P[1], q: ionsR, arrows: ['a1', 'a2'], orbs: ['oa'], notes: nt('Pd(0) · 12 e⁻'), ep: 0.06,
      text: '富电子、低配位的 L·Pd(0) 插入 C–Br 键。',
      orb: 'Pd 的满 d 轨道（示意）向 C–Br σ* 反馈，C–Br σ 向 Pd 空轨道供电子。',
    },
    { title: '氧化加成过渡态（TS1‡）', ts: true, pos: P[2], bonds: { 'A1-Br': 0.5, 'Pd-A1': 0.5, 'Pd-Br': 0.5 }, lp: { pdLP: 0.4 }, q: ionsR, arrows: ['a1', 'a2'], orbs: ['oa'], notes: nt('Pd(0)→Pd(II)'), ep: 0.14, text: '三中心过渡态。' },
    {
      title: 'T 形 L·Pd(II)(Ar)Br', pos: P[3], bonds: { 'A1-Br': 0, 'Pd-A1': 1, 'Pd-Br': 1 }, lp: { pdLP: 0 }, lpSpec: lp3Spec('Br', 'Pd'), q: ionsR, arrows: ['n1'], orbs: ['co'], notes: nt('Pd(II) · 14 e⁻'), ep: 0.26,
      text: '三配位、14 电子的 Pd(II)，有一个空配位位置（与芳基相对）。吗啉的氮用孤对电子配位到这个空位上。',
      orb: '胺 N 的孤对电子（HOMO）进入 Pd(II) 的空轨道（示意）。',
    },
    { title: '胺配位（TS2‡）', ts: true, pos: P[4], bonds: { 'Pd-N': 0.5 }, lp: { nLP: 0.5 }, q: { ...ionsR, N: 'δ+' }, arrows: ['n1'], orbs: ['co'], notes: nt('Pd(II)'), ep: 0.37, text: 'N–Pd 键形成。' },
    {
      title: 'L·Pd(Ar)Br(HNR₂)（16 电子）', pos: P[5], bonds: { 'Pd-N': 1 }, lp: { nLP: 0 }, q: { ...ionsR, N: '+', Pd: '−' }, arrows: ['d1', 'd2', 'd3'], notes: nt('Pd(II) · 16 e⁻'), ep: 0.48,
      text: '平面四边形配合物。配位使 N–H 酸性大大增强，强碱 t-BuO⁻ 可以夺取质子。图中 N⁺ / Pd⁻ 是 Lewis 形式电荷，只用于记账。',
    },
    {
      title: '去质子化、Br⁻ 离去（TS3‡）', ts: true, pos: P[6], bonds: { 'N-Hn': 0.5, 'Om-Hn': 0.5, 'Pd-Br': 0.5 }, lp: { OmL1: 0.5, nLP2: 0.5, BrL4: 0.5 }, q: { Na: '+', Om: 'δ−', Br: 'δ−' }, arrows: ['d1', 'd2', 'd3'], notes: nt('Pd(II)'), ep: 0.6,
      text: 't-BuO⁻ 夺取 N–H 的质子，N–H 的电子对留在氮上；Br⁻ 离开 Pd（最终与 Na⁺ 成盐 NaBr）。',
    },
    {
      title: 'Y 形 L·Pd(Ar)(NR₂) 氨基钯', pos: P[7], bonds: { 'N-Hn': 0, 'Om-Hn': 1, 'Pd-Br': 0 }, lp: { OmL1: 0, nLP2: 1, BrL4: 1 }, q: ionsP, arrows: ['e1', 'e2'], orbs: ['re'], notes: nt('Pd(II) · 14 e⁻'), ep: 0.72,
      text: '三配位的氨基钯，芳基与氨基互为顺式，可以还原消除。若配体太小，氨基钯可能发生 β-H 消除，生成亚胺和芳烃（副反应）。',
      orb: '顺式的 Pd–C 与 Pd–N σ 键的电子组合成新的 C–N σ 键，Pd 收回一对电子。',
    },
    { title: 'C–N 还原消除（TS4‡）', ts: true, pos: P[8], bonds: { 'Pd-A1': 0.5, 'Pd-N': 0.5, 'A1-N': 0.5 }, lp: { pdLP: 0.4 }, q: ionsP, arrows: ['e1', 'e2'], orbs: ['re'], notes: nt('Pd(II)→Pd(0)'), ep: 0.86, text: '大位阻配体挤压 Ar 与 NR₂，加快还原消除。' },
    {
      title: '4-(对甲苯基)吗啉 + L·Pd(0)', pos: P[9], bonds: { 'Pd-A1': 0, 'Pd-N': 0, 'A1-N': 1 }, lp: { pdLP: 1 }, q: ionsP, notes: nt('Pd(0) · 12 e⁻'), ep: 1,
      text: '得到芳胺，L·Pd(0) 再生。副产物 t-BuOH 与 NaBr。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: 'L·Pd(0)' },
      { id: 'TS1', x: 0.14, E: 0.68, type: 'TS', label: 'OA‡' },
      { id: 'I1', x: 0.26, E: 0.3, type: 'I', label: 'Pd–Br' },
      { id: 'TS2', x: 0.37, E: 0.38, type: 'TS', label: '‡' },
      { id: 'I2', x: 0.48, E: 0.26, type: 'I', label: '胺络合物' },
      { id: 'TS3', x: 0.6, E: 0.46, type: 'TS', label: '‡' },
      { id: 'I3', x: 0.72, E: 0.22, type: 'I', label: '氨基钯' },
      { id: 'TS4', x: 0.86, E: 0.52, type: 'TS', label: 'RE‡' },
      { id: 'P', x: 1, E: 0.02, type: 'P', label: '芳胺' },
    ],
  },
  cycle,
  caveats: [
    '决速步随配体、底物与碱变化：对芳基溴常为氧化加成，对位阻大的胺或某些配体可能是还原消除（待核实）。',
    '去质子化与 Br⁻ 离去画成一步；另一种顺序是 t-BuO⁻ 先取代 Br 生成 Pd–Ot-Bu，再与胺交换。',
    '为减少原子数：大位阻膦画成 PMe₃，NaOt-Bu 画成 NaOMe，Pd₂(dba)₃ 的解离未画出。Na⁺ 与 O⁻ / Br⁻ 之间为离子作用，不画键。',
    'Pd 的价电子数按离子法计数；胺络合物中的 N⁺ / Pd⁻ 是 Lewis 形式电荷，只用于记账，不表示 Pd 的真实电荷。',
  ],
  factors: [
    {
      id: 'lig', label: '配体（Ligand）', def: 0,
      options: [
        { label: '大位阻联芳基膦 / P(t-Bu)₃（本例示意）', text: '生成单膦 L·Pd(0)，加快氧化加成；位阻促进还原消除，抑制 β-H 消除。' },
        { label: 'PPh₃ 等小配体', dE: { TS1: 0.15, TS4: 0.2 }, text: '难以形成单膦活性物种，还原消除慢；氨基钯易发生 β-H 消除，生成芳烃（还原脱卤）与亚胺。' },
      ],
    },
    {
      id: 'base', label: '碱（Base）', def: 0,
      options: [
        { label: 'NaOt-Bu（本例）', text: '强碱，去质子化快。' },
        { label: 'Cs₂CO₃ / K₃PO₄', dE: { TS3: 0.15 }, text: '弱碱，可兼容酯等对碱敏感的官能团，但反应较慢。' },
      ],
    },
    {
      id: 'x', label: '卤代芳烃（Aryl halide）', def: 1,
      options: [
        { label: 'ArI', dE: { TS1: -0.08 }, text: '氧化加成快，但生成的碘化物可能形成不活泼的桥连二聚体。' },
        { label: 'ArBr（本例）', text: '常用底物。' },
        { label: 'ArCl', dE: { TS1: 0.2 }, text: '需要更富电子的配体。' },
      ],
    },
  ],
};
export default rx;
