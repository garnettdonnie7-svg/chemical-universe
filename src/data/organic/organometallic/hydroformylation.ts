import type { AtomDef, BondDef, CycleDef, LpDef, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, tet3, vadd, vcross, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Hydroformylation (Heck–Breslow mechanism): 1-hexene + CO + H2 →（HRh(CO)(PPh3)2）heptanal (linear).
 * Steps: alkene coordination → 1,2-insertion into Rh–H (anti-Markovnikov: Rh on the terminal C1) → CO coordination
 *        → alkyl migration to CO (acyl) → H2 oxidative addition → C–H reductive elimination of the aldehyde.
 * Rh at origin; PMe3 (for PPh3) trans along ±y; the first CO (Ca/Oa) at −x; hydride at +x; alkene binds at +z.
 * After CO insertion the four-coordinate acyl complex adds H2 like Vaska's complex: the acyl bends to −z,
 * the two hydrides take +x and +z.
 */
const Z: Vec3 = [0, 0, 1];
const O: Vec3 = [0, 0, 0];
const xz = (a: number, r = 1): Vec3 => [r * Math.cos(a * D2R), 0, r * Math.sin(a * D2R)];

function nerf(a: Vec3, b: Vec3, c: Vec3, len: number, ang: number, dih: number): Vec3 {
  const bc = vnorm(vsub(c, b));
  const n = vnorm(vcross(vsub(b, a), bc));
  const m = vcross(n, bc);
  const A = ang * D2R;
  const T = dih * D2R;
  return vadd(c, vadd(vmul(bc, -len * Math.cos(A)), vadd(vmul(m, len * Math.sin(A) * Math.cos(T)), vmul(n, len * Math.sin(A) * Math.sin(T)))));
}
const DY: Vec3 = [0, 1, 0];
/* butyl tail C3..C6 from (a, b, c) = (X, C1, C2) */
const tail = (a: Vec3, b: Vec3, c: Vec3, d1: number): Pos => {
  const C3 = nerf(a, b, c, 1.53, 112, d1);
  const C4 = nerf(b, c, C3, 1.53, 112, 180);
  const C5 = nerf(c, C3, C4, 1.53, 112, 180);
  return { C3, C4, C5, C6: nerf(C3, C4, C5, 1.53, 112, 180) };
};
const BEND = 0.8;
/* η²-alkene above Rh: C=C along x (C2 on the hydride side), substituents bent away (+z) */
function alkene(M: Vec3, cc: number): Pos {
  const C2 = vadd(M, [cc / 2, 0, 0]);
  const C1 = vadd(M, [-cc / 2, 0, 0]);
  const sub = (sx: number, sy: number) => vnorm([sx * 0.5, sy * 0.866, BEND]);
  const o: Pos = { C1, C2, H1a: vfrom(C1, sub(-1, 1), 1.08), H1b: vfrom(C1, sub(-1, -1), 1.08), H2: vfrom(C2, sub(1, -1), 1.08) };
  return { ...o, C3: vfrom(C2, sub(1, 1), 1.5) };
}
/* η²-alkene with the butyl chain continued (zig-zag) from the sp2 C3 direction */
function alkeneChain(M: Vec3, cc: number): Pos {
  const a = alkene(M, cc);
  const C4 = nerf(a.C1, a.C2, a.C3, 1.53, 112, 180);
  const C5 = nerf(a.C2, a.C3, C4, 1.53, 112, 180);
  return { ...a, C4, C5, C6: nerf(a.C3, C4, C5, 1.53, 112, 180) };
}
/* σ-alkyl Rh–C1H2–C2H2–Bu with C1 along u from Rh */
function alkyl(u: Vec3, r: number, d2: number): Pos {
  const C1 = vfrom(O, u, r);
  const ref = vadd(O, DY);
  const C2 = nerf(ref, O, C1, 1.53, 114, d2);
  return { C1, C2, ...tail(O, C1, C2, 180) };
}
/* acyl Rh–Cb(=Ob)–C1H2–C2H2–Bu with Cb along u */
function acyl(u: Vec3, r: number, d: number): Pos {
  const Cb = vfrom(O, u, r);
  const ref = vadd(O, DY);
  const Ob = nerf(ref, O, Cb, 1.21, 122, d);
  const C1 = nerf(ref, O, Cb, 1.51, 117, d + 180);
  const C2 = nerf(O, Cb, C1, 1.53, 112, 180);
  return { Cb, Ob, C1, C2, ...tail(Cb, C1, C2, 180) };
}

/* ---------- frames ---------- */
const HF = [-3.5, -1.5, 3.5] as Vec3;
const HS = [-0.8, -1.2, 3.6] as Vec3;
const H2STAGE: Pos = { Hx: HS, Hy: vadd(HS, [0.45, 0.2, 0.55]) };
const H2FAR: Pos = { Hx: HF, Hy: vadd(HF, [0.4, 0.4, 0.5]) };
const COB_FAR: Pos = { Cb: [3.4, -1.8, 2.4], Ob: [4.1, -2.4, 3.0] };
const ALK_FAR = alkeneChain([0.4, -0.6, 4.6], 1.34);
const ALK_I1 = alkeneChain([0.1, 0, 2.15], 1.4);
const HR: Vec3 = [1.58, 0, 0];
const D2 = -60;
const DA = -90;
const AL = alkyl(Z, 2.1, D2);
const ACY_X = acyl(xz(0), 2.0, DA);
const ACY_Z = acyl(xz(-90), 2.0, DA);
const FR: Pos[] = [
  { Hr: HR, ...ALK_FAR, ...COB_FAR, ...H2FAR },
  { Hr: HR, ...alkeneChain([0.25, -0.3, 3.1], 1.36), ...COB_FAR, ...H2FAR },
  { Hr: HR, ...ALK_I1, ...COB_FAR, ...H2FAR },
  { Hr: [1.25, 0, 1.0], ...alkeneChain([-0.05, 0, 2.05], 1.43), ...COB_FAR, ...H2FAR },
  { ...AL, ...COB_FAR, ...H2FAR },
  { ...AL, Cb: [2.6, -0.6, 0.6], Ob: [3.6, -0.9, 0.9], ...H2FAR },
  { ...AL, Cb: [1.85, 0, 0], Ob: [3.0, 0, 0], ...H2FAR },
  { ...acyl(xz(40), 1.98, DA), ...H2FAR },
  { ...ACY_X, ...H2STAGE },
  { ...acyl(xz(-50), 2.0, DA), Hx: [1.2, 0, 1.25], Hy: [0.75, 0, 1.6] },
  { ...ACY_Z, Hx: [1.58, 0, 0], Hy: [0, 0, 1.58] },
  { ...ACY_Z, Hx: [1.3, 0, -0.95], Hy: [0, 0, 1.58] },
  { ...((): Pos => { const a = ACY_Z; const d: Vec3 = [1.6, 0, -2.0]; const o: Pos = {}; for (const k in a) o[k] = vadd(a[k], d); o.Hx = vfrom(o.Cb, [0.7, 0, 0.45], 1.11); return o; })(), Hy: [1.58, 0, 0] },
];
/* Hr (the original hydride) ends on C2 after insertion */
const memo: Record<string, Vec3> = { Hr: vnorm(vsub(O, AL.C2)), H2: vnorm(AL.C2) };
const RP1 = 75;
const RP2 = 0;
const lig = (tag: string, u: Vec3, roll: number): Pos => {
  const P = vfrom(O, u, 2.32);
  const o: Pos = { ['P' + tag]: P };
  tet3(vnorm(u), Z, roll).forEach((d, k) => {
    const c = `M${tag}${'abc'[k]}`;
    o[c] = vfrom(P, d, 1.82);
    tet3(d, Z, 60).forEach((h, j) => (o[c + (j + 1)] = vfrom(o[c], h, 1.09)));
  });
  return o;
};
const LIG: Pos = { ...lig('1', [0, 1, 0], RP1), ...lig('2', [0, -1, 0], RP2), Ca: [-1.85, 0, 0], Oa: [-3.0, 0, 0] };
const P = FR.map((f, i) => {
  const o: Pos = { Rh: O, ...LIG, ...f };
  const heavy: [string, string][] = [['C3', 'C4'], ['C4', 'C5'], ['C5', 'C6'], ['C2', 'C3']];
  const hs: Record<string, string[]> = { C3: ['H3a', 'H3b'], C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'], C6: ['H6a', 'H6b', 'H6c'] };
  if (i >= 4) {
    /* sp3 C1 and C2 (C2 now carries Hr) */
    heavy.push(['C1', 'C2'], ['C1', i >= 7 ? 'Cb' : 'Rh']);
    hs.C1 = ['H1a', 'H1b'];
    hs.C2 = ['H2', 'Hr'];
  }
  const r = addH(o, heavy, hs, memo);
  if (i === 3) {
    /* insertion TS: H2 halfway towards sp3 */
    r.H2 = vfrom(r.C2, vsub(f.H2, f.C2), 1.09);
  }
  return r;
});

/* ---------- atoms & bonds ---------- */
const atoms: AtomDef[] = [{ id: 'Rh', el: 'Rh' }];
const bonds: BondDef[] = [];
['1', '2'].forEach((t) => {
  atoms.push({ id: 'P' + t, el: 'P' });
  bonds.push({ a: 'Rh', b: 'P' + t, o: 1, dative: 'P' + t });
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
['Ca', 'Cb', 'C1', 'C2', 'C3', 'C4', 'C5', 'C6'].forEach((id) => atoms.push({ id, el: 'C' }));
['Oa', 'Ob'].forEach((id) => atoms.push({ id, el: 'O' }));
['Hr', 'Hx', 'Hy', 'H1a', 'H1b', 'H2', 'H3a', 'H3b', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b', 'H6c'].forEach((id) => atoms.push({ id, el: 'H' }));
bonds.push(
  { a: 'Ca', b: 'Oa', o: 3 }, { a: 'Rh', b: 'Ca', o: 1, dative: 'Ca' }, { a: 'Cb', b: 'Ob', o: 3 },
  { a: 'C1', b: 'C2', o: 2 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 },
  { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
  { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 }, { a: 'C4', b: 'H4a', o: 1 }, { a: 'C4', b: 'H4b', o: 1 }, { a: 'C5', b: 'H5a', o: 1 }, { a: 'C5', b: 'H5b', o: 1 },
  { a: 'C6', b: 'H6a', o: 1 }, { a: 'C6', b: 'H6b', o: 1 }, { a: 'C6', b: 'H6c', o: 1 },
  { a: 'Rh', b: 'Hr', o: 1 }, { a: 'Hx', b: 'Hy', o: 1 },
  { a: 'Rh', b: 'C1', o: 0 }, { a: 'Rh', b: 'C2', o: 0 }, { a: 'C2', b: 'Hr', o: 0 },
  { a: 'Rh', b: 'Cb', o: 0, dative: 'Cb' },
  { a: 'Cb', b: 'C1', o: 0 }, { a: 'Rh', b: 'Hx', o: 0 }, { a: 'Rh', b: 'Hy', o: 0 }, { a: 'Cb', b: 'Hx', o: 0 },
);
const lps: LpDef[] = [
  { id: 'oa1', atom: 'Oa', away: 'Ca' }, { id: 'ob1', atom: 'Ob', away: 'Cb' },
  { id: 'obX', atom: 'Ob', away: 'Cb', ang: 60, az: 0, ref: 'C1', on: 0 }, { id: 'obY', atom: 'Ob', away: 'Cb', ang: 60, az: 180, ref: 'C1', on: 0 },
  { id: 'cbLP', atom: 'Cb', away: 'Ob' },
  { id: 'rhLP', atom: 'Rh', toward: 'Hx' },
];
const CO2 = { Ca: '−', Oa: '+', Cb: '−', Ob: '+' };
const ACYL = { Ca: '−', Oa: '+', Cb: '−', Rh: '+' };
const nt = (t: string): NoteDef[] => [{ id: 'ox', at: 'Rh', off: [-1.4, 1.4, -1.6], text: t }];

const cycle: CycleDef = {
  title: '催化循环（Heck–Breslow）',
  nodes: [
    { id: 'h', label: 'HRh(CO)L₂', ox: 'Rh(I)', e: 16, ep: 0 },
    { id: 'pi', label: 'HRh(CO)L₂(烯烃)', ox: 'Rh(I)', e: 18, ep: 0.14 },
    { id: 'al', label: 'RRh(CO)L₂', ox: 'Rh(I)', e: 16, ep: 0.3 },
    { id: 'co', label: 'RRh(CO)₂L₂', ox: 'Rh(I)', e: 18, ep: 0.46 },
    { id: 'ac', label: 'RC(O)Rh(CO)L₂', ox: 'Rh(I)', e: 16, ep: 0.62 },
    { id: 'h2', label: 'RC(O)Rh(H)₂(CO)L₂', ox: 'Rh(III)', e: 18, ep: 0.8 },
  ],
  steps: ['烯烃配位', '1,2-插入（反马氏）', 'CO 配位', 'CO 迁移插入', 'H₂ 氧化加成', '醛的还原消除'],
};

const rx: Reaction = {
  id: 'hydroformylation',
  module: 'organometallic',
  netCharge: 0,
  equation: 'CH₂=CH(CH₂)₃CH₃ + CO + H₂ →（HRh(CO)(PPh₃)₂）CH₃(CH₂)₅CHO（直链醛为主；PPh₃ 画成 PMe₃）',
  view: { target: [0.6, 0, 1.0], dir: [0.3, -0.85, 0.42], dist: 24 },
  atoms,
  bonds,
  centers: { ene: ['C1', 'C2'] },
  lps,
  orbitals: [
    {
      id: 'ins',
      lobes: [
        { between: ['Rh', 'Hr'], w: 0.4, ph: 1 },
        { at: 'C2', par: ['C2', 'Hr'], len: 0.7, w: 0.42, ph: 1 }, { at: 'C2', par: ['Hr', 'C2'], len: 0.6, w: 0.38, ph: -1 },
        { at: 'C1', par: ['C2', 'Hr'], len: 0.55, w: 0.36, ph: -1 }, { at: 'C1', par: ['Hr', 'C2'], len: 0.5, w: 0.34, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'C2'], f: 0.5, r: 0.42 }],
    },
    { id: 'mig', lobes: [{ between: ['Rh', 'C1'], w: 0.45, ph: 1 }, { at: 'Cb', toward: 'C1', len: 0.7, w: 0.42, ph: 1 }, { at: 'Cb', away: 'C1', len: 0.55, w: 0.36, ph: -1 }] },
    { id: 're', lobes: [{ between: ['Rh', 'Cb'], w: 0.45, ph: 1 }, { between: ['Rh', 'Hx'], w: 0.38, ph: 1 }] },
  ],
  arrows: [
    { id: 'k1', from: { bond: ['C1', 'C2'] }, to: { atom: 'Rh' }, bend: 0.4 },
    { id: 'i1', from: { bond: ['Rh', 'Hr'] }, to: { bond: ['C2', 'Hr'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'i2', from: { bond: ['C1', 'C2'] }, to: { bond: ['Rh', 'C1'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'c1', from: { lp: 'cbLP' }, to: { atom: 'Rh' }, bend: 0.4 },
    { id: 'm1', from: { bond: ['Rh', 'C1'] }, to: { bond: ['Cb', 'C1'] }, bend: 0.45 },
    { id: 'm2', from: { bond: ['Cb', 'Ob'] }, to: { atom: 'Ob' }, bend: 0.4 },
    { id: 'h1', from: { bond: ['Hx', 'Hy'] }, to: { bond: ['Rh', 'Hy'] }, bend: 0.4 },
    { id: 'h2', from: { lp: 'rhLP' }, to: { bond: ['Rh', 'Hx'] }, bend: 0.4 },
    { id: 'r1', from: { bond: ['Rh', 'Hx'] }, to: { bond: ['Cb', 'Hx'] }, bend: 0.45 },
    { id: 'r2', from: { bond: ['Rh', 'Cb'] }, to: { atom: 'Rh' }, bend: 0.45 },
  ],
  keyframes: [
    {
      title: 'HRh(CO)L₂ + 1-己烯 + CO + H₂', pos: P[0], q: CO2, arrows: ['k1'], notes: nt('Rh(I) · 16 e⁻'), ep: 0,
      text: '活性物种 HRh(CO)(PPh₃)₂（d⁸，平面四边形，16 电子；由 HRh(CO)(PPh₃)₃ 解离一个膦得到，未画出）。CO 的 C⁻ / O⁺ 是 Lewis 结构的形式电荷。',
    },
    { title: '烯烃配位（TS1‡）', ts: true, pos: P[1], bonds: { 'Rh-C1': 0.25, 'Rh-C2': 0.25 }, q: CO2, arrows: ['k1'], notes: nt('Rh(I)'), ep: 0.07, text: '1-己烯从轴向靠近 Rh，C=C 与 Rh–H 键平行。' },
    {
      title: 'π-烯烃络合物（18 电子）', pos: P[2], bonds: { 'Rh-C1': 0.5, 'Rh-C2': 0.5, 'C1-C2': 1.5 }, q: CO2, arrows: ['i1', 'i2'], orbs: ['ins'], notes: nt('Rh(I) · 18 e⁻'), ep: 0.14,
      text: '取向决定区域选择性：Rh 与末端 CH₂（C1）成键、H 加到 C2 上（反马氏），位阻小，得到直链烷基。',
      orb: 'Rh–H σ 键（满）与烯烃 π*（定性示意）同相重叠，H 进入靠近它的 C2。',
    },
    { title: '1,2-迁移插入（TS2‡）', ts: true, pos: P[3], bonds: { 'Rh-Hr': 0.5, 'C2-Hr': 0.5, 'Rh-C1': 0.75, 'Rh-C2': 0.25, 'C1-C2': 1.25 }, q: CO2, arrows: ['i1', 'i2'], orbs: ['ins'], notes: nt('Rh(I)'), ep: 0.22, text: '四中心过渡态 Rh–H–C2–C1。' },
    {
      title: '直链烷基 RRh(CO)L₂', pos: P[4], bonds: { 'Rh-Hr': 0, 'C2-Hr': 1, 'Rh-C1': 1, 'Rh-C2': 0, 'C1-C2': 1 }, q: CO2, arrows: ['c1'], notes: nt('Rh(I) · 16 e⁻'), ep: 0.3,
      text: '正己基铑。若 Rh 加到 C2 上则得到支链烷基（异构醛），比例取决于配体位阻。',
    },
    { title: 'CO 配位（TS3‡）', ts: true, pos: P[5], bonds: { 'Rh-Cb': 0.5 }, lp: { cbLP: 0.5 }, q: CO2, arrows: ['c1'], notes: nt('Rh(I)'), ep: 0.38, text: '第二个 CO 用碳上的孤对电子配位。' },
    {
      title: 'RRh(CO)₂L₂（18 电子）', pos: P[6], bonds: { 'Rh-Cb': 1 }, lp: { cbLP: 0 }, q: CO2, arrows: ['m1', 'm2'], orbs: ['mig'], notes: nt('Rh(I) · 18 e⁻'), ep: 0.46,
      text: '烷基与新配位的 CO 互为顺式，可以发生迁移插入。',
      orb: 'Rh–C σ 键的电子迁移到 CO 的 π*（碳端系数大，定性示意）。',
    },
    { title: '烷基迁移到 CO（TS4‡）', ts: true, pos: P[7], bonds: { 'Rh-C1': 0.5, 'Cb-C1': 0.5, 'Cb-Ob': 2.5 }, lp: { obX: 0.5 }, q: { Ca: '−', Oa: '+', Cb: '−', Ob: 'δ+', Rh: 'δ+' }, arrows: ['m1', 'm2'], orbs: ['mig'], notes: nt('Rh(I)'), ep: 0.54, text: '烷基带着成键电子迁移到 CO 的碳上，C≡O 变成 C=O。' },
    {
      title: '酰基 RC(O)Rh(CO)L₂', pos: P[8], bonds: { 'Rh-C1': 0, 'Cb-C1': 1, 'Cb-Ob': 2 }, lp: { obX: 1 }, q: ACYL, arrows: ['h1', 'h2'], notes: nt('Rh(I) · 16 e⁻'), ep: 0.62,
      text: '平面四边形酰基铑（16 电子）。酰基碳与 Rh 的键按配位键记账，Cb⁻ / Rh⁺ 只用于记账。',
    },
    { title: 'H₂ 氧化加成（TS5‡）', ts: true, pos: P[9], bonds: { 'Hx-Hy': 0.5, 'Rh-Hx': 0.5, 'Rh-Hy': 0.5 }, lp: { rhLP: 0.5 }, q: ACYL, arrows: ['h1', 'h2'], notes: nt('Rh(I)→Rh(III)'), ep: 0.72, text: '与 Vaska 络合物类似：H₂ 从平面上方加成，原来互为反式的酰基与 CO 弯向一侧。常被认为是决速步（待核实）。' },
    {
      title: 'RC(O)Rh(H)₂(CO)L₂（Rh(III)，18 电子）', pos: P[10], bonds: { 'Hx-Hy': 0, 'Rh-Hx': 1, 'Rh-Hy': 1 }, lp: { rhLP: 0 }, q: ACYL, arrows: ['r1', 'r2'], orbs: ['re'], notes: nt('Rh(III) · 18 e⁻'), ep: 0.8,
      text: '顺式二氢化物，其中一个 H 与酰基相邻。',
      orb: 'Rh–H 与 Rh–C(酰基) 两个 σ 键的电子组合成 C–H 键。',
    },
    { title: '还原消除（TS6‡）', ts: true, pos: P[11], bonds: { 'Rh-Hx': 0.5, 'Cb-Hx': 0.5, 'Rh-Cb': 0.5 }, lp: { rhLP: 0.5 }, q: { Ca: '−', Oa: '+', Cb: 'δ−', Rh: 'δ+' }, arrows: ['r1', 'r2'], orbs: ['re'], notes: nt('Rh(III)→Rh(I)'), ep: 0.9, text: '醛的 C–H 键形成，Rh 收回一对电子。' },
    {
      title: '庚醛 + HRh(CO)L₂', pos: P[12], bonds: { 'Rh-Hx': 0, 'Cb-Hx': 1, 'Rh-Cb': 0 }, lp: { rhLP: 1 }, q: { Ca: '−', Oa: '+' }, notes: nt('Rh(I) · 16 e⁻'), ep: 1,
      text: '得到庚醛（直链），HRh(CO)L₂ 再生（剩下的 H 回到平面内）。净反应：H 与 CHO 加到 C=C 两端。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: 'HRh(CO)L₂' },
      { id: 'TS1', x: 0.07, E: 0.54, type: 'TS', label: '‡' },
      { id: 'I1', x: 0.14, E: 0.42, type: 'I', label: 'π' },
      { id: 'TS2', x: 0.22, E: 0.56, type: 'TS', label: '插入‡' },
      { id: 'I2', x: 0.3, E: 0.34, type: 'I', label: '烷基' },
      { id: 'TS3', x: 0.38, E: 0.38, type: 'TS', label: '‡' },
      { id: 'I3', x: 0.46, E: 0.26, type: 'I', label: '+CO' },
      { id: 'TS4', x: 0.54, E: 0.46, type: 'TS', label: 'CO 插入‡' },
      { id: 'I4', x: 0.62, E: 0.3, type: 'I', label: '酰基' },
      { id: 'TS5', x: 0.72, E: 0.64, type: 'TS', label: 'H₂ OA‡' },
      { id: 'I5', x: 0.8, E: 0.28, type: 'I', label: 'Rh(III)' },
      { id: 'TS6', x: 0.9, E: 0.44, type: 'TS', label: 'RE‡' },
      { id: 'P', x: 1, E: 0.05, type: 'P', label: '醛' },
    ],
  },
  cycle,
  caveats: [
    '决速步一般认为是 H₂ 的氧化加成（Rh–膦体系，待核实），也有体系报道烯烃配位 / 插入决速。',
    'PPh₃ 画成 PMe₃；HRh(CO)(PPh₃)₃ 解离一个膦生成 16 电子活性物种的步骤未画出。氧化加成后配体的重新排列（酰基转到 −z）为示意。',
    'CO 的 C⁻ / O⁺ 为 Lewis 结构的形式电荷；酰基铑中的 Cb⁻ / Rh⁺ 只用于记账（M–C 按配位键处理）。',
  ],
  factors: [
    {
      id: 'lig', label: '配体与区域选择性（l/b）', def: 0,
      options: [
        { label: 'PPh₃（过量，本例）', text: '大位阻膦使 Rh 加到末端碳，以直链醛为主（具体 l/b 比例随条件变化，待核实）。' },
        { label: '双齿大咬角膦（Xantphos 等）', dE: { TS2: -0.03 }, text: '直链选择性进一步提高。' },
        { label: '无膦（HCo(CO)₄，高压）', dE: { TS5: 0.15 }, text: '钴催化需要更高温度和压力，直链选择性较低，常伴随醛的还原。' },
      ],
    },
    {
      id: 'co', label: 'CO 压力', def: 0,
      options: [
        { label: '常规', text: '适中的 CO 压力。' },
        { label: '高 CO 压力', dE: { TS1: 0.1 }, text: 'CO 与烯烃竞争配位，反应变慢，并使膦被 CO 取代，直链选择性下降。' },
      ],
    },
    {
      id: 'iso', label: '副反应：烯烃异构化', def: 0,
      options: [
        { label: '插入后很快捕获 CO（本例）', text: '烷基铑在 β-H 消除前就与 CO 反应。' },
        { label: 'CO 不足', text: '烷基铑发生 β-H 消除（插入的逆反应），使双键向链内迁移，生成内烯烃。', jump: 'heck' },
      ],
    },
  ],
};
export default rx;
