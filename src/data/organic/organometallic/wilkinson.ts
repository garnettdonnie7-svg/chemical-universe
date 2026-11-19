import type { AtomDef, BondDef, CycleDef, LpDef, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, fill2, tet3, vadd, vcross, vdot, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Wilkinson hydrogenation (hydride route): cyclohexene + H2 →（RhCl(PPh3)3）cyclohexane.
 * Active species RhCl(PPh3)2 (after loss of one PPh3), PPh3 drawn as PMe3.
 * Steps: H2 oxidative addition (cis-dihydride) → alkene coordination → migratory insertion (Ha → C1, Rh–C2) →
 *        C2–Hb reductive elimination. Both H atoms reach the same alkene face (syn addition).
 * Rh at origin; P trans along ±y; Cl at −x; Ha at +x, Hb at +z after oxidative addition; alkene binds at −z.
 * After insertion the cyclohexyl turns about the Rh–C2 bond so that Hb can move next to C2 (five-coordinate,
 * fluxional alkyl hydride).
 */
const Z: Vec3 = [0, 0, 1];
const O: Vec3 = [0, 0, 0];
const xz = (a: number, r = 1): Vec3 => [r * Math.cos(a * D2R), 0, r * Math.sin(a * D2R)];
const rot = (p: Vec3, c: Vec3, k: Vec3, ang: number): Vec3 => {
  const K = vnorm(k);
  const v = vsub(p, c);
  const a = ang * D2R;
  return vadd(c, vadd(vadd(vmul(v, Math.cos(a)), vmul(vcross(K, v), Math.sin(a))), vmul(K, vdot(K, v) * (1 - Math.cos(a)))));
};

/* cyclohexene / cyclohexyl template: C1–C2 along x (half-length L), ring towards −y, tilted down about x by tilt° */
const TILT = 60;
function tmpl(L: number): Pos {
  const raw: Pos = {
    C1: [L, 0, 0], C2: [-L, 0, 0], C6: [L + 0.82, -1.26, 0], C3: [-L - 0.82, -1.26, 0], C5: [0.72, -2.5, -0.3], C4: [-0.72, -2.5, 0.3],
    H1: vfrom([L, 0, 0], [0.545, 0.839, -0.2], 1.08), H2: vfrom([-L, 0, 0], [-0.545, 0.839, -0.2], 1.08),
  };
  const t = TILT * D2R;
  const o: Pos = {};
  for (const k in raw) {
    const [x, y, z] = raw[k];
    o[k] = [x, y * Math.cos(t) - z * Math.sin(t), y * Math.sin(t) + z * Math.cos(t)];
  }
  return o;
}
/* rigid placement: local anchor A with local up u and hint h → global anchor G, up U, hint H */
function place(loc: Pos, A: Vec3, u: Vec3, h: Vec3, G: Vec3, U: Vec3, H: Vec3): Pos {
  const [a1, a2, a3] = basis(u, h);
  const [b1, b2, b3] = basis(U, H);
  const o: Pos = {};
  for (const k in loc) {
    const d = vsub(loc[k], A);
    o[k] = vadd(G, vadd(vadd(vmul(b1, vdot(d, a1)), vmul(b2, vdot(d, a2))), vmul(b3, vdot(d, a3))));
  }
  return o;
}
const alkene = (M: Vec3, L: number): Pos => {
  const t = tmpl(L);
  return place(t, [0, 0, 0], Z, [1, 0, 0], M, vnorm(vsub(O, M)), [1, 0, 0]);
};

/* sp3 cyclohexyl after insertion: C1 carries Ha (towards the Rh face), C2 bonded to Rh */
function alkyl(C2pos: Vec3, rho: number, L = 0.765): Pos {
  const t = tmpl(L);
  delete t.H1;
  delete t.H2;
  /* local "up" at C2 (towards Rh) and at C1 (Ha): the fill2 direction with larger z */
  const pick = (c: string, a: string, b: string) => {
    const [d1, d2] = fill2(t[c], t[a], t[b]);
    return d1[2] > d2[2] ? [d1, d2] : [d2, d1];
  };
  const [u2, h2] = pick('C2', 'C1', 'C3');
  const [u1, h1] = pick('C1', 'C2', 'C6');
  t.H2 = vfrom(t.C2, h2, 1.09);
  t.H1 = vfrom(t.C1, h1, 1.09);
  t.Ha = vfrom(t.C1, u1, 1.09);
  const placed = place(t, t.C2, u2, vsub(t.C1, t.C2), C2pos, vnorm(vsub(O, C2pos)), [1, 0, 0]);
  if (!rho) return placed;
  const o: Pos = {};
  for (const k in placed) o[k] = rot(placed[k], C2pos, vsub(C2pos, O), rho);
  return o;
}

/* ---------- frames ---------- */
const RHO = 120;
const HBA = -30;
const C2_INS = xz(255, 2.08);
const n101 = vnorm([1, 0, 1]);
const hh = vnorm([-1, 0, 1]);
const h2At = (m: number, d: number): Pos => ({ Ha: vfrom(vmul(n101, m), hh, -d / 2), Hb: vfrom(vmul(n101, m), hh, d / 2) });
const FAR: Vec3 = [0.4, 0.3, -5.4];
const HaI1 = xz(0, 1.52);
const HbI1 = xz(90, 1.52);
const ins = alkyl(C2_INS, 0);
/* insertion TS: planar Rh–Ha–C1–C2 */
const ts3: Pos = (() => {
  const a = alkene(vfrom(O, [0.05, 0, -1], 2.16), 0.71);
  /* H1 halfway between its sp2 (alkene) and sp3 (alkyl) directions */
  const i = alkyl(C2_INS, 0);
  const a2 = alkene([0, 0, -2.12], 0.7);
  a.H1 = vfrom(a.C1, vadd(vnorm(vsub(a2.H1, a2.C1)), vnorm(vsub(i.H1, i.C1))), 1.09);
  a.H2 = vfrom(a.C2, vadd(vnorm(vsub(a2.H2, a2.C2)), vnorm(vsub(i.H2, i.C2))), 1.09);
  return { ...a, Ha: [1.25, 0, -0.9] };
})();
const FR: Pos[] = [
  { ...h2At(4.2, 0.74), ...alkene(FAR, 0.67) },
  { ...h2At(1.75, 0.9), ...alkene(FAR, 0.67) },
  { Ha: HaI1, Hb: HbI1, ...alkene(FAR, 0.67) },
  { Ha: HaI1, Hb: HbI1, ...alkene([0, 0, -2.95], 0.67) },
  { Ha: HaI1, Hb: HbI1, ...alkene([0, 0, -2.12], 0.7) },
  { Hb: xz(85, 1.53), ...ts3 },
  { Hb: xz(80, 1.53), ...ins },
  { Hb: xz((80 + HBA) / 2, 1.53), ...alkyl(C2_INS, RHO * 0.5) },
  { Hb: xz(HBA, 1.53), ...alkyl(C2_INS, RHO) },
  { Hb: xz(HBA - 25, 1.6), ...alkyl(xz(262, 2.18), RHO) },
  { ...((): Pos => { const a = alkyl(xz(262, 2.18), RHO); const d: Vec3 = vmul(vnorm([0.6, 0, -1]), 2.6); const o: Pos = {}; for (const k in a) o[k] = vadd(a[k], d); o.Hb = vadd(xz(HBA - 25, 1.6), d); return o; })() },
];
/* Hb on C2 in the product must sit at the C2 site that Rh vacated: fix the last frames by placing Hb along C2→Rh */
FR[10].Hb = vfrom(FR[10].C2, vsub(vadd(O, vmul(vnorm([0.6, 0, -1]), 2.6)), FR[10].C2), 1.09);
const RP = 30;
const lig = (tag: string, u: Vec3, roll: number): Pos => {
  const P = vfrom(O, u, 2.3);
  const o: Pos = { ['P' + tag]: P };
  tet3(vnorm(u), Z, roll).forEach((d, k) => {
    const c = `M${tag}${'abc'[k]}`;
    o[c] = vfrom(P, d, 1.82);
    tet3(d, Z, 60).forEach((h, j) => (o[c + (j + 1)] = vfrom(o[c], h, 1.09)));
  });
  return o;
};
const PB = 25 * D2R;
const LIG: Pos = { ...lig('1', [0, Math.cos(PB), Math.sin(PB)], RP), ...lig('2', [0, -Math.cos(PB), Math.sin(PB)], 105), Cl: xz(165, 2.38) };
const memo: Record<string, Vec3> = {};
const P = FR.map((f) => {
  const o: Pos = { Rh: O, ...LIG, ...f };
  return addH(o, [['C2', 'C3'], ['C3', 'C4'], ['C4', 'C5'], ['C5', 'C6'], ['C6', 'C1']], { C3: ['H3a', 'H3b'], C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'], C6: ['H6a', 'H6b'] }, memo);
});

/* ---------- atoms & bonds ---------- */
const atoms: AtomDef[] = [{ id: 'Rh', el: 'Rh' }, { id: 'Cl', el: 'Cl' }];
const bonds: BondDef[] = [{ a: 'Rh', b: 'Cl', o: 1 }];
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
['C1', 'C2', 'C3', 'C4', 'C5', 'C6'].forEach((id) => atoms.push({ id, el: 'C' }));
['Ha', 'Hb', 'H1', 'H2', 'H3a', 'H3b', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b'].forEach((id) => atoms.push({ id, el: 'H' }));
bonds.push(
  { a: 'Ha', b: 'Hb', o: 1 }, { a: 'C1', b: 'C2', o: 2 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
  { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 }, { a: 'C4', b: 'H4a', o: 1 }, { a: 'C4', b: 'H4b', o: 1 },
  { a: 'C5', b: 'H5a', o: 1 }, { a: 'C5', b: 'H5b', o: 1 }, { a: 'C6', b: 'H6a', o: 1 }, { a: 'C6', b: 'H6b', o: 1 },
  { a: 'Rh', b: 'Ha', o: 0 }, { a: 'Rh', b: 'Hb', o: 0 }, { a: 'Rh', b: 'C1', o: 0 }, { a: 'Rh', b: 'C2', o: 0 }, { a: 'C1', b: 'Ha', o: 0 }, { a: 'C2', b: 'Hb', o: 0 },
);
const lps: LpDef[] = [
  ...[0, 120, 240].map((az, i) => ({ id: `clL${i + 1}`, atom: 'Cl', away: 'Rh', ang: 70.5, az, hint: Z })),
  { id: 'rhLP', atom: 'Rh', toward: 'Ha' },
];
const nt = (t: string): NoteDef[] => [{ id: 'ox', at: 'Rh', off: [-1.8, 1.2, 1.8], text: t }];

const cycle: CycleDef = {
  title: '催化循环（氢化物路径）',
  nodes: [
    { id: 'rh', label: 'RhClL₂', ox: 'Rh(I)', e: 14, ep: 0 },
    { id: 'h2', label: 'H₂RhClL₂', ox: 'Rh(III)', e: 16, ep: 0.2 },
    { id: 'pi', label: 'H₂RhClL₂(烯烃)', ox: 'Rh(III)', e: 18, ep: 0.4 },
    { id: 'al', label: 'H(R)RhClL₂', ox: 'Rh(III)', e: 16, ep: 0.68 },
  ],
  steps: ['H₂ 氧化加成', '烯烃配位', '迁移插入', 'C–H 还原消除'],
};

const rx: Reaction = {
  id: 'wilkinson',
  module: 'organometallic',
  netCharge: 0,
  equation: '环己烯 + H₂ →（RhCl(PPh₃)₃，活性物种 RhCl(PPh₃)₂）环己烷（PPh₃ 画成 PMe₃）',
  view: { target: [0.2, -0.4, -1.4], dir: [0.5, -0.62, 0.6], dist: 22 },
  atoms,
  bonds,
  centers: { ene: ['C1', 'C2'] },
  lps,
  orbitals: [
    {
      id: 'oa',
      lobes: [
        { between: ['Ha', 'Hb'], w: 0.38, ph: 1 },
        { at: 'Rh', toward: 'Ha', len: 0.95, w: 0.55, ph: 1 }, { at: 'Rh', toward: 'Hb', len: 0.95, w: 0.55, ph: -1 },
        { at: 'Ha', away: 'Hb', len: 0.45, w: 0.3, ph: 1 }, { at: 'Hb', away: 'Ha', len: 0.45, w: 0.3, ph: -1 },
      ],
      nodes: [{ between: ['Ha', 'Hb'], f: 0.5, r: 0.35 }],
    },
    {
      id: 'ins',
      lobes: [
        { between: ['Rh', 'Ha'], w: 0.4, ph: 1 },
        { at: 'C1', toward: 'Ha', len: 0.7, w: 0.42, ph: 1 }, { at: 'C1', away: 'Ha', len: 0.6, w: 0.38, ph: -1 },
        { at: 'C2', par: ['C1', 'Ha'], len: 0.6, w: 0.38, ph: -1 }, { at: 'C2', par: ['Ha', 'C1'], len: 0.55, w: 0.36, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'C2'], f: 0.5, r: 0.42 }],
    },
    { id: 're', lobes: [{ between: ['Rh', 'C2'], w: 0.45, ph: 1 }, { between: ['Rh', 'Hb'], w: 0.38, ph: 1 }] },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'rhLP' }, to: { bond: ['Rh', 'Ha'] }, bend: 0.4 },
    { id: 'a2', from: { bond: ['Ha', 'Hb'] }, to: { bond: ['Rh', 'Hb'] }, bend: 0.4 },
    { id: 'k1', from: { bond: ['C1', 'C2'] }, to: { atom: 'Rh' }, bend: 0.4 },
    { id: 'm1', from: { bond: ['Rh', 'Ha'] }, to: { bond: ['C1', 'Ha'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'm2', from: { bond: ['C1', 'C2'] }, to: { bond: ['Rh', 'C2'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'r1', from: { bond: ['Rh', 'C2'] }, to: { bond: ['C2', 'Hb'] }, bend: 0.45 },
    { id: 'r2', from: { bond: ['Rh', 'Hb'] }, to: { atom: 'Rh' }, bend: 0.45 },
  ],
  keyframes: [
    {
      title: 'RhCl(PPh₃)₂ + H₂ + 环己烯', pos: P[0], arrows: ['a1', 'a2'], orbs: ['oa'], notes: nt('Rh(I) · 14 e⁻'), ep: 0,
      text: 'RhCl(PPh₃)₃（16 电子）先解离一个膦，生成 14 电子的 RhCl(PPh₃)₂（d⁸）。H₂ 以侧面靠近 Rh。',
      orb: 'H₂ 的 σ 电子进入 Rh 的空轨道，Rh 的满 d 轨道（示意）反馈到 H₂ 的 σ*（H–H 之间有节面），H–H 键断裂。',
    },
    { title: 'H₂ 氧化加成（TS1‡）', ts: true, pos: P[1], bonds: { 'Ha-Hb': 0.5, 'Rh-Ha': 0.5, 'Rh-Hb': 0.5 }, lp: { rhLP: 0.5 }, arrows: ['a1', 'a2'], orbs: ['oa'], notes: nt('Rh(I)→Rh(III)'), ep: 0.1, text: '协同的三中心过渡态，两个 H 同时与 Rh 成键。' },
    {
      title: '顺式二氢化物 H₂RhCl(PPh₃)₂', pos: P[2], bonds: { 'Ha-Hb': 0, 'Rh-Ha': 1, 'Rh-Hb': 1 }, lp: { rhLP: 0 }, arrows: ['k1'], notes: nt('Rh(III) · 16 e⁻'), ep: 0.2,
      text: '协同氧化加成给出顺式二氢化物，Rh(III)，d⁶，16 电子。',
    },
    { title: '烯烃配位（TS2‡）', ts: true, pos: P[3], bonds: { 'Rh-C1': 0.25, 'Rh-C2': 0.25 }, arrows: ['k1'], notes: nt('Rh(III)'), ep: 0.3, text: '环己烯从空位靠近，C=C 与 Rh–Ha 键平行。' },
    {
      title: 'H₂RhCl(PPh₃)₂(η²-环己烯)', pos: P[4], bonds: { 'Rh-C1': 0.5, 'Rh-C2': 0.5, 'C1-C2': 1.5 }, arrows: ['m1', 'm2'], orbs: ['ins'], notes: nt('Rh(III) · 18 e⁻'), ep: 0.4,
      text: '18 电子的八面体配合物。烯烃与 Ha 互为顺式，可以发生迁移插入。',
      orb: 'Rh–H σ 键（满）与烯烃 π*（定性示意）同相重叠：H 进入靠近它的 C1，π* 在 C1–C2 之间有节面。',
    },
    { title: '迁移插入（TS3‡）', ts: true, pos: P[5], bonds: { 'Rh-Ha': 0.5, 'C1-Ha': 0.5, 'Rh-C1': 0.25, 'Rh-C2': 0.75, 'C1-C2': 1.25 }, arrows: ['m1', 'm2'], orbs: ['ins'], notes: nt('Rh(III)'), ep: 0.54, text: '平面四中心过渡态 Rh–Ha–C1–C2：H 与 Rh 加到烯烃的同一面（顺式）。常被认为是决速步。' },
    {
      title: '烷基氢化物 H(C₆H₁₁)RhCl(PPh₃)₂', pos: P[6], bonds: { 'Rh-Ha': 0, 'C1-Ha': 1, 'Rh-C1': 0, 'Rh-C2': 1, 'C1-C2': 1 }, notes: nt('Rh(III) · 16 e⁻'), ep: 0.68,
      text: 'Ha 已加到 C1 上，C2 与 Rh 成 σ 键。五配位的 16 电子物种构型可变：环己基绕 Rh–C2 键转动，Hb 移到 C2 旁边（顺式）。',
    },
    { title: '绕 Rh–C2 键转动', pos: P[7], notes: nt('Rh(III) · 16 e⁻'), ep: 0.72, text: '同一中间体的构象 / 构型变化（示意）。' },
    {
      title: 'Hb 与 C2 顺式', pos: P[8], arrows: ['r1', 'r2'], orbs: ['re'], notes: nt('Rh(III) · 16 e⁻'), ep: 0.76,
      text: 'Hb 与 C2 相邻，准备还原消除。',
      orb: 'Rh–C2 与 Rh–Hb 两个 σ 键的电子组合成 C2–Hb σ 键，Rh 收回一对电子。',
    },
    { title: 'C–H 还原消除（TS4‡）', ts: true, pos: P[9], bonds: { 'Rh-C2': 0.5, 'Rh-Hb': 0.5, 'C2-Hb': 0.5 }, lp: { rhLP: 0.5 }, arrows: ['r1', 'r2'], orbs: ['re'], notes: nt('Rh(III)→Rh(I)'), ep: 0.88, text: 'Hb 从 Rh 一侧进入 C2，C2 构型保持：两个 H 都加在烯烃原来朝向 Rh 的那一面。' },
    {
      title: '环己烷 + RhCl(PPh₃)₂', pos: P[10], bonds: { 'Rh-C2': 0, 'Rh-Hb': 0, 'C2-Hb': 1 }, lp: { rhLP: 1 }, notes: nt('Rh(I) · 14 e⁻'), ep: 1,
      text: '得到环己烷，14 电子的 RhCl(PPh₃)₂ 再生。净结果：H₂ 对 C=C 的顺式加成。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.55, type: 'R', label: 'RhClL₂' },
      { id: 'TS1', x: 0.1, E: 0.62, type: 'TS', label: 'OA‡' },
      { id: 'I1', x: 0.2, E: 0.4, type: 'I', label: 'H₂RhClL₂' },
      { id: 'TS2', x: 0.3, E: 0.46, type: 'TS', label: '‡' },
      { id: 'I2', x: 0.4, E: 0.36, type: 'I', label: '烯烃络合物' },
      { id: 'TS3', x: 0.54, E: 0.68, type: 'TS', label: '插入‡' },
      { id: 'I3', x: 0.68, E: 0.3, type: 'I', label: '烷基氢化物' },
      { id: 'TS4', x: 0.88, E: 0.46, type: 'TS', label: 'RE‡' },
      { id: 'P', x: 1, E: 0.05, type: 'P', label: '环己烷' },
    ],
  },
  cycle,
  caveats: [
    '活性物种 RhCl(PPh₃)₂ 由 RhCl(PPh₃)₃ 解离一个膦生成（未画出）；PPh₃ 画成 PMe₃。另有二聚体 [RhCl(PPh₃)₂]₂ 等非生产性物种。',
    '本页为“氢化物路径”（先加 H₂、后配位烯烃）。决速步通常认为是迁移插入（待核实）。',
    '插入后的五配位烷基氢化物画成环己基绕 Rh–C2 键转动、Hb 移到 C2 旁边；这是为满足还原消除的顺式要求而画的示意构型。',
    'Rh 的价电子数按离子法计数；Lewis 形式电荷不用于 Rh。',
  ],
  factors: [
    {
      id: 'sub', label: '烯烃取代程度', def: 0,
      options: [
        { label: '二取代（环己烯，本例）', text: '反应顺利。' },
        { label: '单取代末端烯烃', dE: { TS2: -0.05, TS3: -0.05 }, text: '位阻最小，配位和插入最快。' },
        { label: '三 / 四取代烯烃', dE: { TS2: 0.2, TS3: 0.2 }, text: '位阻大，几乎不被氢化：可选择性地只还原位阻小的双键。' },
      ],
    },
    {
      id: 'pph3', label: '外加 PPh₃', def: 0,
      options: [
        { label: '不加（本例）', text: '膦解离生成活性物种。' },
        { label: '加入过量 PPh₃', dE: { TS1: 0.15, TS2: 0.15 }, text: '抑制膦解离，活性物种浓度下降，反应变慢。' },
      ],
    },
    {
      id: 'stereo', label: '立体化学（Stereochemistry）', def: 0,
      options: [
        { label: '环己烯（本例）', text: '两个 H 加到同一面（顺式加成）。' },
        { label: '1,2-二甲基环己烯', text: '顺式加成得到顺-1,2-二甲基环己烷。' },
        { label: '对比：溶解金属还原炔烃', text: '自由基负离子路径得到反式加成产物。', jump: 'dissolving-metal-alkyne' },
      ],
    },
  ],
};
export default rx;
