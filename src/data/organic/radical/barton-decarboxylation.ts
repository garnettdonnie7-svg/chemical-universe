import type { AtomDef, BondDef, Keyframe, LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, vadd, vcross, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Barton decarboxylation (chain), drawn for the Barton ester of isobutyric acid, Bu3SnH (Me3Sn in the picture):
 *   Me3Sn• adds to the thione S of the N-acyloxypyridine-2-thione → C2 radical
 *   N–O homolysis (aromatisation of the pyridine) → 2-(stannylthio)pyridine + i-PrCO2•
 *   i-PrCO2• → i-Pr• + CO2 (very fast)
 *   i-Pr• + Me3SnH → propane + Me3Sn•
 * Frames: R, TS1, I1, TS2, I2, TS3, I3, TS4, P. The pyridine ring lies in the xy plane with N at the origin.
 */
function nerf(a: Vec3, b: Vec3, c: Vec3, len: number, ang: number, dih: number): Vec3 {
  const bc = vnorm(vsub(c, b));
  const n = vnorm(vcross(vsub(b, a), bc));
  const m = vcross(n, bc);
  const A = ang * D2R;
  const T = dih * D2R;
  return vadd(c, vadd(vmul(bc, -len * Math.cos(A)), vadd(vmul(m, len * Math.sin(A) * Math.cos(T)), vmul(n, len * Math.sin(A) * Math.sin(T)))));
}
const me3 = (Sn: Vec3, u: Vec3, th: number, pre: string): Pos => {
  const [, e1, e2] = basis(u, [1, 0, 0]);
  const o: Pos = {};
  [0, 1, 2].forEach((k) => {
    const ph = (30 + 120 * k) * D2R;
    o[pre + (k + 1)] = vfrom(Sn, vadd(vmul(u, Math.cos(th * D2R)), vadd(vmul(e1, Math.sin(th * D2R) * Math.cos(ph)), vmul(e2, Math.sin(th * D2R) * Math.sin(ph)))), 2.16);
  });
  return o;
};
/* frame table */
const T = [
  { cs: 1.68, no: 1.39, ssn: 3.4, oc: 1.36, cco: 1.2, ccc: 1.51, ci: 109.5 },
  { cs: 1.72, no: 1.4, ssn: 2.8, oc: 1.36, cco: 1.2, ccc: 1.51, ci: 109.5 },
  { cs: 1.78, no: 1.42, ssn: 2.45, oc: 1.36, cco: 1.2, ccc: 1.51, ci: 109.5 },
  { cs: 1.77, no: 1.9, ssn: 2.45, oc: 1.3, cco: 1.2, ccc: 1.52, ci: 109.5 },
  { cs: 1.76, no: 2.9, ssn: 2.45, oc: 1.26, cco: 1.24, ccc: 1.54, ci: 109.5 },
  { cs: 1.76, no: 3.2, ssn: 2.45, oc: 1.2, cco: 1.2, ccc: 2.0, ci: 100 },
  { cs: 1.76, no: 3.4, ssn: 2.45, oc: 1.16, cco: 1.16, ccc: 3.1, ci: 90 },
  { cs: 1.76, no: 3.4, ssn: 2.45, oc: 1.16, cco: 1.16, ccc: 3.3, ci: 82 },
  { cs: 1.76, no: 3.4, ssn: 2.45, oc: 1.16, cco: 1.16, ccc: 3.4, ci: 70.5 },
];
function build(): Pos[] {
  const memo: Record<string, Vec3> = {};
  /* pyridine ring (regular hexagon, 1.39 Å), N at the origin, C2 at +x side */
  const R = 1.39;
  const cen: Vec3 = [0, R, 0];
  const ring = ['N', 'C2', 'C3', 'C4', 'C5', 'C6'];
  const base: Pos = {};
  ring.forEach((k, i) => {
    const a = (-90 + 60 * i) * D2R;
    base[k] = vadd(cen, [R * Math.cos(a), R * Math.sin(a), 0]);
  });
  return T.map((t, s) => {
    const p: Pos = { ...base };
    const out = (k: string) => vnorm(vsub(p[k], cen));
    p.S = vfrom(p.C2, out('C2'), t.cs);
    /* N–O–C(=O)–R: O in the ring plane, the acyloxy plane perpendicular to the ring */
    const uO = out('N');
    p.Oa = vfrom(p.N, uO, t.no);
    const O0 = vfrom(p.N, uO, 1.39);
    const Cc0 = nerf(p.C2, p.N, O0, 1.36, 113, 90);
    const dOC = vnorm(vsub(Cc0, O0));
    /* after N–O cleavage the acyloxy radical stays; Cc placed from Oa */
    p.Cc = vfrom(p.Oa, dOC, t.oc);
    const Oc0 = nerf(p.N, O0, Cc0, 1.2, 124, 0);
    const dOc = vnorm(vsub(Oc0, Cc0));
    p.Oc = vfrom(p.Cc, dOc, t.cco);
    const Ci0 = nerf(p.N, O0, Cc0, 1.51, 111, 180);
    const uCi = vnorm(vsub(Ci0, Cc0));
    p.Ci = vfrom(p.Cc, uCi, t.ccc);
    if (s >= 5) {
      /* CO2 straightens: Oa–Cc–Oc linear */
      const ax = vnorm(vsub(p.Oc, p.Oa));
      const m = vlerp(p.Oa, p.Oc, 0.5);
      const f = s === 5 ? 0.5 : 1;
      p.Cc = vlerp(p.Cc, m, f);
      p.Oa = vlerp(p.Oa, vfrom(p.Cc, ax, -t.oc), f);
      p.Oc = vlerp(p.Oc, vfrom(p.Cc, ax, t.cco), f);
    }
    /* isopropyl on Ci: H and two Me around the Cc→Ci axis */
    const [, e1, e2] = basis(uCi, [0, 0, 1]);
    const sub = (ph: number) => vnorm(vadd(vmul(uCi, -Math.cos(t.ci * D2R)), vadd(vmul(e1, Math.sin(t.ci * D2R) * Math.cos(ph * D2R)), vmul(e2, Math.sin(t.ci * D2R) * Math.sin(ph * D2R)))));
    p.Hi = vfrom(p.Ci, sub(90), 1.09);
    p.Cm1 = vfrom(p.Ci, sub(210), 1.52);
    p.Cm2 = vfrom(p.Ci, sub(330), 1.52);
    /* Sn• adds to S from −z (the acyloxy group sits on +z) */
    const uS = vnorm(vadd(out('C2'), [0, 0, -1.6]));
    p.Sna = vfrom(p.S, uS, t.ssn);
    Object.assign(p, me3(p.Sna, vmul(uS, -1), s === 0 ? 105 : s === 1 ? 102 : 109.5, 'Ma'));
    /* Me3SnH beyond Ci */
    const dCH = s <= 6 ? 3.3 : s === 7 ? 1.45 : 1.09;
    const dSnH = s <= 6 ? 1.72 : s === 7 ? 1.95 : 3.2;
    p.Hs = vfrom(p.Ci, uCi, dCH);
    p.Snb = vfrom(p.Hs, uCi, dSnH);
    Object.assign(p, me3(p.Snb, vmul(uCi, -1), s <= 6 ? 109.5 : s === 7 ? 100 : 105, 'Mb'));
    const heavy: [string, string][] = [['C2', 'C3'], ['C3', 'C4'], ['C4', 'C5'], ['C5', 'C6'], ['C6', 'N'], ['N', 'C2'], ['Ci', 'Cm1'], ['Ci', 'Cm2'], ['Ci', 'Hi']];
    ['Ma1', 'Ma2', 'Ma3', 'Mb1', 'Mb2', 'Mb3'].forEach((m) => heavy.push([m[1] === 'a' ? 'Sna' : 'Snb', m]));
    const hs: Record<string, string[]> = { C3: ['H3'], C4: ['H4'], C5: ['H5'], C6: ['H6'], Cm1: ['Hm1', 'Hm2', 'Hm3'], Cm2: ['Hm4', 'Hm5', 'Hm6'] };
    ['Ma1', 'Ma2', 'Ma3', 'Mb1', 'Mb2', 'Mb3'].forEach((m) => (hs[m] = [m + 'h1', m + 'h2', m + 'h3']));
    return addH(p, heavy, hs, memo);
  });
}

const F = build();
const SnMe = ['Ma1', 'Ma2', 'Ma3', 'Mb1', 'Mb2', 'Mb3'];
const atoms: AtomDef[] = [
  { id: 'N', el: 'N' }, ...['C2', 'C3', 'C4', 'C5', 'C6', 'Cc', 'Ci', 'Cm1', 'Cm2', ...SnMe].map((id) => ({ id, el: 'C' })), { id: 'S', el: 'S' }, { id: 'Oa', el: 'O' }, { id: 'Oc', el: 'O' },
  { id: 'Sna', el: 'Sn' }, { id: 'Snb', el: 'Sn' },
  ...['H3', 'H4', 'H5', 'H6', 'Hi', 'Hs', 'Hm1', 'Hm2', 'Hm3', 'Hm4', 'Hm5', 'Hm6', ...SnMe.flatMap((m) => [m + 'h1', m + 'h2', m + 'h3'])].map((id) => ({ id, el: 'H' })),
];
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const bonds: BondDef[] = [
  { a: 'N', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 2 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 2 }, { a: 'C6', b: 'N', o: 1 },
  { a: 'C2', b: 'S', o: 2 }, { a: 'N', b: 'Oa', o: 1 }, { a: 'Oa', b: 'Cc', o: 1 }, { a: 'Cc', b: 'Oc', o: 2 }, { a: 'Cc', b: 'Ci', o: 1 },
  ...hb('C3', ['H3']), ...hb('C4', ['H4']), ...hb('C5', ['H5']), ...hb('C6', ['H6']),
  { a: 'Ci', b: 'Hi', o: 1 }, { a: 'Ci', b: 'Cm1', o: 1 }, { a: 'Ci', b: 'Cm2', o: 1 }, ...hb('Cm1', ['Hm1', 'Hm2', 'Hm3']), ...hb('Cm2', ['Hm4', 'Hm5', 'Hm6']),
  { a: 'S', b: 'Sna', o: 0 }, { a: 'Snb', b: 'Hs', o: 1 }, { a: 'Ci', b: 'Hs', o: 0 },
  ...SnMe.flatMap((m) => [{ a: m[1] === 'a' ? 'Sna' : 'Snb', b: m, o: 1 }, ...hb(m, [m + 'h1', m + 'h2', m + 'h3'])]),
];
const lps: LpDef[] = [
  { id: 's1', atom: 'S', away: 'C2', ang: 60, az: 0, ref: 'N' }, { id: 's2', atom: 'S', away: 'C2', ang: 60, az: 180, ref: 'N' },
  { id: 'n1', atom: 'N', away: 'Oa', ang: 90, az: 90, ref: 'C2', on: 1 },
  { id: 'a1', atom: 'Oa', tet: ['N', 'Cc'], k: 0 }, { id: 'a2', atom: 'Oa', tet: ['N', 'Cc'], k: 1 },
  { id: 'c1', atom: 'Oc', away: 'Cc', ang: 60, az: 0, ref: 'Oa' }, { id: 'c2', atom: 'Oc', away: 'Cc', ang: 60, az: 180, ref: 'Oa' },
  { id: 'sa', atom: 'Sna', e: 1, toward: 'S' },
  { id: 'c2r', atom: 'C2', e: 1, away: 'S', ang: 90, az: 90, ref: 'N', on: 0 },
  { id: 'oar', atom: 'Oa', e: 1, toward: 'N', on: 0 },
  { id: 'cir', atom: 'Ci', e: 1, toward: 'Hs', on: 0 },
  { id: 'sb', atom: 'Snb', e: 1, toward: 'Hs', on: 0 },
];
const B2 = (a: string, b: string) => [a, b] as [string, string];
const keyframes: Keyframe[] = [
  {
    title: 'Bu₃Sn• + Barton 酯', pos: F[0], radicals: ['Sna'], arrows: ['f1', 'f2', 'f3'], ep: 0,
    text: '羧酸先与 N-羟基吡啶-2-硫酮缩合成 Barton 酯（硫羟肟酸酯）。N–O 键弱；C=S 是自由基的好受体。光照或 AIBN 引发出 Bu₃Sn•（图中从 Bu₃Sn• 开始）。',
  },
  { title: '过渡态 TS1‡（Sn• 加到 S）', ts: true, pos: F[1], bonds: { 'S-Sna': 0.5, 'C2-S': 1.5 }, lp: { sa: 0.5, c2r: 0.5 }, radicals: [], arrows: ['f1', 'f2', 'f3'], ep: 1 / 8, text: '锡自由基进攻亲硫的 C=S。' },
  {
    title: '环上的碳自由基', pos: F[2], bonds: { 'S-Sna': 1, 'C2-S': 1 }, lp: { sa: 0, c2r: 1 }, lpSpec: { s1: { tet: ['C2', 'Sna'], k: 0 }, s2: { tet: ['C2', 'Sna'], k: 1 } }, radicals: ['C2'], exceptions: { C2: 'radical' }, arrows: ['g1', 'g2', 'g3'], orbs: ['frag'], ep: 2 / 8,
    text: '自由基在 C2 上，与弱的 N–O 键相邻。',
    orb: 'C2 的 SOMO 与 N–O 的 σ* 平行（定性示意）：N–O 键断裂的同时形成 C2=N，环变成芳香吡啶——这是断裂的主要驱动力。',
  },
  { title: '过渡态 TS2‡（N–O 断裂，芳构化）', ts: true, pos: F[3], bonds: { 'N-Oa': 0.5, 'N-C2': 1.5 }, lp: { c2r: 0.5, oar: 0.5 }, radicals: [], arrows: ['g1', 'g2', 'g3'], orbs: ['frag'], ep: 3 / 8, text: 'β-断裂：N–O 键均裂。' },
  {
    title: '2-(锡硫基)吡啶 + 酰氧自由基', pos: F[4], bonds: { 'N-Oa': 0, 'N-C2': 2 }, lp: { c2r: 0, oar: 1 },
    lpSpec: { n1: { away: 'C4', ang: 0 }, a1: { away: 'Cc', ang: 70.5, az: 120, ref: 'Oc' }, a2: { away: 'Cc', ang: 70.5, az: 240, ref: 'Oc' }, oar: { away: 'Cc', ang: 70.5, az: 0, ref: 'Oc' } },
    radicals: ['Oa'], exceptions: { Oa: 'radical' }, arrows: ['h1', 'h2', 'h3'], ep: 4 / 8,
    text: '芳香吡啶环形成（N 的孤对电子由参与 π 体系变为环平面内的 σ 孤对）。羧基自由基 RCO₂• 极不稳定。',
  },
  { title: '过渡态 TS3‡（脱羧）', ts: true, pos: F[5], bonds: { 'Cc-Ci': 0.5, 'Oa-Cc': 1.5 }, lp: { oar: 0.5, cir: 0.5 }, radicals: [], arrows: ['h1', 'h2', 'h3'], ep: 5 / 8, text: '失去 CO₂ 极快（速率常数约 10⁹ s⁻¹，示意），生成烷基自由基。' },
  {
    title: '异丙基自由基 + CO₂', pos: F[6], bonds: { 'Cc-Ci': 0, 'Oa-Cc': 2 }, lp: { oar: 0, cir: 1 }, lpSpec: { a1: { away: 'Cc', ang: 60, az: 90, ref: 'Ci' }, a2: { away: 'Cc', ang: 60, az: 270, ref: 'Ci' }, c1: { away: 'Cc', ang: 60, az: 0, ref: 'Ci' }, c2: { away: 'Cc', ang: 60, az: 180, ref: 'Ci' } },
    radicals: ['Ci'], exceptions: { Ci: 'radical' }, arrows: ['k1', 'k2', 'k3'], ep: 6 / 8,
    text: 'CO₂ 放出（熵增，不可逆）。',
  },
  { title: '过渡态 TS4‡（夺取 H 原子）', ts: true, pos: F[7], bonds: { 'Ci-Hs': 0.5, 'Snb-Hs': 0.5 }, lp: { cir: 0.5, sb: 0.5 }, radicals: [], arrows: ['k1', 'k2', 'k3'], ep: 7 / 8, text: '烷基自由基从 Bu₃SnH 夺取 H 原子。' },
  {
    title: '丙烷 + Bu₃Sn•', pos: F[8], bonds: { 'Ci-Hs': 1, 'Snb-Hs': 0 }, lp: { cir: 0, sb: 1 }, radicals: ['Snb'], ep: 1,
    text: '净结果：R–CO₂H → R–H（还原脱羧）。若不加 H 供体，R• 会与另一分子 Barton 酯的 S 反应，得到 2-(烷硫基)吡啶（Barton 脱羧重排）。',
  },
];
const rx: Reaction = {
  id: 'barton-decarboxylation',
  module: 'radical',
  equation: 'i-PrCO₂–N(吡啶-2-硫酮) + Bu₃SnH →（hν 或 AIBN）CH₃CH₂CH₃ + CO₂ + 2-(Bu₃SnS)吡啶（图中 Bu₃Sn 画成 Me₃Sn）',
  netCharge: 0,
  atoms, bonds, lps, keyframes,
  view: { target: [1.5, 1.2, 0.5], dir: [0.45, 0.35, 0.82], dist: 22 },
  orbitals: [
    {
      id: 'frag',
      lobes: [
        { at: 'C2', par: ['N', 'Oa'], len: 0.8, w: 0.48, ph: 1 }, { at: 'C2', par: ['Oa', 'N'], len: 0.65, w: 0.42, ph: -1 },
        { at: 'N', toward: 'Oa', len: 0.45, w: 0.32, ph: -1 }, { at: 'N', away: 'Oa', len: 0.75, w: 0.46, ph: 1 },
        { at: 'Oa', toward: 'N', len: 0.5, w: 0.36, ph: 1 }, { at: 'Oa', away: 'N', len: 0.6, w: 0.4, ph: -1 },
      ],
      nodes: [{ between: ['N', 'Oa'], f: 0.5, r: 0.4 }],
    },
  ],
  arrows: [
    { id: 'f1', half: true, from: { lp: 'sa' }, to: { bond: B2('S', 'Sna') }, bend: 0.4 },
    { id: 'f2', half: true, from: { bond: B2('C2', 'S') }, to: { bond: B2('S', 'Sna') }, bend: 0.5 },
    { id: 'f3', half: true, from: { bond: B2('C2', 'S') }, to: { atom: 'C2' }, bend: 0.6 },
    { id: 'g1', half: true, from: { lp: 'c2r' }, to: { bond: B2('N', 'C2') }, bend: 0.4 },
    { id: 'g2', half: true, from: { bond: B2('N', 'Oa') }, to: { bond: B2('N', 'C2') }, bend: 0.5 },
    { id: 'g3', half: true, from: { bond: B2('N', 'Oa') }, to: { atom: 'Oa' }, bend: 0.6 },
    { id: 'h1', half: true, from: { lp: 'oar' }, to: { bond: B2('Oa', 'Cc') }, bend: 0.4 },
    { id: 'h2', half: true, from: { bond: B2('Cc', 'Ci') }, to: { bond: B2('Oa', 'Cc') }, bend: 0.5 },
    { id: 'h3', half: true, from: { bond: B2('Cc', 'Ci') }, to: { atom: 'Ci' }, bend: 0.6 },
    { id: 'k1', half: true, from: { lp: 'cir' }, to: { bond: B2('Ci', 'Hs') }, bend: 0.4 },
    { id: 'k2', half: true, from: { bond: B2('Snb', 'Hs') }, to: { bond: B2('Ci', 'Hs') }, bend: 0.5 },
    { id: 'k3', half: true, from: { bond: B2('Snb', 'Hs') }, to: { atom: 'Snb' }, bend: 0.6 },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.56, type: 'R', label: 'Bu₃Sn• + Barton 酯' },
      { id: 'TS1', x: 1 / 8, E: 0.64, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 2 / 8, E: 0.5, type: 'I', label: 'C2 自由基' },
      { id: 'TS2', x: 3 / 8, E: 0.58, type: 'TS', label: 'TS2‡（N–O 断裂）' },
      { id: 'I2', x: 4 / 8, E: 0.36, type: 'I', label: 'RCO₂•' },
      { id: 'TS3', x: 5 / 8, E: 0.42, type: 'TS', label: 'TS3‡（−CO₂）' },
      { id: 'I3', x: 6 / 8, E: 0.2, type: 'I', label: 'R• + CO₂' },
      { id: 'TS4', x: 7 / 8, E: 0.34, type: 'TS', label: 'TS4‡' },
      { id: 'P', x: 1, E: 0.06, type: 'P', label: 'R–H + Bu₃Sn•' },
    ],
  },
  caveats: ['Bu₃Sn 画成 Me₃Sn；Barton 酯的制备与链引发未画出。', '能量高低与速率常数为示意。'],
  factors: [
    {
      id: 'trap', label: '自由基的去向（Radical trap）', def: 0,
      options: [
        { label: 'Bu₃SnH / t-BuSH（H 供体）', text: '得到 R–H（还原脱羧）。' },
        { label: '不加捕获剂', text: 'R• 进攻另一分子 Barton 酯的 S，生成 2-吡啶基硫醚 R–S–Py，并放出新的 RCO₂•（链式“脱羧重排”）。' },
        { label: 'CCl₄ / BrCCl₃', text: '卤原子转移，得到 R–Cl / R–Br（Barton 卤代脱羧，类似 Hunsdiecker 反应）。' },
      ],
    },
    {
      id: 'cmp', label: '与 Kolbe 电解比较', def: 0,
      options: [
        { label: 'Barton 脱羧', text: '在溶液中由自由基链反应产生 R•，条件温和，可在复杂分子中使用。' },
        { label: 'Kolbe 电解', text: '在阳极上氧化羧酸根，RCO₂• 脱羧后两个 R• 偶联。', jump: 'kolbe' },
      ],
    },
  ],
};
export default rx;
