import type { AtomDef, BondDef, Keyframe, LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, vadd, vcross, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Barton–McCombie deoxygenation of a secondary alcohol, drawn for isopropyl S-methyl xanthate (Bu3Sn drawn as Me3Sn):
 *   Me3Sn• adds to the thione S → carbon radical (stabilised by O and two S)
 *   β-scission of the O–C(alkyl) bond (driving force: C=O) → isopropyl radical + Me3Sn–S–C(=O)–SMe
 *   i-Pr• + Me3SnH → propane + Me3Sn• (chain)
 * Frames: R, TS1, I1, TS2, I2, TS3, P. The xanthate lies in the xy plane; Sn approaches the thione S from +z.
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
/* per frame: C=S, Cx–O, O–Ci, S–Sn, Cx pyramidalisation; ci = angle of Ci's H / Me from the Ci→O axis
   (109.5 bonded to O, 90 planar radical, 70.5 once H has added on the far face) */
const T = [
  { cs: 1.65, co: 1.33, oc: 1.47, ssn: 3.4, pyr: 0, ci: 109.5 },
  { cs: 1.7, co: 1.33, oc: 1.47, ssn: 2.8, pyr: 0.1, ci: 109.5 },
  { cs: 1.78, co: 1.35, oc: 1.48, ssn: 2.45, pyr: 0.25, ci: 109.5 },
  { cs: 1.78, co: 1.27, oc: 2.0, ssn: 2.45, pyr: 0.12, ci: 100 },
  { cs: 1.77, co: 1.21, oc: 3.1, ssn: 2.45, pyr: 0, ci: 90 },
  { cs: 1.77, co: 1.21, oc: 3.3, ssn: 2.45, pyr: 0, ci: 82 },
  { cs: 1.77, co: 1.21, oc: 3.4, ssn: 2.45, pyr: 0, ci: 70.5 },
];
function build(): Pos[] {
  const memo: Record<string, Vec3> = {};
  const z: Vec3 = [0, 0, 1];
  return T.map((t, s) => {
    const p: Pos = { Cx: [0, 0, 0] };
    const d = (deg: number): Vec3 => [Math.cos(deg * D2R), Math.sin(deg * D2R), 0];
    p.S1 = vfrom(p.Cx, vadd(d(90), [0, 0, -t.pyr]), t.cs);
    p.O = vfrom(p.Cx, vadd(d(210), [0, 0, -t.pyr]), t.co);
    p.S2 = vfrom(p.Cx, vadd(d(330), [0, 0, -t.pyr]), 1.75);
    p.Cs = nerf(p.S1, p.Cx, p.S2, 1.81, 102, 180);
    /* alkyl on O, syn to the thione S; leaves along the O→Ci direction */
    const ci0 = nerf(p.S1, p.Cx, p.O, 1.47, 118, 0);
    const u = vnorm(vsub(ci0, p.O));
    p.Ci = vfrom(p.O, u, t.oc);
    /* isopropyl: H and two Me around the O→Ci axis, flattening as the radical forms */
    const [, e1, e2] = basis(u, z);
    const sub = (ph: number) => vnorm(vadd(vmul(u, -Math.cos(t.ci * D2R)), vadd(vmul(e1, Math.sin(t.ci * D2R) * Math.cos(ph * D2R)), vmul(e2, Math.sin(t.ci * D2R) * Math.sin(ph * D2R)))));
    p.Hi = vfrom(p.Ci, sub(90), 1.09);
    p.Cm1 = vfrom(p.Ci, sub(210), 1.52);
    p.Cm2 = vfrom(p.Ci, sub(330), 1.52);
    /* Sn• adds to S1 from +z; Me3SnH approaches Ci on the far side from O */
    const uS = vnorm(vadd(d(70), [0, 0, 2.2]));
    p.Sna = vfrom(p.S1, uS, t.ssn);
    Object.assign(p, me3(p.Sna, vmul(uS, -1), s === 0 ? 105 : s === 1 ? 102 : 109.5, 'Ma'));
    const dCH = s <= 4 ? 3.2 : s === 5 ? 1.45 : 1.09;
    const dSnH = s <= 4 ? 1.72 : s === 5 ? 1.95 : 3.2;
    const uH = vnorm(vadd(u, [0, 0, -0.3]));
    p.Hs = vfrom(p.Ci, uH, dCH);
    p.Snb = vfrom(p.Hs, uH, dSnH);
    Object.assign(p, me3(p.Snb, vmul(uH, -1), s <= 4 ? 109.5 : s === 5 ? 100 : 105, 'Mb'));
    const heavy: [string, string][] = [['S2', 'Cs'], ['Ci', 'Cm1'], ['Ci', 'Cm2'], ['Sna', 'Ma1'], ['Sna', 'Ma2'], ['Sna', 'Ma3'], ['Snb', 'Mb1'], ['Snb', 'Mb2'], ['Snb', 'Mb3'], ['Ci', 'Hi']];
    const hs: Record<string, string[]> = { Cs: ['Hs1', 'Hs2', 'Hs3'], Cm1: ['Hm1', 'Hm2', 'Hm3'], Cm2: ['Hm4', 'Hm5', 'Hm6'] };
    ['Ma1', 'Ma2', 'Ma3', 'Mb1', 'Mb2', 'Mb3'].forEach((m) => (hs[m] = [m + 'h1', m + 'h2', m + 'h3']));
    return addH(p, heavy, hs, memo);
  });
}

const F = build();
const SnMe = ['Ma1', 'Ma2', 'Ma3', 'Mb1', 'Mb2', 'Mb3'];
const atoms: AtomDef[] = [
  ...['Cx', 'Cs', 'Ci', 'Cm1', 'Cm2', ...SnMe].map((id) => ({ id, el: 'C' })), { id: 'O', el: 'O' }, { id: 'S1', el: 'S' }, { id: 'S2', el: 'S' }, { id: 'Sna', el: 'Sn' }, { id: 'Snb', el: 'Sn' },
  ...['Hi', 'Hs', 'Hs1', 'Hs2', 'Hs3', 'Hm1', 'Hm2', 'Hm3', 'Hm4', 'Hm5', 'Hm6', ...SnMe.flatMap((m) => [m + 'h1', m + 'h2', m + 'h3'])].map((id) => ({ id, el: 'H' })),
];
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const bonds: BondDef[] = [
  { a: 'Cx', b: 'S1', o: 2 }, { a: 'Cx', b: 'O', o: 1 }, { a: 'Cx', b: 'S2', o: 1 }, { a: 'S2', b: 'Cs', o: 1 }, { a: 'O', b: 'Ci', o: 1 },
  { a: 'Ci', b: 'Hi', o: 1 }, { a: 'Ci', b: 'Cm1', o: 1 }, { a: 'Ci', b: 'Cm2', o: 1 }, ...hb('Cs', ['Hs1', 'Hs2', 'Hs3']), ...hb('Cm1', ['Hm1', 'Hm2', 'Hm3']), ...hb('Cm2', ['Hm4', 'Hm5', 'Hm6']),
  { a: 'S1', b: 'Sna', o: 0 }, { a: 'Snb', b: 'Hs', o: 1 }, { a: 'Ci', b: 'Hs', o: 0 },
  ...SnMe.flatMap((m) => [{ a: m[1] === 'a' ? 'Sna' : 'Snb', b: m, o: 1 }, ...hb(m, [m + 'h1', m + 'h2', m + 'h3'])]),
];
const lps: LpDef[] = [
  { id: 's1', atom: 'S1', away: 'Cx', ang: 60, az: 0, ref: 'O' }, { id: 's2', atom: 'S1', away: 'Cx', ang: 60, az: 180, ref: 'O' },
  { id: 't1', atom: 'S2', tet: ['Cx', 'Cs'], k: 0 }, { id: 't2', atom: 'S2', tet: ['Cx', 'Cs'], k: 1 },
  { id: 'o1', atom: 'O', tet: ['Cx', 'Ci'], k: 0 }, { id: 'o2', atom: 'O', tet: ['Cx', 'Ci'], k: 1 },
  { id: 'sa', atom: 'Sna', e: 1, toward: 'S1' },
  { id: 'cx', atom: 'Cx', e: 1, away: 'S1', ang: 90, az: 90, ref: 'O', on: 0 },
  { id: 'ci', atom: 'Ci', e: 1, toward: 'Hs', on: 0 },
  { id: 'sb', atom: 'Snb', e: 1, toward: 'Hs', on: 0 },
];
const B2 = (a: string, b: string) => [a, b] as [string, string];
const keyframes: Keyframe[] = [
  {
    title: 'Bu₃Sn• + 异丙基黄原酸 S-甲酯', pos: F[0], radicals: ['Sna'], arrows: ['f1', 'f2', 'f3'], orbs: ['add'], ep: 0,
    text: '醇先转化为黄原酸酯（ROC(=S)SMe）。C–O 键本身很难均裂；Barton–McCombie 的思路是让锡自由基加到亲硫的 C=S 上，再借助生成强 C=O 键的驱动力切断烷基–O 键。',
    orb: 'Sn• 的 SOMO 与 C=S 的 π*（S 端，定性示意）作用：C=S π 键较弱，S 原子可极化，容易接受自由基加成。',
  },
  { title: '过渡态 TS1‡（Sn• 加到 S 上）', ts: true, pos: F[1], bonds: { 'S1-Sna': 0.5, 'Cx-S1': 1.5 }, lp: { sa: 0.5, cx: 0.5 }, radicals: [], arrows: ['f1', 'f2', 'f3'], orbs: ['add'], ep: 1 / 6, text: '加成可逆。' },
  {
    title: '碳自由基加合物', pos: F[2], bonds: { 'S1-Sna': 1, 'Cx-S1': 1 }, lp: { sa: 0, cx: 1 }, lpSpec: { s1: { tet: ['Cx', 'Sna'], k: 0 }, s2: { tet: ['Cx', 'Sna'], k: 1 } }, radicals: ['Cx'], exceptions: { Cx: 'radical' }, arrows: ['g1', 'g2', 'g3'], ep: 2 / 6,
    text: '自由基中心碳上连着 O 和两个 S，被孤对电子稳定。',
  },
  { title: '过渡态 TS2‡（β-断裂）', ts: true, pos: F[3], bonds: { 'O-Ci': 0.5, 'Cx-O': 1.5 }, lp: { cx: 0.5, ci: 0.5 }, radicals: [], arrows: ['g1', 'g2', 'g3'], ep: 3 / 6, text: '自由基中心 β 位的 O–C(烷基) 键断裂，同时形成 C=O。仲、叔烷基自由基较稳定，断裂较快。' },
  {
    title: '异丙基自由基 + Bu₃SnS–C(=O)SMe', pos: F[4], bonds: { 'O-Ci': 0, 'Cx-O': 2 }, lp: { cx: 0, ci: 1 }, lpSpec: { o1: { away: 'Cx', ang: 60, az: 0, ref: 'S1' }, o2: { away: 'Cx', ang: 60, az: 180, ref: 'S1' } }, radicals: ['Ci'], exceptions: { Ci: 'radical' }, arrows: ['h1', 'h2', 'h3'], orbs: ['somo'], ep: 4 / 6,
    text: '生成的 C=O 与 Sn–S 键都很强，β-断裂不可逆。',
    orb: '仲碳自由基（近平面）的 SOMO 与 Sn–H 的 σ*（H 端，定性示意）作用，夺取 H 原子。',
  },
  { title: '过渡态 TS3‡（夺取 H 原子）', ts: true, pos: F[5], bonds: { 'Ci-Hs': 0.5, 'Snb-Hs': 0.5 }, lp: { ci: 0.5, sb: 0.5 }, radicals: [], arrows: ['h1', 'h2', 'h3'], orbs: ['somo'], ep: 5 / 6, text: 'Sn–H 键弱，H 原子转移快。' },
  {
    title: '丙烷 + Bu₃Sn•', pos: F[6], bonds: { 'Ci-Hs': 1, 'Snb-Hs': 0 }, lp: { ci: 0, sb: 1 }, radicals: ['Snb'], ep: 1,
    text: '净结果：R–OH → R–H（脱氧）。新的 Bu₃Sn• 继续与下一分子黄原酸酯反应（链传递）。',
  },
];
const rx: Reaction = {
  id: 'barton-mccombie',
  module: 'radical',
  equation: 'i-PrOC(=S)SMe + Bu₃SnH →（AIBN，加热）CH₃CH₂CH₃ + Bu₃SnSC(=O)SMe（图中 Bu₃Sn 画成 Me₃Sn）',
  netCharge: 0,
  atoms, bonds, lps, keyframes,
  view: { target: [-0.6, 0.4, 0.8], dir: [0.88, 0.32, 0.35], dist: 20 },
  orbitals: [
    {
      id: 'add',
      lobes: [
        { at: 'Sna', toward: 'S1', len: 0.9, w: 0.55, ph: 1 },
        { at: 'S1', toward: 'Sna', len: 0.8, w: 0.5, ph: 1 }, { at: 'S1', away: 'Sna', len: 0.6, w: 0.42, ph: -1 },
        { at: 'Cx', par: ['S1', 'Sna'], len: 0.65, w: 0.44, ph: -1 }, { at: 'Cx', par: ['Sna', 'S1'], len: 0.65, w: 0.44, ph: 1 },
      ],
      nodes: [{ between: ['Cx', 'S1'], f: 0.5, r: 0.42 }],
    },
    {
      id: 'somo',
      lobes: [
        { at: 'Ci', toward: 'Hs', len: 0.85, w: 0.5, ph: 1 }, { at: 'Ci', away: 'Hs', len: 0.7, w: 0.46, ph: -1 },
        { at: 'Hs', toward: 'Ci', len: 0.45, w: 0.32, ph: 1 }, { at: 'Snb', toward: 'Hs', len: 0.55, w: 0.38, ph: -1 },
      ],
    },
  ],
  arrows: [
    { id: 'f1', half: true, from: { lp: 'sa' }, to: { bond: B2('S1', 'Sna') }, bend: 0.4 },
    { id: 'f2', half: true, from: { bond: B2('Cx', 'S1') }, to: { bond: B2('S1', 'Sna') }, bend: 0.5 },
    { id: 'f3', half: true, from: { bond: B2('Cx', 'S1') }, to: { atom: 'Cx' }, bend: 0.6 },
    { id: 'g1', half: true, from: { lp: 'cx' }, to: { bond: B2('Cx', 'O') }, bend: 0.4 },
    { id: 'g2', half: true, from: { bond: B2('O', 'Ci') }, to: { bond: B2('Cx', 'O') }, bend: 0.5 },
    { id: 'g3', half: true, from: { bond: B2('O', 'Ci') }, to: { atom: 'Ci' }, bend: 0.6 },
    { id: 'h1', half: true, from: { lp: 'ci' }, to: { bond: B2('Ci', 'Hs') }, bend: 0.4 },
    { id: 'h2', half: true, from: { bond: B2('Snb', 'Hs') }, to: { bond: B2('Ci', 'Hs') }, bend: 0.5 },
    { id: 'h3', half: true, from: { bond: B2('Snb', 'Hs') }, to: { atom: 'Snb' }, bend: 0.6 },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.52, type: 'R', label: 'Bu₃Sn• + 黄原酸酯' },
      { id: 'TS1', x: 1 / 6, E: 0.6, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 2 / 6, E: 0.44, type: 'I', label: '加合自由基' },
      { id: 'TS2', x: 3 / 6, E: 0.64, type: 'TS', label: 'TS2‡（β-断裂）' },
      { id: 'I2', x: 4 / 6, E: 0.28, type: 'I', label: '烷基自由基' },
      { id: 'TS3', x: 5 / 6, E: 0.42, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: 'R–H + Bu₃Sn•' },
    ],
  },
  caveats: ['Bu₃Sn 画成 Me₃Sn；黄原酸酯的制备（NaH / CS₂ / MeI）与链引发未画出。', '能量高低为定性示意。'],
  factors: [
    {
      id: 'alc', label: '醇的类型', def: 0,
      options: [
        { label: '仲醇（本例）', text: '仲烷基自由基较稳定，β-断裂顺利，是最常用的情形。' },
        { label: '伯醇', dE: { TS2: 0.1, I2: 0.08 }, text: '伯烷基自由基不稳定，β-断裂慢，需要更高温度。' },
        { label: '叔醇', dE: { TS2: -0.06, I2: -0.05 }, text: '自由基稳定，但叔醇的黄原酸酯不易制备、易发生 Chugaev 消除。', jump: 'chugaev' },
      ],
    },
    {
      id: 'h', label: 'H 原子供体', def: 0,
      options: [
        { label: 'Bu₃SnH（本例）', text: '高效，但有机锡有毒、难以除净。' },
        { label: '(Me₃Si)₃SiH', dE: { TS3: 0.06 }, text: 'Si–H 稍强，H 转移稍慢，但毒性低，常用作替代。' },
      ],
    },
  ],
};
export default rx;
