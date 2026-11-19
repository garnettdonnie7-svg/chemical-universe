import type { AtomDef, BondDef, Keyframe, LpDef, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, fill2, vadd, vcross, vdot, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, addH, relax } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Hofmann–Löffler–Freytag reaction: N-chloro-N-methylpentylamine in H2SO4, hν → (after NaOH) N-methyl-2-methylpyrrolidine.
 * Atoms: N (with H on N: Hn), Cl, N-methyl Cm, pentyl C1–C2–C3–C4–C5; Hd is the δ-H on C4 that migrates to N.
 *  '' radical stage: hν N–Cl homolysis of the N-chloroammonium → aminium radical cation; 1,5-H shift (six-membered TS)
 *     → δ-carbon radical; C–Cl bond formation (drawn as recombination with the Cl atom; in reality a chain: the carbon
 *     radical abstracts Cl from another N-chloroammonium).
 *  'cyc' base stage: HO⁻ frees the amine; intramolecular SN2 (inversion at C4) closes the pyrrolidinium; HO⁻ removes N–H.
 * The chain is relaxed per frame with N···C4 held at a folded distance.
 */
const CHAIN: DistC[] = [['N', 'C1', 1.5], ['C1', 'C2', 1.53], ['C2', 'C3', 1.53], ['C3', 'C4', 1.53], ['C4', 'C5', 1.53], ['N', 'Cm', 1.49]];
const HS0: Record<string, string[]> = { C1: ['H1a', 'H1b'], C2: ['H2a', 'H2b'], C3: ['H3a', 'H3b'], C5: ['H5a', 'H5b', 'H5c'], Cm: ['Hm1', 'Hm2', 'Hm3'] };
const pairs = (b: DistC[]) => b.map(([a, c]) => [a, c] as [string, string]);
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const seed: Pos = (() => {
  const s: Pos = {};
  ['N', 'C1', 'C2', 'C3', 'C4'].forEach((k, i) => {
    const a = (90 + i * 72) * D2R;
    s[k] = [1.5 * Math.cos(a), 1.5 * Math.sin(a), k === 'C2' ? 0.5 : 0];
  });
  s.Cm = vadd(s.N, [0.3, 1.2, 0.9]);
  s.C5 = vadd(s.C4, [0.9, -0.6, 1.0]);
  s.Cl = vadd(s.N, [0.2, 0.6, -1.6]);
  return s;
})();

/* ---------- stage 1: radical ---------- */
function radical(): Partial<ReactionBody> {
  const memo: Record<string, Vec3> = {};
  /* N···C4, N–Cl (while bonded), sp2 centres */
  const T = [
    { nc4: 3.3, ncl: 1.77, sp2: [] as string[] },
    { nc4: 3.3, ncl: 2.4, sp2: [] as string[] },
    { nc4: 3.05, ncl: 0, sp2: ['N'] },
    { nc4: 2.65, ncl: 0, sp2: [] as string[] },
    { nc4: 3.0, ncl: 0, sp2: ['C4'] },
    { nc4: 3.2, ncl: 0, sp2: [] as string[] },
    { nc4: 3.4, ncl: 0, sp2: [] as string[] },
  ];
  let prev = seed;
  const F: Pos[] = [];
  let uCl: Vec3 = [0, 0, -1];
  let face: Vec3 = [0, 0, -1];
  T.forEach((t, s) => {
    const b: DistC[] = [...CHAIN];
    if (s <= 1) b.push(['N', 'Cl', t.ncl]);
    const ang: Record<string, number> = {};
    t.sp2.forEach((k) => (ang[k] = 120));
    const fixed = s >= 2 ? ['Cl'] : [];
    const r = relax(prev, b, { extra: [['N', 'C4', t.nc4], ['Cm', 'C2', 3.2], ['C5', 'C2', 3.3]], ang, iters: 1500, fixed });
    prev = r;
    const p: Pos = { ...r };
    if (s === 0) uCl = vnorm(vsub(p.Cl, p.N));
    if (s === 1) p.Cl = vfrom(p.N, uCl, t.ncl);
    F.push(p);
  });
  /* C4 hydrogens: Hd points at N (the one that migrates), H4 the other */
  const c4H = (p: Pos) => {
    let [a, c] = fill2(p.C4, p.C3, p.C5);
    if (vdot(a, vsub(p.N, p.C4)) < vdot(c, vsub(p.N, p.C4))) [a, c] = [c, a];
    return [a, c];
  };
  const [dHd] = c4H(F[0]);
  /* open face of the C4 radical (away from N): Cl ends up there */
  {
    const p = F[4];
    /* p-orbital axis of the planar radical (normal of the C3–C4–C5 plane), on the side away from N */
    const n = vnorm(vcross(vsub(p.C3, p.C4), vsub(p.C5, p.C4)));
    face = vdot(n, vsub(p.C4, p.N)) > 0 ? n : vmul(n, -1);
  }
  F.forEach((p, s) => {
    if (s <= 2) p.Hd = vfrom(p.C4, s === 0 || s === 2 ? c4H(p)[0] : dHd, 1.09);
    if (s === 3) {
      const m = vadd(vmul(p.N, 0.48), vmul(p.C4, 0.52));
      p.Hd = m;
    }
    if (s >= 4) p.Hd = vfrom(p.N, vsub(p.C4, p.N), 1.03);
    /* Cl: leaves N, swings to the open face of C4 */
    if (s === 2) p.Cl = vfrom(p.N, uCl, 3.3);
    if (s === 4) p.Cl = vfrom(p.C4, face, 3.2);
    if (s === 5) p.Cl = vfrom(p.C4, face, 2.45);
    if (s === 6) p.Cl = vfrom(p.C4, face, 1.8);
  });
  /* the waypoint between I1 and I2 (Cl travels around the outside) */
  {
    const cen = vmul(vadd(vadd(F[3].N, F[3].C2), F[3].C4), 1 / 3);
    const mid = vmul(vadd(F[2].Cl, F[4].Cl), 0.5);
    F[3].Cl = vfrom(cen, vsub(mid, cen), Math.max(4.2, Math.hypot(...vsub(mid, cen))));
  }
  const G = F.map((p, s) => {
    const heavy: [string, string][] = [...pairs(CHAIN)];
    if (s <= 1) heavy.push(['N', 'Cl']);
    if (s >= 5) heavy.push(['C4', 'Cl']);
    if (s >= 3) heavy.push(['N', 'Hd']);
    if (s <= 3) heavy.push(['C4', 'Hd']);
    return addH(p, heavy, { ...HS0, N: ['Hn'], C4: ['H4'] }, memo);
  });
  const keyframes: Keyframe[] = [
    {
      title: 'N-氯铵离子（H₂SO₄ 中）', pos: G[0], q: { N: '+' }, photo: 'hν：N–Cl 的 σ → σ* 激发，键均裂', arrows: ['p1', 'p2'], ep: 0,
      text: '在浓 H₂SO₄ 中 N-氯胺被质子化。光照（或加热）使弱的 N–Cl 键均裂，生成胺正离子自由基（aminium radical cation）和 Cl•。',
    },
    { title: '激发与均裂（hν / ‡）', ts: true, pos: G[1], bonds: { 'N-Cl': 0.5 }, lp: { nr: 0.5, clr: 0.5 }, q: { N: '+' }, radicals: [], arrows: ['p1', 'p2'], ep: 1 / 6, text: '光子提供能量（能量图中“hν / ‡”不是热活化的过渡态）。' },
    {
      title: '胺正离子自由基 + Cl•', pos: G[2], bonds: { 'N-Cl': 0 }, lp: { nr: 1, clr: 1 }, q: { N: '+' }, radicals: ['N', 'Cl'], exceptions: { N: 'radical' }, arrows: ['h1', 'h2', 'h3'], orbs: ['hat'], ep: 2 / 6,
      text: '带正电的 N 自由基是很强的亲电性氢原子夺取剂。链是柔性的，可以折叠成椅式六元环构象，使 δ-C–H 靠近 N。',
      orb: 'N 的 SOMO 与 δ-C–H 的 σ 轨道（定性示意）在六元环过渡态中对齐：N···H···C 接近直线，环张力小——这就是选择性 1,5-氢迁移的原因。',
    },
    { title: '过渡态 TS2‡（1,5-氢原子迁移）', ts: true, pos: G[3], bonds: { 'C4-Hd': 0.5, 'N-Hd': 0.5 }, lp: { nr: 0.5, c4r: 0.5 }, q: { N: '+' }, radicals: ['Cl'], arrows: ['h1', 'h2', 'h3'], orbs: ['hat'], ep: 3 / 6, text: '六元环（类椅式）过渡态：N、C1、C2、C3、C4 与迁移的 H。' },
    {
      title: 'δ-碳自由基（铵离子）', pos: G[4], bonds: { 'C4-Hd': 0, 'N-Hd': 1 }, lp: { nr: 0, c4r: 1 }, q: { N: '+' }, radicals: ['C4', 'Cl'], exceptions: { C4: 'radical' }, arrows: ['k1', 'k2'], ep: 4 / 6,
      text: '仲碳自由基；N 变成稳定的铵离子（N–H 比 C–H 强，迁移放热）。',
    },
    { title: '过渡态 TS3‡（C–Cl 键形成）', ts: true, pos: G[5], bonds: { 'C4-Cl': 0.5 }, lp: { c4r: 0.5, clr: 0.5 }, q: { N: '+' }, radicals: [], arrows: ['k1', 'k2'], ep: 5 / 6, text: '图中简化为与 Cl 原子结合；实际是链反应：碳自由基从另一分子 N-氯铵夺取 Cl，同时生成新的胺正离子自由基（示意）。' },
    {
      title: 'δ-氯代铵离子', pos: G[6], bonds: { 'C4-Cl': 1 }, lp: { c4r: 0, clr: 0 }, q: { N: '+' }, ep: 1,
      text: '得到 4-氯戊基铵盐。加碱后 N 在分子内取代 Cl，闭合成吡咯烷（切换“阶段”查看）。',
    },
  ];
  return {
    equation: 'n-C₅H₁₁N(Cl)CH₃ →（H₂SO₄，hν）CH₃CHCl(CH₂)₃NH₂⁺CH₃ →（NaOH）N-甲基-2-甲基吡咯烷',
    netCharge: 1,
    atoms: ATOMS(false),
    bonds: [...BASEBONDS, { a: 'N', b: 'Cl', o: 1 }, { a: 'C4', b: 'Cl', o: 0 }, { a: 'C4', b: 'Hd', o: 1 }, { a: 'N', b: 'Hd', o: 0 }],
    lps: [
      { id: 'cl1', atom: 'Cl', away: 'N', ang: 70.5, az: 0, hint: [1, 0, 0] }, { id: 'cl2', atom: 'Cl', away: 'N', ang: 70.5, az: 120, hint: [1, 0, 0] }, { id: 'cl3', atom: 'Cl', away: 'N', ang: 70.5, az: 240, hint: [1, 0, 0] },
      { id: 'clr', atom: 'Cl', e: 1, toward: 'N', on: 0 },
      { id: 'nr', atom: 'N', e: 1, toward: 'Hd', on: 0 },
      { id: 'c4r', atom: 'C4', e: 1, toward: 'Cl', on: 0 },
    ] as LpDef[],
    keyframes,
    orbitals: [
      {
        id: 'hat',
        lobes: [
          { at: 'N', toward: 'Hd', len: 0.8, w: 0.48, ph: 1 }, { at: 'N', away: 'Hd', len: 0.5, w: 0.36, ph: -1 },
          { at: 'Hd', toward: 'N', len: 0.45, w: 0.32, ph: 1 }, { at: 'C4', toward: 'Hd', len: 0.6, w: 0.4, ph: -1 },
        ],
      },
    ],
    arrows: [
      { id: 'p1', half: true, from: { bond: ['N', 'Cl'] }, to: { atom: 'N' }, bend: 0.5 },
      { id: 'p2', half: true, from: { bond: ['N', 'Cl'] }, to: { atom: 'Cl' }, bend: -0.5 },
      { id: 'h1', half: true, from: { lp: 'nr' }, to: { bond: ['N', 'Hd'] }, bend: 0.4 },
      { id: 'h2', half: true, from: { bond: ['C4', 'Hd'] }, to: { bond: ['N', 'Hd'] }, bend: 0.5 },
      { id: 'h3', half: true, from: { bond: ['C4', 'Hd'] }, to: { atom: 'C4' }, bend: 0.6 },
      { id: 'k1', half: true, from: { lp: 'c4r' }, to: { bond: ['C4', 'Cl'] }, bend: 0.4 },
      { id: 'k2', half: true, from: { lp: 'clr' }, to: { bond: ['C4', 'Cl'] }, bend: -0.4 },
    ],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.2, type: 'R', label: 'N-氯铵' },
        { id: 'TS1', x: 1 / 6, E: 0.95, type: 'TS', label: 'hν / ‡' },
        { id: 'I1', x: 2 / 6, E: 0.7, type: 'I', label: '胺正离子自由基' },
        { id: 'TS2', x: 3 / 6, E: 0.78, type: 'TS', label: 'TS2‡（1,5-HAT）' },
        { id: 'I2', x: 4 / 6, E: 0.56, type: 'I', label: 'C 自由基' },
        { id: 'TS3', x: 5 / 6, E: 0.58, type: 'TS', label: 'TS3‡' },
        { id: 'P', x: 1, E: 0.12, type: 'P', label: 'δ-氯代铵' },
      ],
    },
    view: { target: [0, 0, 0], dir: [0.3, 0.35, 0.89], dist: 16 },
  };
}

const ATOMS = (water: boolean): AtomDef[] => [
  { id: 'N', el: 'N' }, { id: 'Cl', el: 'Cl' }, ...['C1', 'C2', 'C3', 'C4', 'C5', 'Cm'].map((id) => ({ id, el: 'C' })),
  ...['Hn', 'Hd', 'H4', ...Object.values(HS0).flat()].map((id) => ({ id, el: 'H' })),
  ...(water ? [{ id: 'Ow1', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Ow2', el: 'O' }, { id: 'Hw2', el: 'H' }] : []),
];
const BASEBONDS: BondDef[] = [
  { a: 'N', b: 'C1', o: 1 }, { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'N', b: 'Cm', o: 1 },
  { a: 'N', b: 'Hn', o: 1 }, { a: 'C4', b: 'H4', o: 1 }, ...Object.entries(HS0).flatMap(([c, h]) => hb(c, h)),
];
const R1 = radical();
const rx: Reaction = {
  id: 'hlf',
  module: 'radical',
  ...(R1 as ReactionBody),
  caveats: ['C–Cl 键的形成画成与 Cl 原子结合；实际为链反应（碳自由基从另一分子 N-氯铵夺取 Cl）。', '碱处理闭环一步只在说明中描述；能量高低为定性示意。'],
  factors: [
    {
      id: 'sel', label: '位置选择性（1,5-HAT）', def: 0,
      options: [
        { label: 'δ-H（六元环过渡态，本例）', text: '六元环过渡态中 N···H···C 可以接近直线，张力最小：几乎只夺取 δ-H。' },
        { label: 'γ-H（五元环）/ ε-H（七元环）', dE: { TS2: 0.12 }, text: '五元环过渡态太紧，N···H···C 弯曲严重；七元环熵损失更大。两者都比 1,5-HAT 慢得多。' },
      ],
    },
    {
      id: 'acid', label: '酸（Acid）', def: 0,
      options: [
        { label: '浓 H₂SO₄（本例）', text: '质子化使 N 自由基带正电，亲电性强，夺氢快、选择性高。' },
        { label: '中性条件', dE: { TS2: 0.1 }, text: '中性的氨基自由基 R₂N• 夺氢较慢，副反应增多。' },
      ],
    },
    {
      id: 'next', label: '后续：闭环', def: 0,
      options: [
        { label: '加 NaOH', text: '游离的胺以孤对电子从背面进攻 C–Cl（分子内 SN2，C4 构型翻转），闭合成 N-甲基-2-甲基吡咯烷。', jump: 'sn2' },
        { label: '相关：Barton 亚硝酸酯光解', text: '同样经 1,5-氢迁移，实现远程 C–H 官能团化。' },
      ],
    },
  ],
};
export default rx;
