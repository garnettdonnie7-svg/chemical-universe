import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, fill2, tet3, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const DN: Vec3 = [0, -1, 0];
const Z: Vec3 = [0, 0, 1];
/* 4-hydroxy-4-methyl-2-pentanone: C3 (the acidic CH2) at the origin, the C2–C3–C4 plane horizontal (xz); π along y */
const dC2 = vnorm([-0.891, 0, 0.454]); // C2–C3–C4 opened to ≈126° (allylic strain in the enone)
const dC4 = vnorm([0.891, 0, 0.454]);
const rotY = (v: Vec3, deg: number): Vec3 => {
  const a = (deg * Math.PI) / 180;
  return [v[0] * Math.cos(a) + v[2] * Math.sin(a), v[1], -v[0] * Math.sin(a) + v[2] * Math.cos(a)];
};
const flat = (d: Vec3, m: number) => vnorm(vlerp(d, vnorm([d[0], 0, d[2]]), m));

/** m3 = sp2 character of C3 (enolate), m4 = sp2 character of C4 (alkene) */
function skel(o: { m3: number; m4: number; c23: number; c34: number; co: number; c4o: number }): Pos {
  const C3: Vec3 = [0, 0, 0];
  const p: Pos = { C3 };
  p.C2 = vfrom(C3, dC2, o.c23);
  const back2 = vnorm(vsub(C3, p.C2));
  p.O2 = vfrom(p.C2, rotY(back2, -122), o.co);
  p.C1 = vfrom(p.C2, rotY(back2, 118), 1.5);
  tet3(rotY(back2, 118), Y, 60).forEach((h, k) => (p['H1' + 'abc'[k]] = vfrom(p.C1, h, 1.09)));
  p.C4 = vfrom(C3, dC4, o.c34);
  const [a3, b3] = fill2(C3, p.C2, p.C4);
  const [up3, dn3] = a3[1] > b3[1] ? [a3, b3] : [b3, a3];
  p.H3a = vfrom(C3, up3, 1.09); // the proton removed (aligned with the C=O π system)
  p.H3b = vfrom(C3, flat(dn3, o.m3), 1.09);
  const back4 = vnorm(vsub(C3, p.C4));
  const dO4 = bent(back4, DN, 109.5);
  p.O4 = vfrom(p.C4, dO4, o.c4o);
  const C4t = p.C4;
  const [m1, m2] = fill2(C4t, C3, vfrom(C4t, dO4, 1.43));
  p.Ma = vfrom(C4t, flat(m1, o.m4), 1.52);
  p.Mb = vfrom(C4t, flat(m2, o.m4), 1.52);
  (['Ma', 'Mb'] as const).forEach((M) => tet3(vnorm(vsub(p[M], C4t)), Y, 0).forEach((h, k) => (p['H' + M + (k + 1)] = vfrom(p[M], h, 1.09))));
  p.H4 = vfrom(p.O4, bent(vnorm(vsub(C4t, p.O4)), [1, 0, 0], 108), 0.97);
  return p;
}
const hydroxideAbove = (H: Vec3, d: number): Pos => {
  const O = vfrom(H, Y, d);
  return { Ob: O, Hb: vfrom(O, vnorm([0.4, 0.92, 0]), 0.97) };
};
const s0 = skel({ m3: 0, m4: 0, c23: 1.51, c34: 1.54, co: 1.22, c4o: 1.43 });
const s1 = skel({ m3: 0.5, m4: 0, c23: 1.45, c34: 1.53, co: 1.25, c4o: 1.44 });
const s2 = skel({ m3: 1, m4: 0, c23: 1.38, c34: 1.52, co: 1.3, c4o: 1.45 });
const s3 = skel({ m3: 1, m4: 0.5, c23: 1.43, c34: 1.43, co: 1.26, c4o: 2.05 });
const s4 = skel({ m3: 1, m4: 1, c23: 1.47, c34: 1.35, co: 1.23, c4o: 3.2 });
const W = (d: number, dH: number): Pos => ({ ...hydroxideAbove(s0.H3a, d), H3a: vfrom(s0.H3a, Y, dH) });
const F: Pos[] = [
  { ...s0, ...hydroxideAbove(s0.H3a, 1.75) },
  { ...s1, ...W(1.5, 0.3) },
  { ...s2, ...W(2.3, 1.33) },
  { ...s3, ...W(2.6, 1.63) },
  { ...s4, ...W(3.0, 2.03) },
];
/* keep the departing hydroxide's H pointing away */
F[4].H4 = vfrom(F[4].O4, vnorm([0.3, -0.9, 0.3]), 0.97);
void Z;
void vmul;

const rx: Reaction = {
  id: 'e1cb',
  module: 'elimination',
  netCharge: -1,
  equation: '(CH₃)₂C(OH)CH₂COCH₃ —HO⁻→ (CH₃)₂C=CHCOCH₃（异亚丙基丙酮）+ H₂O + HO⁻',
  view: { target: [0, 0.2, 0.6], dir: [0.3, 0.35, 1], dist: 17 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'Ma', 'Mb'].map((id) => ({ id, el: 'C' })), { id: 'O2', el: 'O' }, { id: 'O4', el: 'O' },
    ...['H1a', 'H1b', 'H1c', 'H3a', 'H3b', 'H4', 'HMa1', 'HMa2', 'HMa3', 'HMb1', 'HMb2', 'HMb3'].map((id) => ({ id, el: 'H' })),
    { id: 'Ob', el: 'O' }, { id: 'Hb', el: 'H' },
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'O2', o: 2 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'O4', o: 1 }, { a: 'O4', b: 'H4', o: 1 },
    { a: 'C4', b: 'Ma', o: 1 }, { a: 'C4', b: 'Mb', o: 1 }, { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 },
    ...['a', 'b', 'c'].map((x) => ({ a: 'C1', b: 'H1' + x, o: 1 })), ...[1, 2, 3].flatMap((k) => [{ a: 'Ma', b: 'HMa' + k, o: 1 }, { a: 'Mb', b: 'HMb' + k, o: 1 }]),
    { a: 'Ob', b: 'Hb', o: 1 }, { a: 'Ob', b: 'H3a', o: 0 },
  ],
  lps: [
    { id: 'o21', atom: 'O2', away: 'C2', ang: 60, az: 0, ref: 'C1' }, { id: 'o22', atom: 'O2', away: 'C2', ang: 60, az: 180, ref: 'C1' }, { id: 'o23', atom: 'O2', dir: [0, 1, 0], on: 0 },
    { id: 'o41', atom: 'O4', tet: ['C4', 'H4'], k: 0 }, { id: 'o42', atom: 'O4', tet: ['C4', 'H4'], k: 1 }, { id: 'o4N', atom: 'O4', toward: 'C4', on: 0 },
    { id: 'obA', atom: 'Ob', toward: 'H3a' }, { id: 'obB', atom: 'Ob', tet: ['Hb', 'H3a'], k: 0 }, { id: 'obC', atom: 'Ob', tet: ['Hb', 'H3a'], k: 1 },
  ],
  orbitals: [
    {
      id: 'acid',
      lobes: [
        { between: ['C3', 'H3a'], w: 0.45, ph: 1 },
        { at: 'C2', dir: [0, 1, 0], len: 0.95, w: 0.58, ph: -1 }, { at: 'C2', dir: [0, -1, 0], len: 0.95, w: 0.58, ph: 1 },
        { at: 'O2', dir: [0, 1, 0], len: 0.6, w: 0.42, ph: 1 }, { at: 'O2', dir: [0, -1, 0], len: 0.6, w: 0.42, ph: -1 },
      ],
      nodes: [{ between: ['C2', 'O2'], f: 0.5, r: 0.55 }],
    },
    {
      id: 'e1cb',
      lobes: [
        { at: 'C3', dir: [0, 1, 0], len: 1.0, w: 0.6, ph: 1 }, { at: 'C3', dir: [0, -1, 0], len: 1.0, w: 0.6, ph: -1 },
        { at: 'C4', away: 'O4', len: 0.8, w: 0.5, ph: -1 }, { at: 'O4', away: 'C4', len: 0.6, w: 0.42, ph: 1 },
      ],
      nodes: [{ between: ['C4', 'O4'], f: 0.45, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'obA' }, to: { atom: 'H3a' }, side: [1, 0, 0] },
    { id: 'a2', from: { bond: ['C3', 'H3a'] }, to: { bond: ['C2', 'C3'] }, side: [-1, 0, 0], bend: 0.5 },
    { id: 'a3', from: { bond: ['C2', 'O2'] }, to: { atom: 'O2' }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'b1', from: { lp: 'o23' }, to: { bond: ['C2', 'O2'] }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'b2', from: { bond: ['C2', 'C3'] }, to: { bond: ['C3', 'C4'] }, side: [0, 0, 1], bend: 0.5 },
    { id: 'b3', from: { bond: ['C4', 'O4'] }, to: { atom: 'O4' }, side: [1, 0, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '羟醛产物 + HO⁻（Reactants）', pos: F[0], q: { Ob: '−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['acid'], ep: 0,
      text: '4-羟基-4-甲基-2-戊酮（羟醛加成产物）。C3–H 位于羰基的 α 位，酸性较强（pKa ≈ 20）。β-位的 OH 本身是很差的离去基团（HO⁻）。',
      orb: '与 C=O 的 π* 平行的 C3–H σ 键（图中竖直的那根）最容易断：电子对可直接离域到羰基上，因而这根 C–H 酸性最强。',
    },
    {
      title: '过渡态 1（TS1‡，α-去质子）', ts: true, pos: F[1], bonds: { 'Ob-H3a': 0.5, 'C3-H3a': 0.5, 'C2-C3': 1.5, 'C2-O2': 1.5 }, lp: { obA: 0.5, o23: 0.5 }, q: { Ob: 'δ−', O2: 'δ−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['acid'], ep: 0.18,
      text: 'HO⁻ 夺取 α-H。',
    },
    {
      title: '烯醇负离子（Enolate，共轭碱）', pos: F[2], bonds: { 'Ob-H3a': 1, 'C3-H3a': 0, 'C2-C3': 2, 'C2-O2': 1 }, lp: { obA: 0, o23: 1 }, q: { O2: '−' }, arrows: ['b1', 'b2', 'b3'], orbs: ['e1cb'], ep: 0.36,
      text: '生成烯醇负离子（底物的共轭碱，conjugate base）。这一步快速可逆。β-OH 正好与 C3 的 p 轨道平行。',
      orb: '烯醇负离子 HOMO 在 C3 上的 p 叶与 σ*(C4–OH) 平行、同相重叠，推出 HO⁻。',
    },
    {
      title: '过渡态 2（TS2‡，失去 HO⁻，决速步）', ts: true, pos: F[3], bonds: { 'C2-O2': 1.5, 'C2-C3': 1.5, 'C3-C4': 1.5, 'C4-O4': 0.5 }, lp: { o23: 0.5, o4N: 0.5 }, q: { O2: 'δ−', O4: 'δ−' }, arrows: ['b1', 'b2', 'b3'], orbs: ['e1cb'], ep: 0.56,
      text: '由共轭碱这个单一物种离去：E1cB（unimolecular, conjugate base）。离去基团差（HO⁻）时，这一步是决速步——称 E1cB(rev)。',
    },
    {
      title: 'α,β-不饱和酮 + HO⁻（Product）', pos: F[4], bonds: { 'C2-O2': 2, 'C2-C3': 1, 'C3-C4': 2, 'C4-O4': 0 }, lp: { o23: 0, o4N: 1 }, lpSpec: { o4N: { away: 'H4' } }, q: { O4: '−' }, ep: 1,
      text: '得到 4-甲基-3-戊烯-2-酮（异亚丙基丙酮）。新 C=C 与 C=O 共轭，这使平衡有利；HO⁻ 再生（催化量碱即可，但通常用较多碱加热）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.42, type: 'R', label: '羟醛 + HO⁻' },
      { id: 'TS1', x: 0.18, E: 0.58, type: 'TS', label: 'TS1‡' },
      { id: 'I', x: 0.36, E: 0.52, type: 'I', label: '烯醇负离子' },
      { id: 'TS2', x: 0.56, E: 0.78, type: 'TS', label: 'TS2‡（决速）' },
      { id: 'P', x: 1, E: 0.25, type: 'P', label: '共轭烯酮' },
    ],
  },
  factors: [
    {
      id: 'lg', label: '离去基团（Leaving group）', def: 0,
      options: [
        { label: 'HO⁻（本例）', text: '离去基团差：先完全去质子，再慢慢离去，E1cB(rev)。' },
        { label: 'AcO⁻ / 卤素等较好的离去基团', dE: { TS2: -0.2 }, text: '第二步变快，去质子成为决速步（E1cB(irr)）；离去基团足够好时可变为协同的 E2（示意）。', jump: 'e2' },
      ],
    },
    {
      id: 'cat', label: '酸 / 碱（Catalysis）', def: 0,
      options: [
        { label: '碱（本例）', text: '经烯醇负离子。' },
        { label: '酸', text: '酸性条件下经烯醇：OH 先质子化成为好的离去基团 H₂O，再由烯醇推出（类 E1 / E2，具体路径与底物有关，待核实）。' },
      ],
    },
    {
      id: 'aldol', label: '与羟醛缩合的关系', def: 0,
      options: [
        { label: '只看脱水（本例）', text: '羟醛加成后的脱水通常就是 E1cB。' },
        { label: '完整的羟醛缩合', text: '加成生成 β-羟基羰基化合物，加热后经 E1cB 脱水得到 α,β-不饱和羰基化合物。', jump: 'aldol' },
      ],
    },
  ],
  caveats: [
    '“E1cB(rev)”“E1cB(irr)”的区分依据是第一步是否可逆、哪一步决速；同位素交换实验可用来判断。',
    '烯醇负离子的负电荷主要在 O 上；图中用 O⁻ 与 C=C 的共振式表示。',
  ],
};
export default rx;
