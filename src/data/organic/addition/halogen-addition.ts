import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { fill2, vadd, vcross, vfrom, vlen, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { alkenePair, lp3, lp3Spec, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;

/**
 * Cyclohexene: C1 (left) = C2 (origin), ring carbons C6 / C3 on the back slots, C4 / C5 completing a
 * half-chair (later chair). f1 / f2 = face (±y) of the group added to C1 / C2.
 */
export function cyclohexene(L: number, m1: number, f1: number, m2: number, f2: number) {
  const g = alkenePair(L, m1, f1, m2, f2);
  const p: Pos = { C1: g.Ca, C2: g.Cb };
  p.H1 = vfrom(g.Ca, g.a2, 1.09);
  p.H2 = vfrom(g.Cb, g.b2, 1.09);
  p.C6 = vfrom(g.Ca, g.a1, 1.51);
  p.C3 = vfrom(g.Cb, g.b1, 1.51);
  const D = vlen(vsub(p.C3, p.C6));
  const e = vnorm(vsub(p.C3, p.C6));
  const M = vlerp(p.C3, p.C6, 0.5);
  const w0 = vsub(M, vlerp(p.C1, p.C2, 0.5));
  const n = vnorm(vcross(e, w0));
  const w = vnorm(vcross(n, e));
  const h = 0.45;
  const B = 1.53;
  const s = Math.sqrt(B * B - 4 * h * h);
  const d = Math.sqrt(B * B - h * h - ((D - s) / 2) ** 2);
  const base = vadd(M, vmul(w, d));
  p.C4 = vadd(vadd(base, vmul(e, s / 2)), vmul(n, h));
  p.C5 = vadd(vadd(base, vmul(e, -s / 2)), vmul(n, -h));
  const hh = (c: string, a: string, b: string) => {
    const [u, v] = fill2(p[c], p[a], p[b]);
    p['H' + c.slice(1) + 'a'] = vfrom(p[c], u, 1.09);
    p['H' + c.slice(1) + 'b'] = vfrom(p[c], v, 1.09);
  };
  hh('C3', 'C2', 'C4');
  hh('C4', 'C3', 'C5');
  hh('C5', 'C4', 'C6');
  hh('C6', 'C5', 'C1');
  return { p, g };
}
export const CYHEX_ATOMS = [
  ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6'].map((id) => ({ id, el: 'C' })),
  ...['H1', 'H2', 'H3a', 'H3b', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b'].map((id) => ({ id, el: 'H' })),
];
export const cyhexBonds = (o12: number) => [
  { a: 'C1', b: 'C2', o: o12, ref: 'C4' }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
  { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
  ...['3', '4', '5', '6'].flatMap((k) => [{ a: 'C' + k, b: 'H' + k + 'a', o: 1 }, { a: 'C' + k, b: 'H' + k + 'b', o: 1 }]),
];

const r0 = cyclohexene(1.34, 0, 1, 0, 1);
const r1 = cyclohexene(1.4, 0.3, 1, 0.3, 1);
const r2 = cyclohexene(1.47, 0.6, 1, 0.6, 1);
const r4 = cyclohexene(1.5, 0, -1, 0.85, 1);
const r5 = cyclohexene(1.53, 1, -1, 1, 1);
const mid = (r: { p: Pos }) => vlerp(r.p.C1, r.p.C2, 0.5);
const hBr = Math.sqrt(1.97 ** 2 - (1.47 / 2) ** 2);
const BaI = vadd(mid(r2), [0, hBr, 0]);
const dI = vnorm(vsub(BaI, r2.p.C2));
const BaTS2 = vfrom(r4.p.C2, vnorm(vlerp(dI, r5.g.bX, 0.5)), 1.97);
const P: Pos[] = [
  { ...r0.p, Ba: vadd(mid(r0), [0, 3.0, 0.2]), Bb: vadd(mid(r0), [0, 5.28, 0.2]) },
  { ...r1.p, Ba: vadd(mid(r1), [0, 2.35, 0]), Bb: vadd(mid(r1), [0, 5.1, 0]) },
  { ...r2.p, Ba: BaI, Bb: [-3.4, 3.4, 1.4] },
  { ...r2.p, Ba: BaI, Bb: [-4.4, -0.7, 1.3] },
  { ...r4.p, Ba: BaTS2, Bb: vfrom(r4.p.C1, r4.g.aX, 2.5) },
  { ...r5.p, Ba: vfrom(r5.p.C2, r5.g.bX, 1.96), Bb: vfrom(r5.p.C1, r5.g.aX, 1.96) },
];
const BRONIUM = { BaL2: { tet: ['C1', 'C2'] as [string, string], k: 0 as const }, BaL3: { tet: ['C1', 'C2'] as [string, string], k: 1 as const } };
const BB_C1 = { BbL4: { toward: 'C1' }, ...lp3Spec('Bb', 'C1', [1, 0, 0]) };

const rx: Reaction = {
  id: 'halogen-addition',
  module: 'addition',
  netCharge: 0,
  equation: '环己烯 + Br₂ → trans-1,2-二溴环己烷（外消旋）',
  view: { target: [-0.7, 1, -1], dir: [1.2, 0.35, 1], dist: 16 },
  atoms: [...CYHEX_ATOMS, { id: 'Ba', el: 'Br' }, { id: 'Bb', el: 'Br' }],
  bonds: [...cyhexBonds(2), { a: 'Ba', b: 'Bb', o: 1 }, { a: 'C1', b: 'Ba', o: 0 }, { a: 'C2', b: 'Ba', o: 0 }, { a: 'C1', b: 'Bb', o: 0 }],
  lps: [...lp3('Ba', 'Bb', [-1, 0, 0]), ...lp3('Bb', 'Ba', [1, 0, 0]), { id: 'BbL4', atom: 'Bb', toward: 'Ba', on: 0 }],
  orbitals: [
    { id: 'pi', lobes: [...pz('C1', 1, 0.95, 0.62), ...pz('C2', 1, 0.95, 0.62)] },
    {
      id: 'sBr',
      lobes: [{ at: 'Ba', away: 'Bb', len: 1.0, w: 0.62, ph: 1 }, { at: 'Bb', away: 'Ba', len: 0.9, w: 0.6, ph: -1 }],
      nodes: [{ between: ['Ba', 'Bb'], f: 0.5, r: 0.9 }],
    },
    {
      id: 'sCBr',
      lobes: [{ at: 'C1', away: 'Ba', len: 1.0, w: 0.6, ph: 1 }, { at: 'Ba', away: 'C1', len: 0.8, w: 0.55, ph: -1 }, { at: 'Bb', toward: 'C1', len: 1.0, w: 0.6, ph: 1 }],
      nodes: [{ between: ['C1', 'Ba'], f: 0.5, r: 0.8 }],
    },
  ],
  arrows: [
    { id: 'b1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C2', 'Ba'] }, side: [1, 0, 0], bend: 0.4 },
    { id: 'b2', from: { bond: ['Ba', 'Bb'] }, to: { atom: 'Bb' }, side: [1, 0, 0], bend: 0.5 },
    { id: 'b3', from: { lp: 'BaL1' }, to: { atom: 'C1' }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'b4', from: { lp: 'BbL4' }, to: { atom: 'C1' }, side: [-1, 0, 0] },
    { id: 'b5', from: { bond: ['C1', 'Ba'] }, to: { atom: 'Ba' }, side: [-1, 0, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], arrows: ['b1', 'b2', 'b3'], orbs: ['pi', 'sBr'], ep: 0,
      text: 'Br₂ 接近环己烯时被 π 电子极化：靠近双键的 Br 带 δ+。π 电子进攻这个 Br，Br–Br 键的电子对留给另一个 Br，同时这个 Br 用孤对电子与另一个碳成键。',
      orb: 'π 键（HOMO）与 σ*(Br–Br)（LUMO）沿 Br–Br 轴方向同相重叠；电子进入 σ* 使 Br–Br 键断裂。',
    },
    {
      title: '过渡态 1（TS1‡，决速步）', ts: true, pos: P[1], bonds: { 'C1-C2': 1.5, 'C1-Ba': 0.4, 'C2-Ba': 0.4, 'Ba-Bb': 0.5 }, lp: { BaL1: 0.5, BbL4: 0.5 }, q: { Ba: 'δ+', Bb: 'δ−' }, arrows: ['b1', 'b2', 'b3'], orbs: ['pi', 'sBr'], ep: 0.22,
      text: 'Br–Br 键异裂，同时 Br 与两个碳成键。生成离子的这一步是决速步，极性溶剂能显著加快它。',
    },
    {
      title: '溴鎓离子（Bromonium ion）', pos: P[2], bonds: { 'C1-C2': 1, 'C1-Ba': 1, 'C2-Ba': 1, 'Ba-Bb': 0 }, lp: { BaL1: 0, BbL4: 1 }, lpSpec: { ...BRONIUM, ...BB_C1 }, q: { Ba: '+', Bb: '−' }, orbs: ['sCBr'], ep: 0.42,
      text: '生成三元环溴鎓离子：Br 带形式正电荷，两个碳都与它成键，没有游离的碳正离子，所以不发生重排。Br 挡住了上面，Br⁻ 只能从下面进攻。',
      orb: '溴鎓离子的 LUMO 是 σ*(C–Br⁺)，它在碳上的大叶指向背离 Br 的方向，也就是环的下方——这决定了亲核试剂只能从背面进攻。',
    },
    {
      title: 'Br⁻ 移到背面（Br⁻ moves to the opposite face）', pos: P[3], lpSpec: { ...BRONIUM, ...BB_C1 }, q: { Ba: '+', Bb: '−' }, orbs: ['sCBr'], arrows: ['b4', 'b5'], ep: 0.5,
      text: 'Br⁻ 绕到溴鎓离子的背面，对准 C1 背面的 σ* 叶。',
    },
    {
      title: '过渡态 2（TS2‡，背面进攻）', ts: true, pos: P[4], bonds: { 'C1-Ba': 0.5, 'C1-Bb': 0.5 }, lp: { BaL1: 0.5, BbL4: 0.5 }, lpSpec: { ...BRONIUM, ...BB_C1, BaL1: { toward: 'C1' } }, q: { Ba: 'δ+', Bb: 'δ−' }, orbs: ['sCBr'], arrows: ['b4', 'b5'], ep: 0.62,
      text: '类似 SN2：Br⁻ 从背面进攻 C1，C1–Br⁺ 键同时断裂，C1 的构型翻转。进攻的 Br 与离去的 Br 处于反式共平面。',
      orb: 'Br⁻ 的孤对电子（HOMO）与 σ*(C1–Br⁺) 在 C1 背面的大叶同相重叠。',
    },
    {
      title: '产物（Product）', pos: P[5], bonds: { 'C1-Ba': 0, 'C1-Bb': 1 }, lp: { BaL1: 1, BbL4: 0 }, lpSpec: { ...lp3Spec('Ba', 'C2', [-1, 0, 0]), ...lp3Spec('Bb', 'C1', [1, 0, 0]) }, ep: 1,
      text: '两个 Br 分别从环的两面加上，得到 trans-1,2-二溴环己烷（反式加成）。刚生成时两个 Br 都是直立键（反式双直立），环翻转后可变成双平伏构象。从 C2 一侧开环得到它的对映体，所以产物是外消旋体。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.3, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.22, E: 0.8, type: 'TS', label: 'TS1‡（决速）' },
      { id: 'I', x: 0.42, E: 0.5, type: 'I', label: '溴鎓离子' },
      { id: 'TS2', x: 0.62, E: 0.62, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.05, type: 'P', label: '二溴化物' },
    ],
  },
  factors: [
    {
      id: 'stereo', label: '底物（立体专一性，Stereospecificity）', def: 0,
      options: [
        { label: '环己烯（本例）', text: '反式加成得到 trans-1,2-二溴环己烷（外消旋）；不生成 cis 异构体。' },
        { label: '(E)-2-丁烯', text: '反式加成得到 meso-2,3-二溴丁烷（非手性）。' },
        { label: '(Z)-2-丁烯', text: '反式加成得到 (2R,3R)/(2S,3S)-2,3-二溴丁烷外消旋体。E、Z 异构体给出不同的立体异构体，说明加成是立体专一的。' },
      ],
    },
    {
      id: 'alk', label: '烯烃取代程度（Alkene substitution）', def: 1,
      options: [
        { label: '乙烯（无烷基）', dE: { TS1: 0.12, I: 0.1, TS2: 0.1 }, text: 'π 电子密度低、HOMO 能量低，溴化慢。' },
        { label: '环己烯（二取代，本例）', text: '每增加一个烷基，π HOMO 升高，溴化速率显著增大。' },
        { label: '2,3-二甲基-2-丁烯（四取代）', dE: { TS1: -0.12, I: -0.1, TS2: -0.08 }, text: '富电子烯烃，溴化非常快。' },
      ],
    },
    {
      id: 'solv', label: '溶剂 / 亲核试剂（Solvent / nucleophile）', def: 0,
      options: [
        { label: 'CCl₄ 或 CH₂Cl₂（本例）', text: '体系中唯一的亲核试剂是 Br⁻，得到二溴化物。' },
        { label: 'H₂O', dE: { TS1: -0.1, I: -0.1, TS2: -0.06 }, text: '极性溶剂稳定离子型过渡态，溴化更快；大量的水与 Br⁻ 竞争开环，主产物变为反式溴醇。', jump: 'halohydrin' },
        { label: 'CH₃OH', dE: { TS1: -0.08, I: -0.08, TS2: -0.05 }, text: '甲醇开环得到 trans-2-溴-1-甲氧基环己烷（β-溴醚），同样是反式。' },
        { label: '外加 NaCl', text: 'Cl⁻ 也能开环，得到 trans-1-溴-2-氯环己烷与二溴化物的混合物；但不生成二氯化物，说明第一步只和 Br₂ 有关，开环在后（分步机理的证据）。' },
      ],
    },
    {
      id: 'x2', label: '卤素（Halogen）', def: 1,
      options: [
        { label: 'Cl₂', dE: { P: -0.1 }, text: '加成放热更多。氯鎓离子桥连较弱，碳正离子性质更明显；对能稳定正电荷的底物（如苯乙烯）会出现部分顺式加成。' },
        { label: 'Br₂（本例）', text: '溴鎓离子桥连明显，反式加成选择性高。' },
        { label: 'I₂', dE: { P: 0.35 }, text: '加成可逆，邻二碘化物不稳定，平衡偏向烯烃 + I₂（示意）。' },
      ],
    },
  ],
  caveats: [
    '实际反应前 Br₂ 与烯烃先形成 π 络合物（电荷转移络合物），图中略去。',
    '溴鎓离子与 Br⁻ 开始时以离子对存在；高浓度 Br₂ 时动力学上还可能出现两分子 Br₂ 参与的途径（Br₃⁻ 作为离去基团），图中只画单分子 Br₂。',
  ],
};
export default rx;
