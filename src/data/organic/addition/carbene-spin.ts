import type { Keyframe, LpDef, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { vadd, vfrom, vlerp, vnorm, vsub } from '../../../engine/geom.ts';
import { BUTENE_ATOMS, buteneBonds, cisButene, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const M: Vec3 = [-0.67, 0, 0];
/* diazomethane above the alkene: C3 with N1 and N2 along +x (H2C=N⁺=N⁻), hydrogens in the xz plane */
const C30 = vadd(M, [0, 4.2, 0]);
const hDir = (s: number, up = 0): Vec3 => vnorm([-0.5, up, s * 0.866]);
const dzm = (C: Vec3, dN: number): Pos => ({ C3: C, H31: vfrom(C, hDir(1), 1.08), H32: vfrom(C, hDir(-1), 1.08), N1: vfrom(C, [1, 0, 0], dN), N2: vfrom(C, [1, 0, 0], dN + 1.13) });
const N2out = (d: number): Pos => ({ N1: vadd(C30, [d, 0.8, 0]), N2: vadd(C30, [d + 1.1, 0.95, 0]) });
/** free CH2 at C (H–C–H ≈ 102° singlet / ≈ 136° triplet), hydrogens tilted by `up` toward +y */
const ch2 = (C: Vec3, wide: number, up: number): Pos => ({ C3: C, H31: vfrom(C, vnorm([-wide, up, 0.82]), 1.09), H32: vfrom(C, vnorm([-wide, up, -0.82]), 1.09) });
const hP = Math.sqrt(1.51 ** 2 - 0.755 ** 2);
const ringH = (C: Vec3): Pos => ({ C3: C, H31: vfrom(C, vnorm([0, 0.55, 0.83]), 1.09), H32: vfrom(C, vnorm([0, 0.55, -0.83]), 1.09) });

const commonLps: LpDef[] = [
  { id: 'n1L', atom: 'N1', away: 'N2', on: 0 }, { id: 'n2a', atom: 'N2', away: 'N1', ang: 60, az: 0, hint: [0, 0, 1] }, { id: 'n2b', atom: 'N2', away: 'N1', ang: 60, az: 180, hint: [0, 0, 1] },
];
const PHOTO_ORB = { id: 'piPi', lobes: [...pz('C1', 1, 0.9, 0.58), ...pz('C2', 1, 0.9, 0.58)] };

/* ================= singlet (direct photolysis in solution) ================= */
const sFrames: Keyframe[] = [
  {
    title: '重氮甲烷 + 顺-2-丁烯（Reactants）', pos: { ...cisButene(1.34, 0, 0), ...dzm(C30, 1.3) }, q: { N1: '+', N2: '−' }, arrows: ['p1', 'p2'], ep: 0,
    photo: 'hν：CH₂N₂ 吸收光，C–N 键断裂', text: '在液相中直接光解重氮甲烷。激发态迅速放出 N₂，得到自旋成对的单线态亚甲基 ¹CH₂。',
  },
  {
    title: '过渡态 1（失去 N₂）', ts: true, pos: { ...cisButene(1.34, 0, 0), ...dzm(C30, 1.9) }, bonds: { 'C3-N1': 1, 'N1-N2': 2.5 }, lp: { cS: 0.5, n1L: 0.5, n2a: 0.5 }, q: { N1: 'δ+', N2: 'δ−' }, arrows: ['p1', 'p2'], ep: 0.12,
    text: 'C=N 键断裂，N≡N 形成（光化学步骤，能量来自吸收的光子）。',
  },
  {
    title: '单线态亚甲基（¹CH₂）+ N₂', pos: { ...cisButene(1.34, 0, 0), ...ch2(vadd(M, [0, 3.4, 0]), 0.35, -0.2), ...N2out(3.4) }, bonds: { 'C3-N1': 0, 'N1-N2': 3 }, lp: { cS: 1, n1L: 1, n2a: 0 },
    exceptions: { C3: 'carbene' }, orbs: ['sing'], arrows: ['s1', 's2'], ep: 0.28,
    text: '¹CH₂：两个非键电子成对地占据 sp² 轨道，另有一个空 p 轨道，性质与 :CCl₂ 相似，但活性高得多。',
    orb: '空 p 轨道接受烯烃 π 电子，sp² 孤对电子同时进入 π*：两个键在一步中形成。',
  },
  {
    title: '过渡态 2（协同加成）', ts: true, pos: { ...cisButene(1.4, 0.35, 0.35), ...ch2(vadd(M, [-0.1, 2.15, 0]), 0.2, 0.1), ...N2out(4.2) }, bonds: { 'C1-C2': 1.5, 'C1-C3': 0.5, 'C2-C3': 0.4 }, lp: { cS: 0.5 }, lpSpec: { cS: { toward: 'C2' } }, orbs: ['sing'], arrows: ['s1', 's2'], ep: 0.42,
    text: '两个 C–C 键同时形成，没有可旋转的中间体。',
  },
  {
    title: '顺-1,2-二甲基环丙烷', pos: { ...cisButene(1.51, 0.85, 0.85), ...ringH(vadd(M, [0, hP, 0])), ...N2out(5.0) }, bonds: { 'C1-C2': 1, 'C1-C3': 1, 'C2-C3': 1 }, lp: { cS: 0 }, ep: 1,
    text: '只得到顺式产物：单线态卡宾的加成立体专一，保留烯烃构型。',
  },
];
const SINGLET: Partial<ReactionBody> = {
  lps: [...commonLps, { id: 'cS', atom: 'C3', dir: [1, -0.6, 0], on: 0 }],
  orbitals: [
    PHOTO_ORB,
    {
      id: 'sing',
      lobes: [{ at: 'C3', perp: ['H31', 'H32'], len: 0.95, w: 0.58, ph: 1 }, { at: 'C3', perp: ['H32', 'H31'], len: 0.95, w: 0.58, ph: -1 }, ...pz('C1', 1, 0.85, 0.55), ...pz('C2', 1, 0.85, 0.55)],
    },
  ],
  arrows: [
    { id: 'p1', from: { bond: ['C3', 'N1'] }, to: { atom: 'C3' }, side: [0, 1, 0], bend: 0.4 },
    { id: 'p2', from: { lp: 'n2a' }, to: { bond: ['N1', 'N2'] }, side: [0, 1, 0], bend: 0.4 },
    { id: 's1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C1', 'C3'] }, side: [-1, 0, 0], bend: 0.4 },
    { id: 's2', from: { lp: 'cS' }, to: { bond: ['C2', 'C3'] }, side: [1, 0, 0], bend: 0.4 },
  ],
  keyframes: sFrames,
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.2, type: 'R', label: 'CH₂N₂ + 烯烃' },
      { id: 'TS1', x: 0.12, E: 0.95, type: 'TS', label: 'hν / ‡' },
      { id: 'I1', x: 0.28, E: 0.86, type: 'I', label: '¹CH₂' },
      { id: 'TS2', x: 0.42, E: 0.89, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.08, type: 'P', label: '顺式产物' },
    ],
  },
};

/* ================= triplet (benzophenone-sensitized / gas phase with inert gas) ================= */
const tFrames: Keyframe[] = [
  {
    title: '重氮甲烷 + 顺-2-丁烯（敏化）', pos: { ...cisButene(1.34, 0, 0), ...dzm(C30, 1.3) }, q: { N1: '+', N2: '−' }, arrows: ['p1', 'p2'], ep: 0,
    photo: 'hν + 二苯甲酮（三线态敏化）', text: '加入二苯甲酮作三线态敏化剂：它吸光后经系间窜越成为三线态，再把能量转给重氮甲烷，直接得到三线态亚甲基 ³CH₂（基态）。',
  },
  {
    title: '过渡态 1（失去 N₂）', ts: true, pos: { ...cisButene(1.34, 0, 0), ...dzm(C30, 1.9) }, bonds: { 'C3-N1': 1, 'N1-N2': 2.5 }, lp: { cR1: 0.5, cR2: 0.5, n1L: 0.5, n2a: 0.5 }, q: { N1: 'δ+', N2: 'δ−' }, arrows: ['p1', 'p2'], ep: 0.1,
    text: 'C=N 键断裂，放出 N₂。',
  },
  {
    title: '三线态亚甲基（³CH₂）+ N₂', pos: { ...cisButene(1.34, 0, 0), ...ch2(vadd(M, [-0.6, 3.3, 0]), 0.75, 0), ...N2out(3.4) }, bonds: { 'C3-N1': 0, 'N1-N2': 3 }, lp: { cR1: 1, cR2: 1, n1L: 1, n2a: 0 },
    exceptions: { C3: 'carbene' }, radicals: ['C3'], orbs: ['trip'], arrows: ['t1', 't2', 't3'], ep: 0.22,
    text: '³CH₂ 的两个非键电子自旋平行，分别占据两个轨道（双自由基），H–C–H 角较大。它像自由基一样，先与烯烃的一个碳成键。',
    orb: '两个单占轨道（SOMO）中的一个与烯烃 π 作用；自旋平行的两个电子不能同时与 π 电子对配对成两个键，所以只能先形成一个键。',
  },
  {
    title: '过渡态 2（第一个 C–C 键）', ts: true, pos: { ...cisButene(1.4, 0.4, 0), ...ch2(vadd(M, [-0.65, 2.4, 0]), 0.6, 0.1), ...N2out(4.2) }, bonds: { 'C1-C2': 1.5, 'C1-C3': 0.5 }, lp: { cR1: 0.5, cC2: 0.5 }, arrows: ['t1', 't2', 't3'], orbs: ['trip'], ep: 0.34,
    text: '鱼钩箭头：C3 的一个单电子与 π 键的一个电子配对，成 C1–C3 键；π 键的另一个电子留在 C2 上。',
  },
];
/* 1,3-diradical: C3 bonded to C1 above; C2 (radical) rotates about C1–C2 */
const diradical = (rot: number): Pos => {
  const b = cisButene(1.5, 1, 0, 1, rot);
  const C3 = vfrom(b.C1, vnorm([0.15, 1, 0]), 1.52);
  return { ...b, C3, H31: vfrom(C3, vnorm([0.55, 0.45, 0.7]), 1.09), H32: vfrom(C3, vnorm([0.55, 0.45, -0.7]), 1.09), ...N2out(5.0) };
};
const ROT: [number, number, string, string][] = [
  [0, 0.5, '1,3-双自由基（三线态）', '得到 1,3-双自由基：两个单电子自旋仍然平行，不能马上成键；必须先发生自旋翻转（系间窜越），这比 C1–C2 单键的旋转慢。'],
  [-90, 0.58, 'C1–C2 单键旋转', '在等待自旋翻转的过程中，C1–C2 单键自由旋转，C2 上甲基与 H 的相对位置改变：原烯烃的顺式信息丢失。'],
  [-180, 0.66, '旋转后的构象（自旋翻转后）', '自旋翻转为单线态后，两个单电子才可配对闭环。图中画出旋转 180° 后闭环得到反式产物的路径；未旋转的分子则闭环为顺式产物。'],
];
ROT.forEach(([rot, ep, title, text], i) =>
  tFrames.push({
    title, pos: diradical(rot), bonds: { 'C1-C2': 1, 'C1-C3': 1 }, lp: { cR1: 0, cC2: 1 }, lpSpec: { cC2: { dir: [0, 1, 0] } }, radicals: ['C2', 'C3'], exceptions: { C2: 'radical', C3: 'radical' },
    orbs: i === 2 ? ['close'] : undefined, orb: i === 2 ? 'C2 与 C3 的单占轨道相互靠近；自旋翻转后两个电子配对成 C2–C3 σ 键。' : undefined, arrows: i === 2 ? ['t4', 't5'] : undefined, ep, text,
  }),
);
{
  const d = diradical(-180);
  const p = cisButene(1.51, 0.85, 0.85, 1, 0, true);
  // keep the rotated methyl's hydrogens as they were in the diradical (just carried along with Cm2)
  ['Hm21', 'Hm22', 'Hm23'].forEach((k) => (p[k] = vadd(p.Cm2, vsub(d[k], d.Cm2))));
  const C3P = vadd(M, [0, hP, 0]);
  const close: Pos = {};
  for (const k in d) close[k] = vlerp(d[k], { ...p, ...ringH(C3P), ...N2out(5.0) }[k] ?? d[k], 0.5);
  tFrames.push({
    title: '过渡态 3（闭环）', ts: true, pos: close, bonds: { 'C2-C3': 0.5 }, lp: { cR2: 0.5, cC2: 0.5 }, lpSpec: { cC2: { toward: 'C3' }, cR2: { toward: 'C2' } }, orbs: ['close'], arrows: ['t4', 't5'], ep: 0.78,
    text: '自旋翻转后两个单电子配对，形成 C2–C3 键。',
  });
  tFrames.push({
    title: '反-1,2-二甲基环丙烷（及顺式产物）', pos: { ...p, ...ringH(C3P), ...N2out(5.0) }, bonds: { 'C2-C3': 1 }, lp: { cR2: 0, cC2: 0 }, ep: 1,
    text: '三线态途径得到顺式与反式产物的混合物（非立体专一）：这是判断卡宾自旋态的经典实验依据（Skell 假说）。',
  });
}
const TRIPLET: Partial<ReactionBody> = {
  lps: [
    ...commonLps,
    { id: 'cR1', atom: 'C3', e: 1, dir: [1, -0.4, 0.3], on: 0 }, { id: 'cR2', atom: 'C3', e: 1, dir: [1, -0.4, -0.3], on: 0 },
    { id: 'cC2', atom: 'C2', e: 1, dir: [0, 1, 0], on: 0 },
  ],
  orbitals: [
    PHOTO_ORB,
    { id: 'trip', lobes: [{ at: 'C3', toward: 'C1', len: 0.9, w: 0.55, ph: 1 }, ...pz('C1', 1, 0.85, 0.55), ...pz('C2', 1, 0.85, 0.55)] },
    { id: 'close', lobes: [{ at: 'C2', toward: 'C3', len: 0.9, w: 0.55, ph: 1 }, { at: 'C3', toward: 'C2', len: 0.9, w: 0.55, ph: 1 }] },
  ],
  arrows: [
    { id: 'p1', from: { bond: ['C3', 'N1'] }, to: { atom: 'C3' }, side: [0, 1, 0], bend: 0.4 },
    { id: 'p2', from: { lp: 'n2a' }, to: { bond: ['N1', 'N2'] }, side: [0, 1, 0], bend: 0.4 },
    { id: 't1', half: true, from: { lp: 'cR1' }, to: { bond: ['C1', 'C3'] }, side: [-1, 0, 0], bend: 0.4 },
    { id: 't2', half: true, from: { bond: ['C1', 'C2'] }, to: { bond: ['C1', 'C3'] }, side: [0, 0, 1], bend: 0.5 },
    { id: 't3', half: true, from: { bond: ['C1', 'C2'] }, to: { atom: 'C2' }, side: [0, 0, -1], bend: 0.6 },
    { id: 't4', half: true, from: { lp: 'cC2' }, to: { bond: ['C2', 'C3'] }, side: [1, 0, 0], bend: 0.4 },
    { id: 't5', half: true, from: { lp: 'cR2' }, to: { bond: ['C2', 'C3'] }, side: [0, 1, 0], bend: 0.4 },
  ],
  keyframes: tFrames,
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.2, type: 'R', label: 'CH₂N₂ + 烯烃' },
      { id: 'TS1', x: 0.1, E: 0.9, type: 'TS', label: 'hν / ‡' },
      { id: 'I1', x: 0.22, E: 0.76, type: 'I', label: '³CH₂' },
      { id: 'TS2', x: 0.34, E: 0.82, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.58, E: 0.45, type: 'I', label: '1,3-双自由基' },
      { id: 'TS3', x: 0.78, E: 0.55, type: 'TS', label: 'ISC 后闭环‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '顺 + 反' },
    ],
  },
};

const rx: Reaction = {
  id: 'carbene-spin',
  module: 'addition',
  ...(SINGLET as Pick<ReactionBody, 'lps' | 'orbitals' | 'arrows' | 'keyframes' | 'profile'>),
  centers: {},
  netCharge: 0,
  equation: 'CH₂N₂ —hν→ :CH₂ + N₂；:CH₂ + 顺-2-丁烯 → 1,2-二甲基环丙烷（单线态：顺式；三线态：顺 + 反）',
  view: { target: [-0.4, 2.0, 0], dir: [0.35, 1, 0.5], dist: 18 },
  atoms: [...BUTENE_ATOMS, { id: 'C3', el: 'C' }, { id: 'H31', el: 'H' }, { id: 'H32', el: 'H' }, { id: 'N1', el: 'N' }, { id: 'N2', el: 'N' }],
  bonds: [
    ...buteneBonds(2), { a: 'C3', b: 'H31', o: 1 }, { a: 'C3', b: 'H32', o: 1 }, { a: 'C3', b: 'N1', o: 2 }, { a: 'N1', b: 'N2', o: 2 },
    { a: 'C1', b: 'C3', o: 0 }, { a: 'C2', b: 'C3', o: 0 },
  ],
  factors: [
    {
      id: 'spin', label: '条件 / 自旋态（Spin state）', def: 0,
      options: [
        { label: '液相直接光解（单线态 ¹CH₂）', variant: 'singlet', text: '协同、立体专一：顺-2-丁烯只得到顺式环丙烷。¹CH₂ 活性极高，还会插入 C–H 键。' },
        { label: '二苯甲酮敏化（三线态 ³CH₂）', variant: 'triplet', text: '分步、经 1,3-双自由基，单键旋转快于自旋翻转：得到顺 / 反混合物。' },
      ],
    },
    {
      id: 'pressure', label: '惰性气体稀释（气相）', def: 0,
      options: [
        { label: '无稀释', text: '¹CH₂ 生成后很快与烯烃反应。' },
        { label: '大量惰性气体（如 Ar）', text: '¹CH₂ 与惰性气体多次碰撞后弛豫到三线态基态（³CH₂ 比 ¹CH₂ 低约 9 kcal/mol，待核实），产物立体专一性下降。' },
      ],
    },
  ],
  caveats: [
    'CH₂ 的单线态与三线态能量差（约 9 kcal/mol）为文献常见数值，图中能量图只作定性示意（待核实具体数值）。',
    '三线态双自由基的寿命与自旋翻转速率决定顺 / 反比例，具体比例随条件变化（存在争议：部分体系中也观察到单线态途径的少量非立体专一产物）。',
    '光化学步骤在能量图中用“hν / ‡”表示，激发态未画出。',
  ],
  variantFactor: 'spin',
  variants: { singlet: SINGLET, triplet: TRIPLET },
};
export default rx;
