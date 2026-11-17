import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { tet3, vfrom, vlerp, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
/*
 * 1-Diazopropan-2-one (diazoacetone) in the xy plane, s-cis conformer: O (on C1) and N (on C2) on the same side (+y),
 * so the migrating methyl (on C1, −y) is anti-periplanar to the C2–N bond.
 */
const dir = (deg: number): Vec3 => [Math.cos((deg * Math.PI) / 180), Math.sin((deg * Math.PI) / 180), 0];
const Z: Vec3 = [0, 0, 1];
function methyl(C: Vec3, axis: Vec3): Pos {
  const t = tet3(axis, Z, 90);
  return { Cm: C, Hm1: vfrom(C, t[0], 1.09), Hm2: vfrom(C, t[1], 1.09), Hm3: vfrom(C, t[2], 1.09) };
}
/* reactant */
const C1R: Vec3 = [0, 0, 0];
const C2: Vec3 = [1.42, 0, 0];
const R: Pos = {
  C1: C1R, C2, O: vfrom(C1R, dir(120), 1.23), H2: vfrom(C2, dir(-60), 1.08),
  N1: vfrom(C2, dir(60), 1.32), N2: vfrom(C2, dir(60), 2.45), ...methyl(vfrom(C1R, dir(240), 1.5), dir(240)),
};
/* product ketene: C2 trigonal (C1 at 120°, H at 0°, CH3 at 240°), O=C1=C2 linear */
const C1P = vfrom(C2, dir(120), 1.31);
const P: Pos = {
  C1: C1P, C2, O: vfrom(C1P, dir(120), 1.17), H2: vfrom(C2, dir(0), 1.08),
  N1: vfrom(C2, dir(60), 3.6), N2: vfrom(C2, dir(60), 4.7), ...methyl(vfrom(C2, dir(240), 1.5), dir(240)),
};
/* TS: methyl bridges C1 and C2 on the −y side, C–N stretched */
const C1T = vlerp(C1R, C1P, 0.5);
const midT = vlerp(C1T, C2, 0.5);
const u = vnorm(vsub(C2, C1T));
const nT: Vec3 = vnorm([u[1], -u[0], 0]); /* in-plane normal of C1–C2 pointing to −y */
const CmT = vfrom(midT, nT, 1.75);
const T: Pos = {
  C1: C1T, C2, O: vfrom(C1T, dir(120), 1.2), H2: vfrom(C2, vnorm(vlerp(dir(-60), dir(0), 0.5)), 1.08),
  N1: vfrom(C2, dir(60), 2.0), N2: vfrom(C2, dir(60), 3.12), ...methyl(CmT, nT),
};

const rx: Reaction = {
  id: 'wolff',
  module: 'rearrangement',
  netCharge: 0,
  equation: 'CH₃CO–CHN₂ —hν→ CH₃CH=C=O（甲基烯酮）+ N₂；烯酮 + H₂O → CH₃CH₂COOH（Arndt–Eistert 增碳）',
  view: { target: [0.9, 0.3, 0], dir: [0.15, 0.25, 1], dist: 14 },
  atoms: [
    { id: 'C1', el: 'C' }, { id: 'C2', el: 'C' }, { id: 'O', el: 'O' }, { id: 'H2', el: 'H' }, { id: 'N1', el: 'N' }, { id: 'N2', el: 'N' },
    { id: 'Cm', el: 'C' }, { id: 'Hm1', el: 'H' }, { id: 'Hm2', el: 'H' }, { id: 'Hm3', el: 'H' },
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C1', b: 'O', o: 2 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C2', b: 'N1', o: 1 }, { a: 'N1', b: 'N2', o: 3 },
    { a: 'C1', b: 'Cm', o: 1 }, { a: 'C2', b: 'Cm', o: 0 }, { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
  ],
  lps: [
    { id: 'o1', atom: 'O', away: 'C1', ang: 60, az: 0, ref: 'C2' }, { id: 'o2', atom: 'O', away: 'C1', ang: 60, az: 180, ref: 'C2' },
    { id: 'c2L', atom: 'C2', dir: [0, 0, 1] }, { id: 'n2L', atom: 'N2', away: 'N1' }, { id: 'n1L', atom: 'N1', away: 'N2', on: 0 },
  ],
  orbitals: [
    {
      id: 'mig',
      lobes: [{ between: ['C1', 'Cm'], w: 0.5, ph: 1 }, { at: 'C2', away: 'N1', len: 0.85, w: 0.52, ph: 1 }, { at: 'N1', away: 'C2', len: 0.55, w: 0.4, ph: -1 }],
      nodes: [{ between: ['C2', 'N1'], f: 0.45, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'w1', from: { lp: 'c2L' }, to: { bond: ['C1', 'C2'] }, side: [0, 0, 1], bend: 0.4 },
    { id: 'w2', from: { bond: ['C1', 'Cm'] }, to: { bond: ['C2', 'Cm'] }, side: [0, -1, 0], bend: 0.5 },
    { id: 'w3', from: { bond: ['C2', 'N1'] }, to: { atom: 'N1' }, side: [1, -0.5, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: 'α-重氮酮（s-顺式构象）', pos: R, q: { C2: '−', N1: '+' }, arrows: ['w1', 'w2', 'w3'], orbs: ['mig'], ep: 0,
      photo: 'hν：重氮酮吸光进入激发态',
      text: '重氮酮可写成 C=N⁺=N⁻、C⁻–N⁺≡N 与 ⁻O–C=C–N₂⁺ 等共振式，图中用 C⁻–N⁺≡N 式便于画弯箭头。s-顺式构象中，C=O 与 C–N₂ 在同侧，甲基正好与 C–N 键反式共平面。光照（或 Ag⁺、加热）引发反应。',
      orb: 'C1–CH₃ σ 键与 C2–N σ* 反式共平面：甲基带着成键电子对从背面进入 C2，N₂ 同时离去。',
    },
    {
      title: '过渡态（失去 N₂ 与 1,2-迁移协同‡）', ts: true, pos: T, bonds: { 'C2-N1': 0.5, 'C1-Cm': 0.5, 'C2-Cm': 0.5, 'C1-C2': 1.5 }, lp: { c2L: 0.5, n1L: 0.5 }, q: { C2: 'δ−', N1: 'δ+' }, arrows: ['w1', 'w2', 'w3'], orbs: ['mig'], ep: 0.35,
      text: '甲基桥连 C1 与 C2，N₂ 离去。迁移基团的构型保持（迁移碳上的手性不变）。光化学条件下这一步在激发态上进行。',
    },
    {
      title: '甲基烯酮 + N₂（Ketene）', pos: P, bonds: { 'C2-N1': 0, 'C1-Cm': 0, 'C2-Cm': 1, 'C1-C2': 2 }, lp: { c2L: 0, n1L: 1 }, ep: 1,
      text: '得到烯酮 CH₃CH=C=O：C1 为 sp 杂化，O=C=C 呈直线。烯酮的中心碳亲电性很强，随后被水、醇或胺捕获，分别得到羧酸、酯或酰胺。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: '重氮酮' },
      { id: 'TS1', x: 0.35, E: 0.95, type: 'TS', label: 'hν / ‡' },
      { id: 'P', x: 1, E: 0.15, type: 'P', label: '烯酮 + N₂' },
    ],
  },
  factors: [
    {
      id: 'path', label: '机理（存在争议）', def: 0,
      options: [
        { label: '协同迁移（本例）', text: 's-顺式重氮酮失去 N₂ 与迁移同步发生，不生成游离卡宾。' },
        { label: '分步：酰基卡宾 / 氧杂环丙烯', dE: { TS1: 0.03 }, text: '先失去 N₂ 生成酰基卡宾（R–CO–C̈H），再发生 1,2-迁移；酰基卡宾还可能与氧杂环丙烯（oxirene）相互转化。部分光解体系中 ¹³C 标记发生错位，支持这一路径；两条路径所占比例随底物与条件变化（待核实）。' },
      ],
    },
    {
      id: 'conf', label: '重氮酮构象（Conformation）', def: 0,
      options: [
        { label: 's-顺式（本例）', text: '迁移基团与 C–N₂ 反式共平面，有利于协同迁移。' },
        { label: 's-反式', dE: { TS1: 0.04 }, text: '迁移基团不能与 C–N₂ 反式共平面，更倾向于先生成卡宾的分步途径（待核实）。' },
      ],
    },
    {
      id: 'init', label: '引发方式（Initiation）', def: 0,
      options: [
        { label: 'hν（本例）', text: '光解，常在低温下进行。' },
        { label: 'Ag₂O 或 PhCO₂Ag', text: '银（I）催化下温和加热即可反应，可能经银卡宾类中间体（待核实）。' },
        { label: '单纯加热', dE: { TS1: -0.1 }, text: '需要较高温度，副反应较多（能量为示意）。' },
      ],
    },
    {
      id: 'trap', label: '烯酮的捕获（Trapping）', def: 0,
      options: [
        { label: 'H₂O', text: '得到 R–CH₂–COOH，比原来的酸多一个 CH₂（Arndt–Eistert：RCOOH → RCOCl → RCOCHN₂ → RCH₂COOH）。' },
        { label: 'R′OH', text: '得到酯 R–CH₂–COOR′。' },
        { label: 'R′₂NH', text: '得到酰胺 R–CH₂–CONR′₂。' },
        { label: '环状 α-重氮酮', text: '迁移的是环上的 C–C 键，结果是缩环（如 2-重氮环己酮 → 环戊烷衍生物）。' },
      ],
    },
  ],
  caveats: ['只画到烯酮为止；烯酮与水的加成（经烯二醇）没有画出。', '激发态的具体电子组态与跃迁类型未画出。'],
};
export default rx;
