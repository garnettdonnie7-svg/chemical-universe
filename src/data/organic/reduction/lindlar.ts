import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { fill1, vfrom, vnorm } from '../../../engine/geom.ts';
import { lerpPos } from '../helpers.ts';
import { H2_SITES, PD, PD_ATOMS, SURFACE_CYCLE, methylMemo } from './catalytic-hydrogenation.ts';

type Pos = Record<string, Vec3>;
/*
 * 2-Butyne over the (poisoned) Pd surface kit of reduction/catalytic-hydrogenation: the C≡C lies along x above
 * PdB, the molecular plane of the product is the vertical xy plane at z = 1.4. Both H atoms come from the surface
 * (−y side), so the methyls end up on the same (upper) side: cis-2-butene, which desorbs instead of being reduced.
 */
const Z = 1.4;
/* surface H atoms sit on the back row here (PdD / PdF), away from the long axis of the butyne */
const ADS = { Ha: [-2.75, 1.55, -1.1] as Vec3, Hb: [2.75, 1.55, -1.1] as Vec3 };
const meH = methylMemo();
const withMe = (p: Pos): Pos => ({ ...p, ...meH('1', p.Cm1, p.C1, ['Hm1', 'Hm2', 'Hm3']), ...meH('2', p.Cm2, p.C2, ['Hm4', 'Hm5', 'Hm6'], 60) });
/* alkyne / bent alkyne centred at (x0, h); `bend` = deviation (deg) of the methyls from linearity, upward */
function alkyne(h: number, L: number, bend: number, x0 = 0): Pos {
  const b = (bend * Math.PI) / 180;
  const C1: Vec3 = [x0 - L / 2, h, Z];
  const C2: Vec3 = [x0 + L / 2, h, Z];
  return withMe({ C1, C2, Cm1: vfrom(C1, [-Math.cos(b), Math.sin(b), 0], 1.46), Cm2: vfrom(C2, [Math.cos(b), Math.sin(b), 0], 1.46) });
}
/* sp2 alkene carbons in the xy plane: each carbon gets its methyl up-outward and its 3rd slot (H or Pd) down-outward */
function alkene(C1: Vec3, C2: Vec3): { p: Pos; d1: Vec3; d2: Vec3 } {
  const up1 = vnorm([-0.5, 0.866, 0]);
  const up2 = vnorm([0.5, 0.866, 0]);
  const p = withMe({ C1, C2, Cm1: vfrom(C1, up1, 1.5), Cm2: vfrom(C2, up2, 1.5) });
  return { p, d1: fill1(C1, C2, p.Cm1), d2: fill1(C2, C1, p.Cm2) };
}
const F: Pos[] = [];
F[0] = { ...PD, ...H2_SITES.R, ...alkyne(5.0, 1.2, 0) };
F[2] = { ...PD, ...ADS, ...alkyne(3.8, 1.2, 0) };
F[1] = { ...lerpPos(F[0], F[2], 0.5), ...H2_SITES.TS };
F[4] = { ...PD, ...ADS, ...alkyne(2.15, 1.27, 25) };
F[3] = lerpPos(F[2], F[4], 0.5);
/* k6: vinyl–Pd (half-hydrogenated): C2 bonded to PdB, Ha on C1 (down-left) */
{
  const a = alkene([-0.67, 2.1, Z], [0.67, 2.1, Z]);
  F[6] = { ...PD, ...a.p, Ha: vfrom(a.p.C1, a.d1, 1.09), Hb: ADS.Hb };
}
{
  const a = alkene([-0.65, 2.12, Z], [0.65, 2.12, Z]);
  F[5] = { ...PD, ...F[4], ...lerpPos(F[4], F[6], 0.5), Ha: vfrom(a.p.C1, a.d1, 1.5) };
}
/* k8: cis-2-butene desorbed; k7: Hb arriving at C2 */
{
  const a = alkene([-0.67, 3.9, Z], [0.67, 3.9, Z]);
  F[8] = { ...PD, ...a.p, Ha: vfrom(a.p.C1, a.d1, 1.09), Hb: vfrom(a.p.C2, a.d2, 1.09) };
  const b = alkene([-0.67, 2.5, Z], [0.67, 2.5, Z]);
  F[7] = { ...PD, ...b.p, Ha: vfrom(b.p.C1, b.d1, 1.09), Hb: vfrom(b.p.C2, b.d2, 1.5) };
}

const rx: Reaction = {
  id: 'lindlar',
  module: 'reduction',
  netCharge: 0,
  equation: '2-丁炔 + H₂ →（Lindlar 催化剂：Pd/CaCO₃，Pb(OAc)₂，喹啉）顺-2-丁烯（停在烯烃）',
  view: { target: [0, 2.0, 0.8], dir: [0.1, 0.25, 1], dist: 15 },
  atoms: [
    ...PD_ATOMS, { id: 'Ha', el: 'H' }, { id: 'Hb', el: 'H' },
    ...['C1', 'C2', 'Cm1', 'Cm2'].map((id) => ({ id, el: 'C' })), ...['Hm1', 'Hm2', 'Hm3', 'Hm4', 'Hm5', 'Hm6'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    { a: 'PdA', b: 'PdB', o: 1 }, { a: 'PdB', b: 'PdC', o: 1 }, { a: 'PdD', b: 'PdE', o: 1 }, { a: 'PdE', b: 'PdF', o: 1 },
    { a: 'PdA', b: 'PdD', o: 1 }, { a: 'PdB', b: 'PdE', o: 1 }, { a: 'PdC', b: 'PdF', o: 1 },
    { a: 'Ha', b: 'Hb', o: 1 }, { a: 'PdD', b: 'Ha', o: 0 }, { a: 'PdF', b: 'Hb', o: 0 },
    { a: 'C1', b: 'C2', o: 3 }, { a: 'C1', b: 'Cm1', o: 1 }, { a: 'C2', b: 'Cm2', o: 1 },
    ...['1', '2', '3'].map((k) => ({ a: 'Cm1', b: 'Hm' + k, o: 1 })), ...['4', '5', '6'].map((k) => ({ a: 'Cm2', b: 'Hm' + k, o: 1 })),
    { a: 'PdB', b: 'C1', o: 0 }, { a: 'PdB', b: 'C2', o: 0 }, { a: 'C1', b: 'Ha', o: 0 }, { a: 'C2', b: 'Hb', o: 0 },
  ],
  centers: { pi: ['C1', 'C2'] },
  lps: [],
  orbitals: [
    {
      id: 'pi',
      lobes: [
        { at: 'C1', dir: [0, -1, 0], len: 0.85, w: 0.5, ph: 1 }, { at: 'C2', dir: [0, -1, 0], len: 0.85, w: 0.5, ph: 1 },
        { at: 'C1', dir: [0, 1, 0], len: 0.7, w: 0.44, ph: -1 }, { at: 'C2', dir: [0, 1, 0], len: 0.7, w: 0.44, ph: -1 },
        { at: 'PdB', dir: [0, 1, 0], len: 0.9, w: 0.5, ph: 1 },
      ],
    },
  ],
  arrows: [
    { id: 'd1', from: { bond: ['Ha', 'Hb'] }, to: { bond: ['PdD', 'Ha'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'd2', from: { bond: ['Ha', 'Hb'] }, to: { bond: ['PdF', 'Hb'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'a1', from: { bond: ['C1', 'C2'] }, to: { atom: 'PdB' }, side: [0, 0, 1], bend: 0.45 },
    { id: 'h1', from: { bond: ['PdD', 'Ha'] }, to: { bond: ['C1', 'Ha'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'h2', from: { bond: ['C1', 'C2'] }, to: { bond: ['PdB', 'C2'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'r1', from: { bond: ['PdF', 'Hb'] }, to: { bond: ['C2', 'Hb'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'r2', from: { bond: ['PdB', 'C2'] }, to: { atom: 'PdB' }, side: [0, 0, 1], bend: 0.45 },
  ],
  keyframes: [
    { title: 'H₂ + Lindlar 催化剂表面 + 2-丁炔', pos: F[0], arrows: ['d1', 'd2'], ep: 0, text: '机理与普通催化氢化相同（Horiuti–Polanyi）：H₂ 先在 Pd 表面解离。Lindlar 催化剂中的 Pb²⁺ 和喹啉“毒化”了最活泼的位点。' },
    { title: '过渡态 1（TS1‡，H₂ 解离）', ts: true, pos: F[1], bonds: { 'Ha-Hb': 0.5, 'PdD-Ha': 0.5, 'PdF-Hb': 0.5 }, arrows: ['d1', 'd2'], ep: 0.1, text: 'H–H 键断裂，H 原子落到表面上。' },
    { title: '表面 Pd–H', pos: F[2], bonds: { 'Ha-Hb': 0, 'PdD-Ha': 1, 'PdF-Hb': 1 }, arrows: ['a1'], ep: 0.2, text: '炔烃比烯烃更强地吸附在金属表面上，即使在被毒化的催化剂上也能吸附。' },
    { title: '过渡态 2（TS2‡，炔烃吸附）', ts: true, pos: F[3], bonds: { 'PdB-C1': 0.25, 'PdB-C2': 0.25, 'C1-C2': 2.75 }, arrows: ['a1'], orbs: ['pi'], ep: 0.28, text: '炔烃平躺着吸附。' },
    {
      title: 'π-吸附的炔烃', pos: F[4], bonds: { 'PdB-C1': 0.5, 'PdB-C2': 0.5, 'C1-C2': 2.5 }, arrows: ['h1', 'h2'], orbs: ['pi'], ep: 0.38,
      text: '与表面接触的是炔烃的一个 π 键；两个甲基向上弯曲，两个 H 将从下面（表面一侧）加入。',
      orb: '炔烃 π 电子给予金属 d 轨道、金属反馈到 π*（定性示意）；炔烃的 π* 较低、吸附较强，这是它能在毒化的表面上竞争吸附的原因之一。',
    },
    { title: '过渡态 3（TS3‡，第一个 H 加成）', ts: true, pos: F[5], bonds: { 'PdD-Ha': 0.5, 'C1-Ha': 0.5, 'PdB-C1': 0.25, 'PdB-C2': 0.75, 'C1-C2': 2.25 }, arrows: ['h1', 'h2'], ep: 0.5, text: 'H 加到 C1，C2 与 Pd 成 σ 键（乙烯基钯）。' },
    { title: '乙烯基钯（半氢化中间体）', pos: F[6], bonds: { 'PdD-Ha': 0, 'C1-Ha': 1, 'PdB-C1': 0, 'PdB-C2': 1, 'C1-C2': 2 }, arrows: ['r1', 'r2'], ep: 0.6, text: 'H 与 Pd 在 C=C 的同一侧（顺式加成）。' },
    { title: '过渡态 4（TS4‡，第二个 H 加成）', ts: true, pos: F[7], bonds: { 'PdF-Hb': 0.5, 'C2-Hb': 0.5, 'PdB-C2': 0.5 }, arrows: ['r1', 'r2'], ep: 0.74, text: '第二个 H 也从同一侧加入。' },
    {
      title: '顺-2-丁烯（脱附）', pos: F[8], bonds: { 'PdF-Hb': 0, 'C2-Hb': 1, 'PdB-C2': 0 }, ep: 1,
      text: '得到顺式（Z）烯烃。烯烃在毒化的表面上吸附很弱，立即脱附，不再被还原为丁烷——这就是部分氢化能停在烯烃的原因。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.62, type: 'R', label: 'H₂ + 炔烃' },
      { id: 'TS1', x: 0.1, E: 0.68, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.2, E: 0.45, type: 'I', label: '表面 H' },
      { id: 'TS2', x: 0.28, E: 0.47, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.38, E: 0.28, type: 'I', label: 'π-吸附' },
      { id: 'TS3', x: 0.5, E: 0.6, type: 'TS', label: 'TS3‡（决速，待核实）' },
      { id: 'I3', x: 0.6, E: 0.36, type: 'I', label: '乙烯基钯' },
      { id: 'TS4', x: 0.74, E: 0.55, type: 'TS', label: 'TS4‡' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '顺式烯烃' },
    ],
  },
  cycle: SURFACE_CYCLE(['Pd 表面（毒化）', '表面 Pd–H', 'π-吸附炔烃', '乙烯基钯'], [0, 0.2, 0.38, 0.6], ['H₂ 解离吸附', '炔烃吸附', '第一个 H 加成', '第二个 H 加成、烯烃脱附']),
  factors: [
    {
      id: 'cat', label: '催化剂（Catalyst）', def: 0,
      options: [
        { label: 'Lindlar（本例）', text: '毒化的 Pd：只还原炔烃，得到顺式烯烃。' },
        { label: '普通 Pd/C', dE: { P: -0.2 }, text: '烯烃继续吸附、被还原为丁烷（过度还原，示意）。', jump: 'catalytic-hydrogenation' },
        { label: 'Ni₂B（P-2 Ni）', text: '另一种得到顺式烯烃的部分氢化催化剂。' },
      ],
    },
    {
      id: 'alt', label: '立体化学对照（Stereochemistry）', def: 0,
      options: [
        { label: 'H₂ / Lindlar（本例）', text: '顺式加成 → (Z)-烯烃。' },
        { label: 'Na / 液 NH₃', text: '经自由基负离子、反式乙烯基中间体 → (E)-烯烃。', jump: 'dissolving-metal-alkyne' },
      ],
    },
  ],
  caveats: [
    '催化剂表面画成 6 个 Pd 原子；Pb²⁺、喹啉和 CaCO₃ 载体未画出，“毒化”只在说明中描述。',
    'H₂ 解离与 H 原子在表面上的迁移画成一步。',
  ],
};
export default rx;
