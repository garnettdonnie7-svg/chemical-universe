import type { Reaction, Vec3, NoteDef } from '../../../engine/types.ts';
import { D2R, tet3, vfrom, vmul, vnorm } from '../../../engine/geom.ts';

const X: Vec3 = [1, 0, 0];
const sd = (th: number, ph: number): Vec3 => [Math.cos(th * D2R), Math.sin(th * D2R) * Math.cos(ph * D2R), Math.sin(th * D2R) * Math.sin(ph * D2R)];
const HO = vnorm([-0.334, 0.943, 0]);

/* th: angle between each substituent and the C->Br axis (109.5 reactant, 90 TS, 70.5 product).
   H at phi 90, CH3 at 210, C2H5 at 330 with Br on +x gives (R)-2-bromobutane. */
function geo(th: number, xO: number, xBr: number): Record<string, Vec3> {
  const p: Record<string, Vec3> = { C2: [0, 0, 0], Br: [xBr, 0, 0], O: [xO, 0, 0] };
  p.Ho = vfrom(p.O, HO, 0.97);
  p.Hc = vmul(sd(th, 90), 1.09);
  const uM = sd(th, 210);
  p.Cm = vmul(uM, 1.53);
  tet3(uM, X).forEach((d, k) => (p['Hm' + (k + 1)] = vfrom(p.Cm, d, 1.09)));
  const uE = sd(th, 330);
  p.Ca = vmul(uE, 1.53);
  const dE = tet3(uE, X, 90);
  p.Cb = vfrom(p.Ca, dE[0], 1.53);
  p.Ha1 = vfrom(p.Ca, dE[1], 1.09);
  p.Ha2 = vfrom(p.Ca, dE[2], 1.09);
  tet3(dE[0], X, 60).forEach((d, k) => (p['Hb' + (k + 1)] = vfrom(p.Cb, d, 1.09)));
  return p;
}
const cfg = (t: string): NoteDef[] => [{ id: 'cfg', at: 'C2', off: [0.2, -1.95, 0.7], text: t }];

const rx: Reaction = {
  id: 'sn2',
  module: 'substitution',
  netCharge: -1,
  equation: 'HO⁻ + (R)-CH₃CH₂CHBrCH₃ → (S)-CH₃CH₂CH(OH)CH₃ + Br⁻',
  view: { target: [0, 0.3, 0], dir: [0.22, 0.32, 1], dist: 13 },
  atoms: [
    { id: 'C2', el: 'C' }, { id: 'Br', el: 'Br' }, { id: 'Hc', el: 'H' }, { id: 'Cm', el: 'C' }, { id: 'Hm1', el: 'H' }, { id: 'Hm2', el: 'H' }, { id: 'Hm3', el: 'H' },
    { id: 'Ca', el: 'C' }, { id: 'Ha1', el: 'H' }, { id: 'Ha2', el: 'H' }, { id: 'Cb', el: 'C' }, { id: 'Hb1', el: 'H' }, { id: 'Hb2', el: 'H' }, { id: 'Hb3', el: 'H' },
    { id: 'O', el: 'O' }, { id: 'Ho', el: 'H' },
  ],
  bonds: [
    { a: 'C2', b: 'Br', o: 1 }, { a: 'C2', b: 'O', o: 0 }, { a: 'C2', b: 'Hc', o: 1 }, { a: 'C2', b: 'Cm', o: 1 }, { a: 'C2', b: 'Ca', o: 1 },
    { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 }, { a: 'Ca', b: 'Ha1', o: 1 }, { a: 'Ca', b: 'Ha2', o: 1 }, { a: 'Ca', b: 'Cb', o: 1 },
    { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, { a: 'Cb', b: 'Hb3', o: 1 }, { a: 'O', b: 'Ho', o: 1 },
  ],
  lps: [
    { id: 'oN', atom: 'O', toward: 'C2' },
    { id: 'o2', atom: 'O', tet: ['C2', 'Ho'], k: 0 },
    { id: 'o3', atom: 'O', tet: ['C2', 'Ho'], k: 1 },
    { id: 'b1', atom: 'Br', away: 'C2', ang: 70.5, az: 0, hint: [0, 1, 0] },
    { id: 'b2', atom: 'Br', away: 'C2', ang: 70.5, az: 120, hint: [0, 1, 0] },
    { id: 'b3', atom: 'Br', away: 'C2', ang: 70.5, az: 240, hint: [0, 1, 0] },
    { id: 'b4', atom: 'Br', toward: 'C2', on: 0 },
  ],
  orbitals: [
    { id: 'homo', lobes: [{ at: 'O', toward: 'C2', len: 1.25, w: 0.62, ph: -1 }, { at: 'O', away: 'C2', len: 0.42, w: 0.34, ph: 1 }] },
    {
      id: 'sigma',
      lobes: [
        { at: 'C2', away: 'Br', len: 1.35, w: 0.72, ph: -1 }, { at: 'C2', toward: 'Br', len: 0.6, w: 0.4, ph: 1 },
        { at: 'Br', toward: 'C2', len: 0.72, w: 0.5, ph: -1 }, { at: 'Br', away: 'C2', len: 1.0, w: 0.62, ph: 1 },
      ],
      nodes: [{ between: ['C2', 'Br'], f: 0.42, r: 0.78 }],
    },
    {
      id: 'ts',
      lobes: [
        { at: 'C2', toward: 'O', len: 1.0, w: 0.6, ph: -1 }, { at: 'C2', toward: 'Br', len: 1.0, w: 0.6, ph: 1 },
        { at: 'O', toward: 'C2', len: 0.85, w: 0.55, ph: -1 }, { at: 'Br', toward: 'C2', len: 0.95, w: 0.6, ph: 1 },
      ],
      nodes: [{ between: ['C2', 'Br'], f: 0, r: 0.7 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'oN' }, to: { atom: 'C2' }, side: [0, 0, 1] },
    { id: 'a2', from: { bond: ['C2', 'Br'] }, to: { atom: 'Br' }, side: [0, 0, 1], bend: 0.55 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: geo(109.47, -5.4, 1.94), q: { O: '−' }, notes: cfg('(R)'), ep: 0,
      text: '亲核试剂（nucleophile）HO⁻ 与 (R)-2-溴丁烷。C–Br 键极化，碳带部分正电荷（δ+），Br 是离去基团（leaving group）。',
    },
    {
      title: '背面进攻（Backside attack）', pos: geo(107.5, -3.3, 1.97), q: { O: '−' }, notes: cfg('(R)'), arrows: ['a1', 'a2'], orbs: ['homo', 'sigma'], ep: 0.27,
      text: 'HO⁻ 沿 C–Br 键轴、从 Br 的正对面接近碳。弯箭头：O 的孤对电子指向 C；C–Br 成键电子对移向 Br。',
      orb: '亲核试剂的 HOMO（O 的孤对电子）与 C–Br 的 σ* 轨道同相重叠（同色相对）。σ* 在 C 与 Br 之间有节面（灰色圆盘），碳上较大的一叶位于背面，所以沿键轴从背面进攻重叠最好；电子填入 σ* 会削弱并断开 C–Br 键。',
    },
    {
      title: '过渡态（Transition state, ‡）', ts: true, pos: geo(90, -2.02, 2.38), bonds: { 'C2-O': 0.5, 'C2-Br': 0.5 }, lp: { oN: 0.4, b4: 0.4 }, q: { O: 'δ−', Br: 'δ−' }, notes: cfg('平面'), arrows: ['a1', 'a2'], orbs: ['ts'], ep: 0.5,
      text: 'C···O 与 C···Br 都是部分键（虚线）；中心碳为三角双锥（trigonal bipyramidal），H、CH₃、C₂H₅ 共平面，负电荷分散在 O 与 Br 上。成键与断键同步（协同, concerted），没有中间体。',
      orb: '过渡态中碳近似 sp² 杂化，未杂化的 p 轨道（节面穿过碳核）两叶分别与 O 和 Br 的轨道同相部分重叠，相当于三中心四电子体系，使 O···C···Br 呈直线排列。',
    },
    {
      title: '构型翻转（Walden inversion）', pos: geo(70.53, -1.43, 3.4), bonds: { 'C2-O': 1, 'C2-Br': 0 }, lp: { oN: 0, b4: 1 }, q: { Br: '−' }, notes: cfg('(S)'), ep: 0.74,
      text: '三个取代基像被风吹翻的伞一样翻到另一侧；C–O 键形成，Br⁻ 带着原 C–Br 键的电子对离开。',
    },
    {
      title: '产物（Products）', pos: geo(70.53, -1.43, 5.6), q: { Br: '−' }, notes: cfg('(S)'), ep: 1,
      text: '得到 (S)-2-丁醇与 Br⁻。速率 = k[RBr][HO⁻]（二级动力学, second-order kinetics）；立体专一地构型翻转（inversion of configuration）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.22, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.5, E: 0.86, type: 'TS', label: 'TS‡' },
      { id: 'P', x: 1, E: 0.06, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'sub', label: '底物（Substrate）', def: 2,
      options: [
        { label: 'CH₃X（甲基）', dE: { TS1: -0.2 }, text: '甲基卤代物背面最空旷，SN2 最快。' },
        { label: '1°（伯）', dE: { TS1: -0.11 }, text: '伯卤代烷：空阻小，SN2 快。' },
        { label: '2°（仲，本例）', text: '仲卤代烷：两个烷基部分阻挡背面，SN2 较慢，并与 E2 消除竞争。' },
        { label: '3°（叔）', dE: { TS1: 0.62 }, text: '叔卤代烷：三个烷基挡住背面，SN2 实际上不发生；机理改为经碳正离子的 SN1（强碱下还有 E2）。', jump: 'sn1' },
        { label: '新戊基（neopentyl）', dE: { TS1: 0.42 }, text: '新戊基虽是伯碳，但 β 位的叔丁基挡住背面进攻路线，SN2 极慢。' },
      ],
    },
    {
      id: 'nu', label: '亲核试剂（Nucleophile）', def: 0,
      options: [
        { label: 'HO⁻', text: 'HO⁻：带负电荷的强亲核试剂，同时也是强碱。' },
        { label: 'CN⁻', dE: { TS1: -0.04, P: -0.04 }, text: 'CN⁻：以碳原子进攻，亲核性好、碱性较弱，E2 竞争较小。' },
        { label: 'I⁻', dE: { TS1: -0.03, P: 0.12 }, text: 'I⁻：可极化性高（polarizable），在质子溶剂中也是很好的亲核试剂；产物与反应物能量接近，反应可逆。' },
        { label: 'H₂O', dE: { TS1: 0.3, P: 0.15 }, text: 'H₂O：中性、亲核性弱，SN2 很慢；仲卤代烷在水中更可能经 SN1 溶剂解（solvolysis）。', jump: 'sn1' },
      ],
    },
    {
      id: 'sol', label: '溶剂（Solvent）', def: 0,
      options: [
        { label: '极性非质子（DMSO、丙酮）', text: '极性非质子溶剂（polar aprotic）不以氢键包裹阴离子，亲核试剂活性高，SN2 快。' },
        { label: '极性质子（H₂O、EtOH）', dE: { TS1: 0.13 }, text: '极性质子溶剂（polar protic）以氢键溶剂化亲核阴离子，使其稳定、活性下降，SN2 变慢（对小而“硬”的 HO⁻、F⁻ 影响最大）。' },
      ],
    },
    {
      id: 'lg', label: '离去基团（Leaving group）', def: 1,
      options: [
        { label: 'Cl', dE: { TS1: 0.08, P: 0.05 }, text: 'Cl⁻ 碱性比 Br⁻ 强，离去能力稍差。' },
        { label: 'Br', text: 'Br⁻：弱碱，好的离去基团。' },
        { label: 'I', dE: { TS1: -0.07, P: -0.03 }, text: 'I⁻：最弱的碱、C–I 键最弱，最好的卤素离去基团。' },
        { label: 'OTs', dE: { TS1: -0.09, P: -0.05 }, text: '对甲苯磺酸根（TsO⁻）：负电荷由共振分散，极好的离去基团。' },
        { label: 'F', dE: { TS1: 0.36, P: 0.15 }, text: 'F⁻：C–F 键强且 F⁻ 碱性相对强，基本不作为 SN2 离去基团。' },
      ],
    },
  ],
  caveats: [
    '仲卤代烷与强碱 HO⁻ 作用时，E2 消除是重要的竞争反应；此处只演示取代路径。',
    'R/S 标记由 CIP 优先级决定。本例中 OH 与 Br 都是优先级最高的基团，几何上的构型翻转恰好对应 R→S；换成其他底物时，构型翻转不一定伴随标记字母改变。',
    '图中键长、键角取典型值，过渡态中 C···O、C···Br 距离为示意。',
  ],
};
export default rx;
