import type { NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { vfrom, vnorm } from '../../../engine/geom.ts';
import { SUBST, lp3 } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const HO = vnorm([-0.334, 0.943, 0]);
/* chiral chlorosilane EtMeHSi–Cl: th = angle of H/Me/Et from the Si→Cl axis (+x); O of HO⁻ at xO, Cl at xCl */
function geo(th: number, xO: number, xCl: number): Pos {
  const p: Pos = { Si: [0, 0, 0], Cl: [xCl, 0, 0], O: [xO, 0, 0] };
  p.Ho = vfrom(p.O, HO, 0.97);
  SUBST.grow(p, 'Hs', [0, 0, 0], SUBST.sd(th, 90), 'H', 1.48);
  SUBST.grow(p, 'M', [0, 0, 0], SUBST.sd(th, 210), 'Me', 1.87);
  SUBST.grow(p, 'E', [0, 0, 0], SUBST.sd(th, 330), 'Et', 1.88);
  return p;
}
const cfg = (t: string): NoteDef[] => [{ id: 'cfg', at: 'Si', off: [0.2, -2.3, 0.8], text: t }];

const rx: Reaction = {
  id: 'si-substitution',
  module: 'substitution',
  netCharge: -1,
  equation: 'HO⁻ + (R)-EtMeHSi–Cl → (S)-EtMeHSi–OH + Cl⁻（经五配位硅，构型翻转）',
  view: { target: [0, 0.3, 0], dir: [0.22, 0.32, 1], dist: 15 },
  atoms: [{ id: 'Si', el: 'Si' }, { id: 'Cl', el: 'Cl' }, { id: 'Hs', el: 'H' }, ...SUBST.atoms('M', 'Me'), ...SUBST.atoms('E', 'Et'), { id: 'O', el: 'O' }, { id: 'Ho', el: 'H' }],
  bonds: [
    { a: 'Si', b: 'Cl', o: 1 }, { a: 'Si', b: 'O', o: 0 }, { a: 'Si', b: 'Hs', o: 1 },
    ...SUBST.bonds('Si', 'M', 'Me'), ...SUBST.bonds('Si', 'E', 'Et'),
    { a: 'O', b: 'Ho', o: 1 },
  ],
  lps: [
    { id: 'oN', atom: 'O', toward: 'Si' },
    { id: 'o2', atom: 'O', tet: ['Si', 'Ho'], k: 0 },
    { id: 'o3', atom: 'O', tet: ['Si', 'Ho'], k: 1 },
    ...lp3('Cl', 'Si', [0, 1, 0]),
    { id: 'ClL4', atom: 'Cl', toward: 'Si', on: 0 },
  ],
  orbitals: [
    { id: 'homo', lobes: [{ at: 'O', toward: 'Si', len: 1.25, w: 0.62, ph: -1 }, { at: 'O', away: 'Si', len: 0.42, w: 0.34, ph: 1 }] },
    {
      id: 'sigma',
      lobes: [
        { at: 'Si', away: 'Cl', len: 1.45, w: 0.8, ph: -1 }, { at: 'Si', toward: 'Cl', len: 0.6, w: 0.42, ph: 1 },
        { at: 'Cl', toward: 'Si', len: 0.7, w: 0.48, ph: -1 }, { at: 'Cl', away: 'Si', len: 0.95, w: 0.6, ph: 1 },
      ],
      nodes: [{ between: ['Si', 'Cl'], f: 0.42, r: 0.8 }],
    },
    {
      id: 'tbp',
      lobes: [
        { at: 'Si', toward: 'O', len: 1.0, w: 0.62, ph: -1 }, { at: 'Si', toward: 'Cl', len: 1.0, w: 0.62, ph: 1 },
        { at: 'O', toward: 'Si', len: 0.8, w: 0.52, ph: -1 }, { at: 'Cl', toward: 'Si', len: 0.9, w: 0.58, ph: 1 },
      ],
      nodes: [{ between: ['Si', 'Cl'], f: 0, r: 0.75 }],
    },
  ],
  arrows: [
    { id: 's1', from: { lp: 'oN' }, to: { atom: 'Si' }, side: [0, 0, 1] },
    { id: 's2', from: { bond: ['Si', 'Cl'] }, to: { atom: 'Cl' }, side: [0, 0, 1], bend: 0.55 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: geo(109.47, -5.2, 2.05), q: { O: '−' }, arrows: ['s1'], orbs: ['homo', 'sigma'], notes: cfg('(R)'), ep: 0,
      text: 'HO⁻ 与手性氯硅烷 EtMeHSi–Cl。HO⁻ 沿 Si–Cl 键轴从背面接近硅。',
      orb: 'Si–Cl 的 σ* 轨道（Si 与 Cl 之间有节面）能量较低，在 Si 背面的一叶较大；Si 原子大、键长，背面空阻小，HO⁻ 的 HOMO 很容易与之同相重叠。',
    },
    {
      title: '加成（TS1‡）', ts: true, pos: geo(100, -2.4, 2.1), bonds: { 'Si-O': 0.5 }, lp: { oN: 0.4 }, q: { O: 'δ−', Si: 'δ−' }, arrows: ['s1'], orbs: ['homo', 'sigma'], notes: cfg('(R)'), ep: 0.25,
      text: 'Si–O 键开始形成，三个取代基向平面靠拢。',
    },
    {
      title: '五配位硅中间体（Pentacoordinate silicate）', pos: geo(90, -1.85, 2.3), bonds: { 'Si-O': 1 }, lp: { oN: 0 }, q: { Si: '−' }, arrows: ['s2'], orbs: ['tbp'], notes: cfg('三角双锥'), ep: 0.5,
      text: '得到三角双锥构型的五配位硅负离子（silicate）：HO 与 Cl 在两个轴向位置，H、CH₃、C₂H₅ 在赤道平面。与碳的 SN2 不同，这是能量极小的中间体。',
      orb: '轴向的 O–Si–Cl 通过三中心四电子键成键（Si 的 p 轨道两叶分别与 O、Cl 同相重叠，示意）；不需要用 Si 的 3d 轨道来解释五配位。',
    },
    {
      title: '消除（TS2‡）', ts: true, pos: geo(80, -1.72, 2.9), bonds: { 'Si-Cl': 0.5 }, lp: { ClL4: 0.4 }, q: { Si: 'δ−', Cl: 'δ−' }, arrows: ['s2'], orbs: ['tbp'], ep: 0.72,
      text: '轴向的 Cl⁻ 离去，三个赤道取代基继续向另一侧翻转。',
    },
    {
      title: '产物（Products）', pos: geo(70.53, -1.65, 4.6), bonds: { 'Si-Cl': 0 }, lp: { ClL4: 1 }, q: { Cl: '−' }, notes: cfg('(S)：构型翻转'), ep: 1,
      text: '得到硅醇和 Cl⁻。进攻与离去都在轴向、彼此相对，结果构型翻转（R→S）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.35, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.25, E: 0.5, type: 'TS', label: 'TS1‡' },
      { id: 'I', x: 0.5, E: 0.38, type: 'I', label: '五配位硅' },
      { id: 'TS2', x: 0.72, E: 0.55, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.05, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'lg', label: '离去基团（Leaving group）', def: 0,
      options: [
        { label: 'Cl（本例）', text: '好的离去基团从轴向直接离去，与进攻基团相对，构型翻转。' },
        { label: 'H 或 OR（差离去基团）', dE: { TS2: 0.15, I: -0.05 }, text: '差离去基团离去慢，五配位中间体寿命长，可能先发生 Berry 假旋转（pseudorotation）把离去基团转到轴向再离去，结果可得到构型保持的产物（Sommer 等的研究，具体规律待核实）。' },
      ],
    },
    {
      id: 'center', label: '中心原子（Central atom）', def: 0,
      options: [
        { label: 'Si（本例）', text: 'Si 原子大、Si–X 键长、σ*(Si–X) 能量低，五配位物种可以是真正的中间体。' },
        { label: 'C（对比）', dE: { TS1: 0.25, I: 0.4 }, text: '碳太小，五配位结构只是过渡态（SN2），没有中间体。', jump: 'sn2' },
      ],
    },
    {
      id: 'nu', label: '亲核试剂（Nucleophile）', def: 0,
      options: [
        { label: 'HO⁻（本例）', text: '带负电荷的强亲核试剂。' },
        { label: 'H₂O', dE: { TS1: 0.12, I: 0.1 }, text: '中性水较慢，但氯硅烷遇水仍会迅速水解（同时生成 HCl）。' },
      ],
    },
  ],
  caveats: [
    '存在争议：五配位硅物种在许多体系中是中间体，但具体是中间体还是过渡态取决于取代基和亲核试剂；图中哪一步决速为示意（待核实）。',
    '较早的教材用 Si 的 3d 轨道参与成键解释五配位，现在一般认为 d 轨道贡献很小，用三中心四电子键和低能 σ* 解释。',
    'CIP 优先级 Cl > 乙基 > 甲基 > H（反应物）与 OH > 乙基 > 甲基 > H（产物）顺序相同，几何翻转对应 R→S。',
  ],
};
export default rx;
