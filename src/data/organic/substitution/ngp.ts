import type { NoteDef, OrbitalDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, merge, vfrom, vmul, vnorm } from '../../../engine/geom.ts';
import { lp3, SUBST } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/* (R)-2-bromopropanoate: Ca carries H, CH3, COO⁻ and Br (on +x) */
const core = (th: number): Pos => {
  const p: Pos = { Ca: [0, 0, 0] };
  p.Ha = vfrom([0, 0, 0], SUBST.sd(th, 120), 1.09);
  SUBST.grow(p, 'M', [0, 0, 0], SUBST.sd(th, 240), 'Me');
  return p;
};
/* carboxylate carbon and oxygens: reactant (r), transition state (ts), α-lactone (l) */
const CX: Record<'r' | 'ts' | 'l', Pos> = {
  r: { Cc: [-0.511, 1.443, 0], O1: [-1.761, 1.607, 0], O2: [0.356, 2.358, 0] },
  ts: { Cc: [-0.64, 1.38, 0], O1: [-1.8, 0.75, 0], O2: [-0.05, 2.45, 0] },
  l: { Cc: [-0.75, 1.3, 0], O1: [-1.45, 0, 0], O2: [-0.77, 2.49, 0] },
};
const OH = (O: Vec3): Pos => ({ Oh: O, Hh: vfrom(O, bent(vnorm(vmul(O, -1)), [0, 1, 0], 109), 0.97) });
const P: Pos[] = [
  merge(core(109.47), CX.r, { Br: [1.95, 0, 0] }, OH([5.0, 2.2, 0.8])),
  merge(core(90), CX.ts, { Br: [2.45, 0, 0] }, OH([4.6, 1.6, 0.5])),
  merge(core(62), CX.l, { Br: [3.6, -2.6, 0.6] }, OH([3.1, 0.2, 0])),
  merge(core(90), CX.ts, { Br: [4.2, -3.2, 0.8] }, OH([2.05, 0, 0])),
  merge(core(109.47), CX.r, { Br: [4.6, -3.6, 1.0] }, OH([1.43, 0, 0])),
];
const cfg = (t: string): NoteDef[] => [{ id: 'cfg', at: 'Ca', off: [0.2, -2.2, 0.6], text: t }];
/** σ* of the a–b bond: large lobe on a pointing away from b, node between them */
const sigStar = (id: string, a: string, b: string): OrbitalDef => ({
  id,
  lobes: [
    { at: a, away: b, len: 1.2, w: 0.66, ph: -1 }, { at: a, toward: b, len: 0.52, w: 0.36, ph: 1 },
    { at: b, toward: a, len: 0.62, w: 0.42, ph: -1 }, { at: b, away: a, len: 0.9, w: 0.56, ph: 1 },
  ],
  nodes: [{ between: [a, b], f: 0.44, r: 0.68 }],
});

const rx: Reaction = {
  id: 'ngp',
  module: 'substitution',
  netCharge: -2,
  equation: '(R)-CH₃CHBrCOO⁻ + HO⁻（稀）→ (R)-CH₃CH(OH)COO⁻ + Br⁻（经 α-内酯，两次翻转）',
  view: { target: [0.8, 0.4, 0], dir: [0.15, 0.3, 1], dist: 15 },
  atoms: [
    { id: 'Ca', el: 'C' }, { id: 'Ha', el: 'H' },
    ...SUBST.atoms('M', 'Me'),
    { id: 'Cc', el: 'C' }, { id: 'O1', el: 'O' }, { id: 'O2', el: 'O' }, { id: 'Br', el: 'Br' }, { id: 'Oh', el: 'O' }, { id: 'Hh', el: 'H' },
  ],
  bonds: [
    { a: 'Ca', b: 'Br', o: 1 }, { a: 'Ca', b: 'O1', o: 0 }, { a: 'Ca', b: 'Cc', o: 1 }, { a: 'Ca', b: 'Ha', o: 1 },
    ...SUBST.bonds('Ca', 'M', 'Me'),
    { a: 'Cc', b: 'O1', o: 1 }, { a: 'Cc', b: 'O2', o: 2 }, { a: 'Ca', b: 'Oh', o: 0 }, { a: 'Oh', b: 'Hh', o: 1 },
  ],
  lps: [
    { id: 'o1a', atom: 'O1', toward: 'Ca' },
    { id: 'o1b', atom: 'O1', tet: ['Cc', 'Ca'], k: 0 },
    { id: 'o1c', atom: 'O1', tet: ['Cc', 'Ca'], k: 1 },
    { id: 'o2a', atom: 'O2', away: 'Cc', ang: 60, az: 0, ref: 'Ca' },
    { id: 'o2b', atom: 'O2', away: 'Cc', ang: 60, az: 180, ref: 'Ca' },
    ...lp3('Br', 'Ca', [0, 0, 1]),
    { id: 'BrL4', atom: 'Br', toward: 'Ca', on: 0 },
    { id: 'h1', atom: 'Oh', toward: 'Ca' },
    { id: 'h2', atom: 'Oh', tet: ['Ca', 'Hh'], k: 0 },
    { id: 'h3', atom: 'Oh', tet: ['Ca', 'Hh'], k: 1 },
  ],
  orbitals: [
    { id: 'nu1', lobes: [{ at: 'O1', toward: 'Ca', len: 1.0, w: 0.55, ph: -1 }] },
    sigStar('sig1', 'Ca', 'Br'),
    { id: 'nu2', lobes: [{ at: 'Oh', toward: 'Ca', len: 1.1, w: 0.6, ph: -1 }] },
    sigStar('sig2', 'Ca', 'O1'),
  ],
  arrows: [
    { id: 'g1', from: { lp: 'o1a' }, to: { atom: 'Ca' }, side: [0, 0, 1] },
    { id: 'g2', from: { bond: ['Ca', 'Br'] }, to: { atom: 'Br' }, side: [0, 0, 1], bend: 0.5 },
    { id: 'g3', from: { lp: 'h1' }, to: { atom: 'Ca' }, side: [0, 0, 1] },
    { id: 'g4', from: { bond: ['Ca', 'O1'] }, to: { atom: 'O1' }, side: [0, 0, 1], bend: 0.5 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], q: { O1: '−', Oh: '−' }, arrows: ['g1', 'g2'], orbs: ['nu1', 'sig1'], notes: cfg('(R)'), ep: 0,
      text: '(R)-2-溴丙酸根在稀碱（或 Ag₂O）中。分子内羧酸根的氧位于 C–Br 键背面附近，是“邻近基团”（neighboring group）。',
      orb: '羧酸根氧的孤对电子（HOMO）与 C–Br 的 σ* 同相重叠，几何上氧恰好能到达 C–Br 键轴的背面。分子内进攻的熵代价小，所以比外部的 HO⁻ 更快（邻基协助, anchimeric assistance）。',
    },
    {
      title: '第一次 SN2（TS1‡，决速步）', ts: true, pos: P[1], bonds: { 'Ca-O1': 0.5, 'Ca-Br': 0.5 }, lp: { o1a: 0.4, BrL4: 0.4 }, q: { O1: 'δ−', Br: 'δ−', Oh: '−' }, arrows: ['g1', 'g2'], orbs: ['nu1', 'sig1'], notes: cfg('翻转 ①'), ep: 0.28,
      text: '羧酸根氧从背面进攻 α 碳，Br⁻ 离去，α 碳第一次构型翻转。这是分子内反应，速率只与底物浓度有关（一级）。',
    },
    {
      title: 'α-内酯中间体（α-Lactone）', pos: P[2], bonds: { 'Ca-O1': 1, 'Ca-Br': 0 }, lp: { o1a: 0, BrL4: 1 }, q: { Br: '−', Oh: '−' }, arrows: ['g3', 'g4'], orbs: ['nu2', 'sig2'], notes: cfg('已翻转一次'), ep: 0.5,
      text: '三元环 α-内酯张力很大，α 碳已翻转一次。外部亲核试剂只能从环内 C–O 键的背面进攻。',
      orb: 'HO⁻ 的 HOMO 与环内 C–O 键的 σ* 同相重叠（C 与 O 之间有节面），进攻方向与第一次相反。',
    },
    {
      title: '第二次 SN2（TS2‡）', ts: true, pos: P[3], bonds: { 'Ca-O1': 0.5, 'Ca-Oh': 0.5 }, lp: { o1a: 0.4, h1: 0.4 }, q: { Oh: 'δ−', O1: 'δ−', Br: '−' }, arrows: ['g3', 'g4'], orbs: ['nu2', 'sig2'], notes: cfg('翻转 ②'), ep: 0.7,
      text: 'HO⁻ 从 C–O 键背面进攻 α 碳，三元环打开，α 碳第二次构型翻转。',
    },
    {
      title: '产物（Products）', pos: P[4], bonds: { 'Ca-O1': 0, 'Ca-Oh': 1 }, lp: { o1a: 1, h1: 0 }, q: { O1: '−', Br: '−' }, notes: cfg('(R)：净保持'), ep: 1,
      text: '得到 (R)-乳酸根（2-羟基丙酸根）与 Br⁻：两次翻转相抵，净结果构型保持（retention），OH 恰好落在原 Br 的位置。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.3, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.28, E: 0.78, type: 'TS', label: 'TS1‡' },
      { id: 'I', x: 0.5, E: 0.58, type: 'I', label: 'α-内酯' },
      { id: 'TS2', x: 0.7, E: 0.66, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.05, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'ng', label: '邻近基团（Neighboring group）', def: 0,
      options: [
        { label: 'COO⁻（本例）', text: '羧酸根带负电荷、位置合适，邻基协助显著。' },
        { label: 'COOH（酸性条件）', dE: { TS1: 0.22, I: 0.2 }, text: '中性羧基的亲核性弱得多，邻基协助大大减弱；若有强亲核试剂，直接 SN2（构型翻转）可能占主导。', jump: 'sn2' },
      ],
    },
    {
      id: 'ag', label: 'Ag⁺（Ag₂O）', def: 0,
      options: [
        { label: '无', text: '仅靠羧酸根推动 Br⁻ 离去。' },
        { label: 'Ag₂O', dE: { TS1: -0.12 }, text: 'Ag⁺ 与 Br 配位、帮助 C–Br 键断裂（生成 AgBr），第一步更快；此时过渡态的碳正离子特征更强（示意）。' },
      ],
    },
    {
      id: 'oh', label: '[HO⁻] 浓度', def: 0,
      options: [
        { label: '低（稀碱）', text: '外部 HO⁻ 浓度低，直接 SN2 慢，邻基参与路径占优，构型保持。' },
        { label: '高（浓 NaOH）', dE: { TS2: -0.06 }, text: 'HO⁻ 浓度高时，双分子的第二步有效能垒下降；同时 HO⁻ 直接对 C–Br 进行 SN2 的速率大增，开始与邻基参与竞争，产物中出现构型翻转的 (S)-乳酸根。', jump: 'sn2' },
      ],
    },
  ],
  caveats: [
    'α-内酯是否为真正的三元环中间体存在争议：也有观点认为它更接近两性离子或紧密离子对；有报道在低温基质中检测到 α-内酯。无论哪种描述，立体化学结果（净构型保持）相同。',
    '其他典型的邻基参与：β-位硫醚或胺（经环状锍离子或吖丙啶鎓离子）、邻位乙酰氧基（经乙酰氧鎓离子），都表现为速率加快和两次翻转后的构型保持。',
    '本例中 Br 与 OH 都是优先级最高的基团，几何上的构型保持对应 R→R。',
  ],
};
export default rx;
