import type { Keyframe, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { merge, tet3, vfrom, vmul, vnorm } from '../../../engine/geom.ts';
import { lp3, SUBST } from '../helpers.ts';

type Pos = Record<string, Vec3>;
type Kind = 'H' | 'Me' | 'Et' | 'Pr';

/* (R)-3-bromo-3-methylhexane: propyl, methyl, ethyl around C; Br on +x */
// the propyl chain is grown with an outward hint (+z for its slot) so it zigzags away from the centre,
// clear of the ethyl group and of the C–Br / water axis
const G: { id: string; k: Kind; phi: number; roll?: number; hint?: Vec3 }[] = [
  { id: 'P', k: 'Pr', phi: 90, roll: 0, hint: [0, 0, 1] },
  { id: 'M', k: 'Me', phi: 210 },
  { id: 'E', k: 'Et', phi: 330 },
];
const core = (th: number): Pos => {
  const p: Pos = { C: [0, 0, 0] };
  G.forEach((g) => SUBST.grow(p, g.id, [0, 0, 0], SUBST.sd(th, g.phi), g.k, undefined, g.roll, g.hint));
  return p;
};
const water = (O: Vec3): Pos => {
  const t = tet3(vnorm(O), [0, 1, 0], 0);
  return { Ow: O, Hw1: vfrom(O, t[0], 0.97), Hw2: vfrom(O, t[1], 0.97) };
};
const cfg = (t: string): NoteDef[] => [{ id: 'cfg', at: 'C', off: [0, -2.2, 1.0], text: t }];
const CAT = { C: 'carbocation' as const };

/** v = 'back' (water attacks opposite the departing Br⁻: inversion) or 'front' (retention) */
function frames(v: 'back' | 'front'): Keyframe[] {
  const s = v === 'back' ? -1 : 1;
  const A: Vec3 = [s, 0, 0];
  const OwP = vmul(A, 1.5);
  const t0 = tet3(A, [0, 1, 0], 0)[0];
  const tx = tet3(t0, [0, 0, 1], 0);
  const W2 = (O: Vec3): Pos => ({ Ox: O, Hx1: vfrom(O, tx[0], 0.97), Hx2: vfrom(O, tx[1], 0.97) });
  const park = W2(vfrom(OwP, t0, 4.6));
  const Br: Vec3[] =
    v === 'back'
      ? [[1.97, 0, 0], [2.6, 0, 0], [3.7, 0, 0], [4.3, 0.4, 0], [5.0, 0.8, 0], [5.0, 0.8, 0], [5.4, 1.0, 0]]
      : [[1.97, 0, 0], [2.6, 0, 0], [3.4, -1.3, 0], [3.4, -2.8, -0.6], [3.7, -3.7, -1.1], [3.7, -3.7, -1.1], [3.8, -3.9, -1.2]];
  const Ow: Vec3[] = v === 'back' ? [[-5.2, 0.6, 0], [-4.2, 0.3, 0], [-3.1, 0, 0], [-2.1, 0, 0]] : [[4.8, 2.2, 1.0], [4.4, 1.9, 0.8], [3.1, 1.2, 0.2], [2.1, 0.05, 0]];
  // angle between substituents and +x: 109.5 (sp3, Br side), 90 (planar cation), 70.5 (inverted sp3)
  const th = [109.47, 100, 90, v === 'back' ? 84 : 96, v === 'back' ? 70.53 : 109.47];
  th.push(th[4], th[4]);
  const P: Pos[] = [];
  for (let k = 0; k < 7; k++) {
    const p = merge(core(th[k]), { Br: Br[k] });
    if (k < 4) Object.assign(p, water(Ow[k]), park);
    else {
      Object.assign(p, water(OwP));
      if (k === 4) Object.assign(p, W2(vfrom(OwP, t0, 2.72)));
      if (k === 5) Object.assign(p, W2(vfrom(OwP, t0, 2.45)), { Hw1: vfrom(OwP, t0, 1.25) });
      if (k === 6) Object.assign(p, W2(vfrom(OwP, t0, 3.9)), { Hw1: vfrom(OwP, t0, 2.93) });
    }
    P.push(p);
  }
  const hw = v === 'back' ? 'hwB' : 'hwF';
  const fin = v === 'back' ? '(S)' : '(R)';
  return [
    {
      title: '反应物（Reactants）', pos: P[0], arrows: ['i1'], notes: cfg('(R)'), ep: 0,
      text: '叔卤代烷 (R)-3-溴-3-甲基己烷在水（或含水乙醇）中溶剂解（solvolysis）。极性质子溶剂帮助 C–Br 键异裂（heterolysis）。',
    },
    {
      title: '过渡态 1（TS1‡，决速步）', ts: true, pos: P[1], bonds: { 'C-Br': 0.5 }, lp: { BrL4: 0.4 }, q: { C: 'δ+', Br: 'δ−' }, arrows: ['i1'], notes: cfg('(R)'), ep: 0.2,
      text: 'C–Br 键拉长并异裂，碳上逐渐形成正电荷，Br 带走成键电子对。这一步能垒最高，是决速步：速率 = k[RBr]（一级动力学, first-order kinetics），与亲核试剂浓度无关。',
    },
    {
      title: '碳正离子（Carbocation）', pos: P[2], bonds: { 'C-Br': 0 }, lp: { BrL4: 1 }, q: { C: '+', Br: '−' }, arrows: ['n1'], orbs: ['p', hw], notes: cfg('平面'), exceptions: CAT, ep: 0.38,
      text: '生成平面的叔碳正离子（carbocation），中心碳为 sp² 杂化，三个烷基共平面，原有的手性信息丢失。Br⁻ 仍在附近，与碳正离子构成离子对（ion pair）。',
      orb: '碳正离子的空 p 轨道（LUMO）垂直于三个取代基所在平面（灰色圆盘为节面），上下两叶都可以被进攻，这是产物外消旋化的原因。相邻 C–H、C–C σ 键与空 p 轨道超共轭（hyperconjugation）分散正电荷，所以稳定性为叔 > 仲 > 伯。水的孤对电子（HOMO）与空 p 轨道同相重叠。',
    },
    {
      title: '过渡态 2（TS2‡）', ts: true, pos: P[3], bonds: { 'C-Ow': 0.5 }, lp: { wA: 0.4 }, q: { C: 'δ+', Ow: 'δ+', Br: '−' }, arrows: ['n1'], orbs: ['p', hw], ep: 0.5,
      text: v === 'back' ? '水的孤对电子从 Br⁻ 离开方向的背面进攻空 p 轨道的一叶。' : '水从 Br⁻ 离开的同一面（正面）进攻空 p 轨道的另一叶。若 Br⁻ 仍靠近这一面，会部分挡住正面进攻。',
    },
    {
      title: '氧鎓离子（Oxonium ion）', pos: P[4], bonds: { 'C-Ow': 1 }, lp: { wA: 0 }, q: { Ow: '+', Br: '−' }, arrows: ['d1', 'd2'], notes: cfg(fin), ep: 0.64,
      text: '生成质子化的醇（氧鎓离子），氧带正电荷。另一分子水作为碱夺取 O 上的质子。',
    },
    {
      title: '过渡态 3（TS3‡，质子转移）', ts: true, pos: P[5], bonds: { 'Ow-Hw1': 0.5, 'Ox-Hw1': 0.5 }, lp: { xA: 0.4, wC: 0.4 }, q: { Ow: 'δ+', Ox: 'δ+', Br: '−' }, arrows: ['d1', 'd2'], notes: cfg(fin), ep: 0.76,
      text: 'O–H 键断裂与新 O–H 键形成同步进行，质子转移给溶剂水。',
    },
    {
      title: '产物（Products）', pos: P[6], bonds: { 'Ow-Hw1': 0, 'Ox-Hw1': 1 }, lp: { xA: 0, wC: 1 }, q: { Ox: '+', Br: '−' }, notes: cfg(fin), ep: 1,
      text:
        (v === 'back' ? '得到 (S)-3-甲基-3-己醇（构型翻转）' : '得到 (R)-3-甲基-3-己醇（构型保持）') +
        ' + H₃O⁺ + Br⁻。两面进攻的概率接近相等，产物接近外消旋（racemic）；实际常见翻转产物略多，因为离子对中的 Br⁻ 部分屏蔽了正面。',
    },
  ];
}

const rx: Reaction = {
  id: 'sn1',
  module: 'substitution',
  netCharge: 0,
  equation: '(R)-CH₃CH₂CH₂C(CH₃)(Br)CH₂CH₃ + 2 H₂O → 3-甲基-3-己醇（外消旋）+ H₃O⁺ + Br⁻',
  view: { target: [0, 0.6, 0], dir: [0.62, 0.4, 1], dist: 18 },
  atoms: [
    { id: 'C', el: 'C' },
    ...G.flatMap((g) => SUBST.atoms(g.id, g.k)),
    { id: 'Br', el: 'Br' }, { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' }, { id: 'Ox', el: 'O' }, { id: 'Hx1', el: 'H' }, { id: 'Hx2', el: 'H' },
  ],
  bonds: [
    ...G.flatMap((g) => SUBST.bonds('C', g.id, g.k)),
    { a: 'C', b: 'Br', o: 1 }, { a: 'C', b: 'Ow', o: 0 }, { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 },
    { a: 'Ox', b: 'Hx1', o: 1 }, { a: 'Ox', b: 'Hx2', o: 1 }, { a: 'Ox', b: 'Hw1', o: 0 },
  ],
  lps: [
    ...lp3('Br', 'C', [0, 1, 0]),
    { id: 'BrL4', atom: 'Br', toward: 'C', on: 0 },
    { id: 'wA', atom: 'Ow', toward: 'C' },
    { id: 'wB', atom: 'Ow', opp: ['Hw1', 'Hw2', 'C'] },
    { id: 'wC', atom: 'Ow', toward: 'Hw1', on: 0 },
    { id: 'xA', atom: 'Ox', toward: 'Hw1' },
    { id: 'xB', atom: 'Ox', opp: ['Hx1', 'Hx2', 'Hw1'] },
  ],
  orbitals: [
    { id: 'p', lobes: [{ at: 'C', dir: [1, 0, 0], len: 1.35, w: 0.8, ph: 1 }, { at: 'C', dir: [-1, 0, 0], len: 1.35, w: 0.8, ph: -1 }], nodes: [{ at: 'C', normal: [1, 0, 0], r: 1.0 }] },
    { id: 'hwB', lobes: [{ at: 'Ow', toward: 'C', len: 1.1, w: 0.6, ph: -1 }] },
    { id: 'hwF', lobes: [{ at: 'Ow', toward: 'C', len: 1.1, w: 0.6, ph: 1 }] },
  ],
  arrows: [
    { id: 'i1', from: { bond: ['C', 'Br'] }, to: { atom: 'Br' }, side: [0, 0, 1], bend: 0.55 },
    { id: 'n1', from: { lp: 'wA' }, to: { atom: 'C' }, side: [0, 0, 1] },
    { id: 'd1', from: { lp: 'xA' }, to: { atom: 'Hw1' } },
    { id: 'd2', from: { bond: ['Ow', 'Hw1'] }, to: { atom: 'Ow' }, bend: 0.4 },
  ],
  keyframes: frames('back'),
  variantFactor: 'face',
  variants: { back: frames('back'), front: frames('front') },
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.2, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.2, E: 0.88, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.38, E: 0.6, type: 'I', label: '碳正离子' },
      { id: 'TS2', x: 0.5, E: 0.66, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.64, E: 0.32, type: 'I', label: '氧鎓' },
      { id: 'TS3', x: 0.76, E: 0.4, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.14, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'face', label: '进攻面（Face of attack）', def: 0,
      options: [
        { label: '背面（翻转）', variant: 'back', text: '水从 Br⁻ 离开方向的背面进攻，得到构型翻转的 (S)-醇。' },
        { label: '正面（保持）', variant: 'front', dE: { TS2: 0.03 }, text: '水从正面进攻，得到构型保持的 (R)-醇。两种进攻经过互为对映的过渡态；若 Br⁻ 仍与碳正离子形成紧密离子对，正面略受屏蔽（图中 TS2 略升高，示意），因此产物为“外消旋 + 少量翻转过量”。' },
      ],
    },
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '3°（叔，本例）', text: '叔碳正离子有最多的超共轭稳定，SN1 快。' },
        { label: '3° 苄基/烯丙基', dE: { TS1: -0.12, I1: -0.14, TS2: -0.08 }, text: '苄基或烯丙基碳正离子还有 π 共振离域，更稳定，离解更快。' },
        { label: '2°（仲）', dE: { TS1: 0.2, I1: 0.22, TS2: 0.15 }, text: '仲碳正离子较不稳定，SN1 变慢；仲底物常处在 SN1 与 SN2 之间，取决于溶剂和亲核试剂。' },
        { label: '1°（伯）', dE: { TS1: 0.55, I1: 0.6, TS2: 0.45 }, text: '伯碳正离子极不稳定，普通伯卤代烷基本不走 SN1，而走 SN2。', jump: 'sn2' },
      ],
    },
    {
      id: 'sol', label: '溶剂（Solvent）', def: 0,
      options: [
        { label: '极性质子（H₂O、EtOH）', text: '极性质子溶剂通过氢键稳定离去的 Br⁻、通过偶极作用稳定碳正离子，强烈加速离解。' },
        { label: '极性非质子（丙酮）', dE: { TS1: 0.14, I1: 0.15 }, text: '极性非质子溶剂不能用氢键稳定 Br⁻，离解变慢。' },
        { label: '非极性（己烷）', dE: { TS1: 0.42, I1: 0.45 }, text: '非极性溶剂几乎不能稳定离子，SN1 基本不发生。' },
      ],
    },
    {
      id: 'lg', label: '离去基团（Leaving group）', def: 1,
      options: [
        { label: 'Cl', dE: { TS1: 0.07 }, text: 'Cl⁻ 离去能力比 Br⁻ 稍差。' },
        { label: 'Br', text: 'Br⁻：好的离去基团。' },
        { label: 'I', dE: { TS1: -0.05 }, text: 'I⁻：最好的卤素离去基团。' },
        { label: 'OTs', dE: { TS1: -0.1 }, text: 'TsO⁻：负电荷由共振分散，离去能力极好。' },
      ],
    },
  ],
  caveats: [
    '真实体系中常同时发生 E1 消除（生成烯烃），此处只演示取代。',
    '离子对模型：离解先形成紧密离子对、再到溶剂分隔离子对，正面进攻部分受阻，所以 SN1 产物常为部分外消旋并带少量翻转过量，比例随底物和溶剂变化。',
    '碳正离子可能发生 1,2-氢或烷基迁移（重排）。本例中迁移只会生成较不稳定的仲碳正离子，所以未画出重排。',
    '为使产物有手性中心，本例选用连有三个不同烷基的叔卤代烷。CIP 优先级 Br > 丙基 > 乙基 > 甲基；产物中 OH 占据 Br 的优先级顺位，所以几何翻转对应 R→S。',
    '醇作为底物时，HO⁻ 是很差的离去基团，需先在酸中质子化为 −OH₂⁺，以 H₂O 离去才能走 SN1。',
  ],
};
export default rx;
