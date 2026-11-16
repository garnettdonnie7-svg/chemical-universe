import type { Keyframe, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, merge, vadd, vcross, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { SUBST } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
/* 2-nitrobutane: Ca carries Ha (on +x), NO2, methyl, ethyl; th = angle of the other three groups from +x */
const core = (th: number): Pos => {
  const p: Pos = { Ca: [0, 0, 0] };
  SUBST.grow(p, 'M', [0, 0, 0], SUBST.sd(th, 210), 'Me');
  SUBST.grow(p, 'E', [0, 0, 0], SUBST.sd(th, 330), 'Et');
  const u = SUBST.sd(th, 90);
  const N = vfrom([0, 0, 0], u, 1.5);
  const v = vnorm(vcross(u, X));
  p.N = N;
  p.Oa = vfrom(N, vadd(vmul(u, 0.462), vmul(v, 0.887)), 1.22);
  p.Ob = vfrom(N, vadd(vmul(u, 0.462), vmul(v, -0.887)), 1.22);
  return p;
};
const OD = (O: Vec3, dD: Vec3): Pos => ({ Ox: O, Dx: vfrom(O, dD, 0.97) });
const D2O = (O: Vec3, T: Vec3): Pos => {
  const u = vnorm(vsub(T, O));
  return { Oy: O, Dy1: vfrom(O, u, 0.97), Dy2: vfrom(O, bent(u, Y, 104.5), 0.97) };
};

/** v = 'front' (D adds on the face the H left) or 'back' (the other face) */
function frames(v: 'front' | 'back'): Keyframe[] {
  const F = v === 'front' ? 1 : -1;
  const thP = F > 0 ? 109.47 : 70.53;
  const park: Vec3 = F > 0 ? [4.6, -2.4, 1.4] : [-4.2, 1.5, 0.6];
  const HOD = (O: Vec3): Pos => ({ Ox: O, Dx: vfrom(O, vnorm([0.3, 0.9, 0.3]), 0.97), Ha: vfrom(O, vnorm([-0.6, -0.7, -0.3]), 0.97) });
  const HODpos: Vec3 = [2.4, 3.6, 2.2];
  const Oy4 = vadd(vmul(X, F * 3.4), [0, 0.6, 0]);
  const P: Pos[] = [
    merge(core(109.47), { Ha: vfrom([0, 0, 0], X, 1.09) }, OD([3.3, 0, 0], vnorm([0.33, 0.94, 0])), D2O(park, [0, 0, 0])),
    merge(core(100), { Ha: vfrom([0, 0, 0], X, 1.4) }, OD([2.65, 0, 0], vnorm([0.33, 0.94, 0])), D2O(park, [0, 0, 0])),
    merge(core(90), HOD(HODpos), D2O(vmul(X, F * 3.0), [0, 0, 0])),
    merge(core(F > 0 ? 100 : 80), HOD(HODpos), D2O(vmul(X, F * 2.65), [0, 0, 0]), { Dy1: vmul(X, F * 1.4) }),
    merge(core(thP), HOD(HODpos), { Oy: Oy4, Dy1: vmul(X, F * 1.09), Dy2: vfrom(Oy4, vnorm([F * 0.4, 0.9, 0]), 0.97) }),
  ];
  const cfg = (t: string): NoteDef[] => [{ id: 'cfg', at: 'Ca', off: [0, -2.2, 0.4], text: t }];
  const fin = F > 0 ? '(S)-2-D' : '(R)-2-D';
  return [
    {
      title: '反应物（Reactants）', pos: P[0], q: { N: '+', Ob: '−', Ox: '−' }, arrows: ['e1', 'e2', 'e3'], orbs: ['ch'], notes: cfg('(S)'), ep: 0,
      text: '(S)-2-硝基丁烷在 D₂O/OD⁻ 中。硝基使 α-H 有明显酸性。OD⁻ 夺取 α-H（决速的离解步骤）。',
      orb: 'α-C–H σ 键与 N=O 的 π*（N 与 O 之间有节面）平行，σ(C–H) 电子能流入 π*，所以 α-H 有酸性。',
    },
    {
      title: '去质子化（TS1‡，决速步）', ts: true, pos: P[1], bonds: { 'Ca-Ha': 0.5, 'Ox-Ha': 0.5, 'Ca-N': 1.5, 'N-Oa': 1.5 }, lp: { xA: 0.4, oa3: 0.4 }, q: { N: '+', Ob: '−', Ox: 'δ−', Oa: 'δ−' }, arrows: ['e1', 'e2', 'e3'], orbs: ['ch'], notes: cfg('(S)'), ep: 0.3,
      text: 'C–H 键断裂。SE1：先离解生成碳负离子，再与亲电试剂（D⁺）结合；离解决速。',
    },
    {
      title: '平面碳负离子（nitronate）', pos: P[2], bonds: { 'Ca-Ha': 0, 'Ox-Ha': 1, 'Ca-N': 2, 'N-Oa': 1 }, lp: { xA: 0, oa3: 1 }, q: { N: '+', Oa: '−', Ob: '−' }, arrows: ['e4', 'e5', 'e6'], orbs: ['nit'], notes: cfg('平面'), ep: 0.55,
      text: '碳负离子与硝基共轭，α-C 变为平面 sp²（这里画成 C=N 的 nitronate 共振式）。原来的手性信息丢失。',
      orb: 'α-C 的 p 轨道与硝基 π 体系共轭（各 p 轨道上叶同相，示意），负电荷分布到两个 O 上；p 轨道上下两叶都可以接受 D⁺，所以产物外消旋。',
    },
    {
      title: 'D⁺ 加成（TS2‡）', ts: true, pos: P[3], bonds: { 'Ca-Dy1': 0.5, 'Oy-Dy1': 0.5, 'Ca-N': 1.5, 'N-Oa': 1.5 }, lp: { oa3: 0.5, yC: 0.4 }, q: { N: '+', Ob: '−', Oa: 'δ−', Oy: 'δ−' }, arrows: ['e4', 'e5', 'e6'], orbs: ['nit'], ep: 0.75,
      text: F > 0 ? 'D₂O 从原来 H 离开的一面给出 D⁺。' : 'D₂O 从另一面给出 D⁺。',
    },
    {
      title: '产物（Products）', pos: P[4], bonds: { 'Ca-Dy1': 1, 'Oy-Dy1': 0, 'Ca-N': 1, 'N-Oa': 2 }, lp: { oa3: 0, yC: 1 }, q: { N: '+', Ob: '−', Oy: '−' }, notes: cfg(fin), ep: 1,
      text: '得到 2-氘代-2-硝基丁烷、HOD 和 OD⁻。两面加成机会相等：H/D 交换伴随外消旋化（racemization），交换速率与外消旋速率相同是 SE1 的特征。',
    },
  ];
}

const rx: Reaction = {
  id: 'se1',
  module: 'substitution',
  netCharge: -1,
  equation: '(S)-CH₃CH₂CH(NO₂)CH₃ + D₂O →（OD⁻）CH₃CH₂CD(NO₂)CH₃（外消旋）+ HOD',
  view: { target: [0.6, 0.6, 0], dir: [0.5, 0.4, 1], dist: 17 },
  atoms: [
    { id: 'Ca', el: 'C' }, { id: 'Ha', el: 'H' }, { id: 'N', el: 'N' }, { id: 'Oa', el: 'O' }, { id: 'Ob', el: 'O' },
    ...SUBST.atoms('M', 'Me'), ...SUBST.atoms('E', 'Et'),
    { id: 'Ox', el: 'O' }, { id: 'Dx', el: 'D', lab: 'D' }, { id: 'Oy', el: 'O' }, { id: 'Dy1', el: 'D', lab: 'D' }, { id: 'Dy2', el: 'D', lab: 'D' },
  ],
  bonds: [
    { a: 'Ca', b: 'Ha', o: 1 }, { a: 'Ca', b: 'N', o: 1 }, { a: 'N', b: 'Oa', o: 2 }, { a: 'N', b: 'Ob', o: 1 },
    ...SUBST.bonds('Ca', 'M', 'Me'), ...SUBST.bonds('Ca', 'E', 'Et'),
    { a: 'Ox', b: 'Dx', o: 1 }, { a: 'Ox', b: 'Ha', o: 0 }, { a: 'Oy', b: 'Dy1', o: 1 }, { a: 'Oy', b: 'Dy2', o: 1 }, { a: 'Ca', b: 'Dy1', o: 0 },
  ],
  lps: [
    { id: 'xA', atom: 'Ox', toward: 'Ha' },
    { id: 'xB', atom: 'Ox', tet: ['Dx', 'Ha'], k: 0 },
    { id: 'xC', atom: 'Ox', tet: ['Dx', 'Ha'], k: 1 },
    { id: 'yA', atom: 'Oy', tet: ['Dy1', 'Dy2'], k: 0 },
    { id: 'yB', atom: 'Oy', tet: ['Dy1', 'Dy2'], k: 1 },
    { id: 'yC', atom: 'Oy', toward: 'Dy1', on: 0 },
    { id: 'oa1', atom: 'Oa', away: 'N', ang: 60, az: 0, ref: 'Ca' },
    { id: 'oa2', atom: 'Oa', away: 'N', ang: 60, az: 180, ref: 'Ca' },
    { id: 'oa3', atom: 'Oa', away: 'N', ang: 90, az: 90, ref: 'Ca', on: 0 },
    { id: 'ob1', atom: 'Ob', away: 'N', ang: 60, az: 0, ref: 'Ca' },
    { id: 'ob2', atom: 'Ob', away: 'N', ang: 60, az: 180, ref: 'Ca' },
    { id: 'ob3', atom: 'Ob', away: 'N', ang: 90, az: 90, ref: 'Ca' },
  ],
  orbitals: [
    {
      id: 'ch',
      lobes: [
        { between: ['Ca', 'Ha'], w: 0.5, ph: 1 }, { at: 'N', dir: [1, 0, 0], len: 0.8, w: 0.5, ph: 1 }, { at: 'N', dir: [-1, 0, 0], len: 0.8, w: 0.5, ph: -1 },
        { at: 'Oa', dir: [1, 0, 0], len: 0.6, w: 0.42, ph: -1 }, { at: 'Oa', dir: [-1, 0, 0], len: 0.6, w: 0.42, ph: 1 }, { at: 'Ox', toward: 'Ha', len: 0.9, w: 0.55, ph: -1 },
      ],
      nodes: [{ between: ['N', 'Oa'], f: 0.5, r: 0.5 }],
    },
    {
      id: 'nit',
      lobes: ['Ca', 'N', 'Oa', 'Ob'].flatMap((a) => [
        { at: a, dir: [1, 0, 0] as Vec3, len: a === 'Ca' ? 1.15 : 0.65, w: a === 'Ca' ? 0.7 : 0.44, ph: 1 as const },
        { at: a, dir: [-1, 0, 0] as Vec3, len: a === 'Ca' ? 1.15 : 0.65, w: a === 'Ca' ? 0.7 : 0.44, ph: -1 as const },
      ]),
    },
  ],
  arrows: [
    { id: 'e1', from: { lp: 'xA' }, to: { atom: 'Ha' }, side: [0, 1, 0] },
    { id: 'e2', from: { bond: ['Ca', 'Ha'] }, to: { bond: ['Ca', 'N'] }, side: [0, -1, 0], bend: 0.45 },
    { id: 'e3', from: { bond: ['N', 'Oa'] }, to: { atom: 'Oa' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'e4', from: { lp: 'oa3' }, to: { bond: ['N', 'Oa'] }, bend: 0.4 },
    { id: 'e5', from: { bond: ['Ca', 'N'] }, to: { atom: 'Dy1' }, side: [0, -1, 0], bend: 0.5 },
    { id: 'e6', from: { bond: ['Oy', 'Dy1'] }, to: { atom: 'Oy' }, side: [0, 1, 0], bend: 0.4 },
  ],
  keyframes: frames('front'),
  variantFactor: 'face',
  variants: { front: frames('front'), back: frames('back') },
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.3, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.3, E: 0.75, type: 'TS', label: 'TS1‡' },
      { id: 'I', x: 0.55, E: 0.5, type: 'I', label: 'nitronate' },
      { id: 'TS2', x: 0.75, E: 0.6, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.3, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'face', label: 'D⁺ 加成的面（Face）', def: 0,
      options: [
        { label: '原 H 所在面', variant: 'front', text: 'D 从原来 H 离开的一面加上：得到构型“保持”的 (S)-2-氘代物。' },
        { label: '另一面', variant: 'back', text: 'D 从另一面加上：得到 (R)-2-氘代物。两种情况机会相等，所以产物外消旋。' },
      ],
    },
    {
      id: 'stab', label: '碳负离子的稳定化（Carbanion stabilization）', def: 0,
      options: [
        { label: '硝基（本例）', text: '硝基通过共振强烈稳定碳负离子（硝基烷 pKa ≈ 10）。' },
        { label: '酮羰基', dE: { TS1: 0.12, I: 0.12 }, text: '羰基稳定作用较弱（酮 pKa ≈ 19–20），交换较慢，但同样经平面烯醇负离子外消旋。' },
        { label: '无（简单烷烃）', dE: { TS1: 0.6, I: 0.6 }, text: '简单烷烃 C–H 酸性极弱（pKa ≈ 50），在这种条件下不能经碳负离子交换。' },
      ],
    },
    {
      id: 'sol', label: '溶剂（Solvent）', def: 0,
      options: [
        { label: 'D₂O（质子溶剂）', text: '游离的平面碳负离子被溶剂从两面捕获，外消旋。' },
        { label: '低极性非质子溶剂', dE: { TS2: -0.03 }, text: 'Cram 等的研究表明，碳负离子与质子化的碱形成离子对时，捕获可以偏向某一面，得到部分保持或部分翻转（具体结果随体系变化，待核实）。' },
      ],
    },
  ],
  caveats: [
    '存在争议：严格的 SE1 是底物单分子离解为碳负离子；本例的离解由碱 OD⁻ 协助（速率与 [OD⁻] 有关），教材中常把这类经碳负离子的 H/D 交换作为 SE1 的例子。',
    '图中把 nitronate 画成 C=N⁺(O⁻)O⁻ 一种共振式；实际负电荷分布在 C 与两个 O 上，再质子化时也可能先在 O 上发生（生成 aci-硝基），再异构化（待核实）。',
    '产物的 R/S：D 与 H 的 CIP 优先级只差在同位素上（D > H），产物标记以 D 为准。',
  ],
};
export default rx;
