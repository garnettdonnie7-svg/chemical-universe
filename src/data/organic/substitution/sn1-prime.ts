import type { Keyframe, Reaction, Vec3 } from '../../../engine/types.ts';
import { lerp, merge, tet3, vadd, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { ALLYL, lp3 } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const A = ALLYL;
const G0 = A.build({ L1: 1.34, L3: 1.5, f1: 1, m1: 0, f3: -1, m3: 1 });
const G1 = A.build({ L1: 1.36, L3: 1.45, f1: 1, m1: 0, f3: -1, m3: 0.5 });
const G2 = A.build({ L1: 1.39, L3: 1.39, f1: 1, m1: 0, f3: 1, m3: 0 });
const X3d = G0.X3;
/* departing Cl⁻ drifts away from C3 and sideways */
const ClAt = (d: number) => vfrom(G0.p.C3, vadd(X3d, vmul([0.6, -0.8, 0], Math.min(1, (d - 1.79) / 2.5))), d);
const ALLYL_CAT = { C1: 'carbocation' as const, C3: 'carbocation' as const };

/** v = 'c1' (water attacks the γ carbon: allylic transposition) or 'c3' (attack at the α carbon) */
function frames(v: 'c1' | 'c3'): Keyframe[] {
  const c1 = v === 'c1';
  const T = c1 ? 'C1' : 'C3';
  const gT = (m: number) =>
    c1
      ? A.build({ L1: lerp(1.39, 1.5, m), L3: lerp(1.39, 1.34, m), f1: 1, m1: m, f3: 1, m3: 0 })
      : A.build({ L1: lerp(1.39, 1.34, m), L3: lerp(1.39, 1.5, m), f1: 1, m1: 0, f3: 1, m3: m });
  const G3 = gT(0.4);
  const G4 = gT(1);
  const Xt = c1 ? G4.X1 : G4.X3;
  const Tp = (g: { p: Pos }) => g.p[T];
  const OwP = vfrom(Tp(G4), Xt, 1.5);
  // which of the oxonium's three free tetrahedral directions carries the transferred proton (Hw1);
  // chosen per branch so the second water stays off the default line of sight
  const kH = c1 ? 0 : 1;
  const water = (O: Vec3, Tpos: Vec3): Pos => {
    const t = tet3(vnorm(vsub(O, Tpos)), [0, 1, 0], 0);
    return { Ow: O, Hw1: vfrom(O, t[kH], 0.97), Hw2: vfrom(O, t[(kH + 1) % 3], 0.97) };
  };
  const t0 = tet3(Xt, [0, 1, 0], 0)[kH];
  const tx = tet3(t0, [0, 0, 1], 0);
  const W2 = (O: Vec3): Pos => ({ Ox: O, Hx1: vfrom(O, tx[0], 0.97), Hx2: vfrom(O, tx[1], 0.97) });
  const park = W2(vfrom(OwP, t0, 4.6));
  const P: Pos[] = [
    merge(G0.p, { Cl: ClAt(1.79) }, water(vfrom(Tp(G2), Xt, 5.0), Tp(G2)), park),
    merge(G1.p, { Cl: ClAt(2.4) }, water(vfrom(Tp(G2), Xt, 4.2), Tp(G2)), park),
    merge(G2.p, { Cl: ClAt(3.6) }, water(vfrom(Tp(G2), Xt, 3.1), Tp(G2)), park),
    merge(G3.p, { Cl: ClAt(4.2) }, water(vfrom(Tp(G3), Xt, 2.1), Tp(G3)), park),
    merge(G4.p, { Cl: ClAt(4.8) }, water(OwP, Tp(G4)), W2(vfrom(OwP, t0, 2.72))),
    merge(G4.p, { Cl: ClAt(4.8) }, water(OwP, Tp(G4)), W2(vfrom(OwP, t0, 2.45)), { Hw1: vfrom(OwP, t0, 1.25) }),
    merge(G4.p, { Cl: ClAt(5.0) }, water(OwP, Tp(G4)), W2(vfrom(OwP, t0, 3.9)), { Hw1: vfrom(OwP, t0, 2.93) }),
  ];
  const bT: Record<string, number> = c1 ? { 'C1-Ow': 0.5, 'C1-C2': 1.25, 'C2-C3': 1.75 } : { 'C3-Ow': 0.5, 'C1-C2': 1.75, 'C2-C3': 1.25 };
  const bI: Record<string, number> = c1 ? { 'C1-Ow': 1, 'C1-C2': 1, 'C2-C3': 2 } : { 'C3-Ow': 1, 'C1-C2': 2, 'C2-C3': 1 };
  const nA = c1 ? 'n1a' : 'n1c';
  const hw = c1 ? 'hw1' : 'hw3';
  return [
    {
      title: '反应物（Reactants）', pos: P[0], lpSpec: { wA: { toward: T }, wB: { opp: ['Hw1', 'Hw2', T] } }, arrows: ['i1'], ep: 0,
      text: '3-氯-1-丁烯在含水溶剂中。C–Cl 键与 C=C 相邻，离解后得到共振稳定的烯丙基正离子。',
    },
    {
      title: '过渡态 1（TS1‡，决速步）', ts: true, pos: P[1], bonds: { 'C3-Cl': 0.5 }, lp: { ClL4: 0.4 }, q: { C3: 'δ+', Cl: 'δ−' }, arrows: ['i1'], ep: 0.2,
      text: 'C–Cl 键异裂，C3 逐渐变为平面，正在形成的空 p 轨道立即与 C1=C2 的 π 键共轭。这一步是决速步，速率 = k[RCl]。',
    },
    {
      title: '烯丙基正离子（Allyl cation）', pos: P[2], bonds: { 'C3-Cl': 0, 'C1-C2': 1.5, 'C2-C3': 1.5 }, lp: { ClL4: 1 }, q: { '@allyl': '+', C1: 'δ+', C3: 'δ+', Cl: '−' }, orbs: ['psi2', hw], arrows: [nA], exceptions: ALLYL_CAT, ep: 0.38,
      text: '两个共振式 CH₂=CH–C⁺HCH₃ ↔ ⁺CH₂–CH=CHCH₃：正电荷分布在 C1 和 C3 上，C1–C2、C2–C3 键级介于单双键之间（图中实线 + 虚线）。',
      orb: '烯丙基 π 体系的 ψ₂（非键轨道）此时是空的 LUMO：系数集中在 C1 与 C3，C2 处恰好是节点（灰色圆盘为节面）。所以亲核试剂只进攻 C1 或 C3，不进攻 C2。水的 HOMO 与所进攻碳上那一叶同相重叠。',
    },
    {
      title: '过渡态 2（TS2‡）', ts: true, pos: P[3], bonds: bT, lp: { wA: 0.4 }, q: { '@allyl': 'δ+', Ow: 'δ+', Cl: '−' }, orbs: ['psi2', hw], arrows: [nA], ep: 0.5,
      text: c1 ? '水的孤对电子进攻 C1（γ 位），π 电子定域到 C2=C3。' : '水的孤对电子进攻 C3（α 位），π 电子定域到 C1=C2。',
    },
    {
      title: '氧鎓离子（Oxonium ion）', pos: P[4], bonds: bI, lp: { wA: 0 }, q: { Ow: '+', Cl: '−' }, arrows: ['d1', 'd2'], ep: 0.64,
      text: '生成质子化的醇；另一分子水作为碱夺取 O 上的质子。',
    },
    {
      title: '过渡态 3（TS3‡，质子转移）', ts: true, pos: P[5], bonds: { 'Ow-Hw1': 0.5, 'Ox-Hw1': 0.5 }, lp: { xA: 0.4, wC: 0.4 }, q: { Ow: 'δ+', Ox: 'δ+', Cl: '−' }, arrows: ['d1', 'd2'], ep: 0.76,
      text: '质子转移给溶剂水。',
    },
    {
      title: '产物（Products）', pos: P[6], bonds: { 'Ow-Hw1': 0, 'Ox-Hw1': 1 }, lp: { xA: 0, wC: 1 }, q: { Ox: '+', Cl: '−' }, ep: 1,
      text: c1 ? '得到 (E)-2-丁烯-1-醇（烯丙基重排产物）+ H₃O⁺ + Cl⁻。' : '得到 3-丁烯-2-醇（未重排；C3 为平面碳，产物外消旋）+ H₃O⁺ + Cl⁻。',
    },
  ];
}

const rx: Reaction = {
  id: 'sn1-prime',
  module: 'substitution',
  netCharge: 0,
  equation: 'CH₂=CHCHClCH₃ + 2 H₂O → CH₃CH=CHCH₂OH 与 CH₂=CHCH(OH)CH₃ + H₃O⁺ + Cl⁻',
  view: { target: [0, -0.3, 0.6], dir: [0.45, 0.8, 0.75], dist: 17 },
  atoms: [...A.atoms, { id: 'Cl', el: 'Cl' }, { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' }, { id: 'Ox', el: 'O' }, { id: 'Hx1', el: 'H' }, { id: 'Hx2', el: 'H' }],
  bonds: [
    ...A.bonds(2, 1),
    { a: 'C3', b: 'Cl', o: 1 }, { a: 'C1', b: 'Ow', o: 0 }, { a: 'C3', b: 'Ow', o: 0 }, { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 },
    { a: 'Ox', b: 'Hx1', o: 1 }, { a: 'Ox', b: 'Hx2', o: 1 }, { a: 'Ox', b: 'Hw1', o: 0 },
  ],
  centers: { allyl: ['C1', 'C2', 'C3'] },
  lps: [
    ...lp3('Cl', 'C3', [1, 0, 0]),
    { id: 'ClL4', atom: 'Cl', toward: 'C3', on: 0 },
    { id: 'wA', atom: 'Ow', toward: 'C1' },
    { id: 'wB', atom: 'Ow', opp: ['Hw1', 'Hw2', 'C1'] },
    { id: 'wC', atom: 'Ow', toward: 'Hw1', on: 0 },
    { id: 'xA', atom: 'Ox', toward: 'Hw1' },
    { id: 'xB', atom: 'Ox', opp: ['Hx1', 'Hx2', 'Hw1'] },
  ],
  orbitals: [
    {
      id: 'psi2',
      lobes: [
        { at: 'C1', dir: [0, 0, 1], len: 1.15, w: 0.7, ph: -1 }, { at: 'C1', dir: [0, 0, -1], len: 1.15, w: 0.7, ph: 1 },
        { at: 'C3', dir: [0, 0, 1], len: 1.15, w: 0.7, ph: 1 }, { at: 'C3', dir: [0, 0, -1], len: 1.15, w: 0.7, ph: -1 },
      ],
      nodes: [{ between: ['C1', 'C3'], f: 0.46, r: 1.1 }],
    },
    { id: 'hw1', lobes: [{ at: 'Ow', toward: 'C1', len: 1.1, w: 0.6, ph: -1 }] },
    { id: 'hw3', lobes: [{ at: 'Ow', toward: 'C3', len: 1.1, w: 0.6, ph: 1 }] },
  ],
  arrows: [
    { id: 'i1', from: { bond: ['C3', 'Cl'] }, to: { atom: 'Cl' }, side: [1, 0, 0], bend: 0.5 },
    { id: 'n1a', from: { lp: 'wA' }, to: { atom: 'C1' }, side: [-1, 0, 0] },
    { id: 'n1c', from: { lp: 'wA' }, to: { atom: 'C3' }, side: [1, 0, 0] },
    { id: 'd1', from: { lp: 'xA' }, to: { atom: 'Hw1' } },
    { id: 'd2', from: { bond: ['Ow', 'Hw1'] }, to: { atom: 'Ow' }, bend: 0.4 },
  ],
  keyframes: frames('c1'),
  variantFactor: 'site',
  variants: { c1: frames('c1'), c3: frames('c3') },
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.25, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.2, E: 0.85, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.38, E: 0.55, type: 'I', label: '烯丙基正离子' },
      { id: 'TS2', x: 0.5, E: 0.6, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.64, E: 0.3, type: 'I', label: '氧鎓' },
      { id: 'TS3', x: 0.76, E: 0.37, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'site', label: '水进攻的位置（Site of attack）', def: 0,
      options: [
        { label: 'C1（γ，重排产物）', variant: 'c1', text: '进攻 C1：双键移到 C2=C3，得到 (E)-2-丁烯-1-醇（烯丙基重排, SN1′）。产物为二取代烯烃，热力学上更稳定。' },
        { label: 'C3（α，未重排）', variant: 'c3', dE: { TS2: -0.02, I2: 0.04, TS3: 0.04, P: 0.06 }, text: '进攻 C3：得到 3-丁烯-2-醇（未重排，相当于 SN1）。C3 为仲碳、分到的正电荷较多，进攻可能略快（示意，待核实）；产物为单取代烯烃，热力学上较不稳定。' },
      ],
    },
    {
      id: 'sub', label: '起始底物（Substrate）', def: 0,
      options: [
        { label: '3-氯-1-丁烯（本例）', text: '仲烯丙基氯离解生成烯丙基正离子。' },
        { label: '1-氯-2-丁烯（巴豆基氯）', dE: { R: -0.05, TS1: 0.04 }, text: '伯烯丙基氯（双键在内部，更稳定）离解稍慢，但生成的是同一个烯丙基正离子，所以两种底物给出组成相近的产物混合物（离子对效应可能造成少量差别）。' },
      ],
    },
    {
      id: 'sol', label: '溶剂（Solvent）', def: 0,
      options: [
        { label: 'H₂O / EtOH（极性质子）', text: '极性质子溶剂稳定离子，有利于离解。' },
        { label: '丙酮（极性非质子）', dE: { TS1: 0.14, I1: 0.14 }, text: '离解变慢；若体系中有好的亲核试剂，反应可能转为协同的 SN2/SN2′。', jump: 'sn2-prime' },
      ],
    },
  ],
  caveats: [
    'C1 与 C3 进攻的产物比例取决于溶剂、温度和反应时间：可逆条件下趋向热力学更稳定的内烯烃。哪个位置在动力学上更快，教材中的说法并不完全一致（待核实），图中能量差只作定性示意。',
    '离解先生成离子对，Cl⁻ 可能在 C1 端重新结合，生成重排的烯丙基氯（内返, internal return）。',
    'E1 消除生成 1,3-丁二烯是竞争反应，此处未画出。',
  ],
};
export default rx;
