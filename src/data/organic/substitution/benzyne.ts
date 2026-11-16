import type { Keyframe, NoteDef, OrbitalDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { merge, vadd, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { AR, RING, XH2, lp3 } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const { rh, Cp } = RING;
const C1 = Cp(1);
const C2 = Cp(2);
const r1 = rh(1);
const r2 = rh(2);
const ring = AR.ring([3, 4, 5, 6]);
const edge = vmul(vnorm(vadd(r1, r2)), 0.45); // outside the C1–C2 edge, in the ring plane
const N1G = (N: Vec3, H2: Vec3): Pos => merge(XH2(N, H2, ['N1', 'H1a', 'H1b']), { H2 });
const PARK2: Vec3 = [0.4, 3.9, 0.6];
const ClGone: Vec3 = [2.4, -2.0, -4.0];
// NH3 formed in the first step waits below the ring plane, clear of the NH2⁻ that later attacks C1 or C2
const N1park = vadd(vfrom(C2, r2, 3.6), [0, -3.2, 0]);
const lab: NoteDef[] = [{ id: 'lab', at: 'C1', off: [0, 0.95, 0], text: '¹⁴C' }];
const N2_ROLL = 60;
const ARYL_ANION_TEXT = '负电荷留在环内 sp² 轨道上；NH₃ 随后把质子交给它，并再生 NH₂⁻。';

/** v = 'c1' (NH2⁻ adds to the labelled carbon) or 'c2' (adds to the neighbour: cine substitution) */
function frames(v: 'c1' | 'c2'): Keyframe[] {
  const c1 = v === 'c1';
  const T = c1 ? 'C1' : 'C2';
  const O = c1 ? 'C2' : 'C1';
  const CT = c1 ? C1 : C2;
  const CO = c1 ? C2 : C1;
  const rT = c1 ? r1 : r2;
  const rO = c1 ? r2 : r1;
  const oLP = c1 ? 'c2LP' : 'c1LP';
  // roll keeps the NH2 hydrogens clear of the proton arriving on the neighbouring carbon
  const N2 = (d: number) => XH2(vfrom(CT, rT, d), CT, ['N2', 'H2a', 'H2b'], 1.01, N2_ROLL);
  const N1p = N1G(N1park, vfrom(N1park, vsub(C2, N1park), 1.01));
  const park2 = XH2(PARK2, vadd(PARK2, [0, -1, 0]), ['N2', 'H2a', 'H2b']);
  const P: Pos[] = [
    merge(ring, { Cl: vfrom(C1, r1, 1.74) }, N1G(vfrom(C2, r2, 3.3), vfrom(C2, r2, 1.08)), park2),
    merge(ring, { Cl: vfrom(C1, r1, 1.76) }, N1G(vfrom(C2, r2, 2.65), vfrom(C2, r2, 1.4)), park2),
    merge(ring, { Cl: vfrom(C1, r1, 1.8) }, N1G(vfrom(C2, r2, 3.6), vfrom(C2, r2, 2.59)), park2),
    merge(ring, { Cl: vfrom(C1, r1, 2.35) }, N1G(vfrom(C2, r2, 3.6), vfrom(C2, r2, 2.59)), park2),
    merge(ring, { Cl: ClGone }, N1p, N2(3.0)),
    merge(ring, { Cl: ClGone }, N1p, N2(2.1)),
    merge(ring, { Cl: ClGone }, N1G(vfrom(CO, rO, 3.0), vfrom(CO, rO, 1.99)), N2(1.4)),
    merge(ring, { Cl: ClGone }, N1G(vfrom(CO, rO, 2.65), vfrom(CO, rO, 1.4)), N2(1.4)),
    merge(ring, { Cl: ClGone }, N1G(vadd(vfrom(CO, rO, 3.4), [0, 1.0, 0]), vfrom(CO, rO, 1.08)), N2(1.4)),
  ];
  const TN = T + '-N2';
  const OH = O + '-H2';
  return [
    {
      title: '反应物（Reactants）', pos: P[0], lpSpec: { n2A: { toward: T }, n2B: { opp: ['H2a', 'H2b', T] } }, q: { N1: '−', N2: '−' }, arrows: ['b1', 'b2'], orbs: ['dep'], notes: lab, ep: 0,
      text: '氯苯（C1 用 ¹⁴C 标记）与强碱 NH₂⁻（液氨中的 NaNH₂/KNH₂）。氯苯没有吸电子基活化，不能走加成–消除 SNAr；强碱先夺取 Cl 邻位的 H。',
      orb: 'NH₂⁻ 的孤对电子（HOMO）与 C2–H 的 σ* 同相重叠（C 与 H 之间有节面）。Cl 的吸电子诱导效应使邻位 H 的酸性略有增强。',
    },
    {
      title: '去质子化（TS1‡）', ts: true, pos: P[1], bonds: { 'C2-H2': 0.5, 'N1-H2': 0.5 }, lp: { n1A: 0.4, c2LP: 0.4 }, q: { N1: 'δ−', C2: 'δ−', N2: '−' }, arrows: ['b1', 'b2'], orbs: ['dep'], notes: lab, ep: 0.14,
      text: 'C2–H 键断裂、N–H 键形成。',
    },
    {
      title: '芳基负离子（Aryl anion）', pos: P[2], bonds: { 'C2-H2': 0, 'N1-H2': 1 }, lp: { n1A: 0, c2LP: 1 }, q: { C2: '−', N2: '−' }, arrows: ['b3', 'b4'], orbs: ['anion'], notes: lab, ep: 0.26,
      text: 'C2 上的孤对电子位于环平面内（sp² 轨道），随后推动相邻的 C1–Cl 键断裂。',
      orb: 'C2 的孤对电子在环平面内，与芳香 π 体系正交，得不到共振稳定；它与相邻 C1–Cl 的 σ* 同在环平面内，可以把 Cl⁻ 推走。',
    },
    {
      title: '失去 Cl⁻（TS2‡，决速步）', ts: true, pos: P[3], bonds: { 'C1-Cl': 0.5, 'C1-C2': 2.5 }, lp: { c2LP: 0.5, ClL4: 0.4 }, q: { C2: 'δ−', Cl: 'δ−', N2: '−' }, arrows: ['b3', 'b4'], orbs: ['anion'], notes: lab, ep: 0.38,
      text: 'C1–Cl 键断裂，C1 与 C2 之间开始形成第三个键。对氯苯通常认为这一步决速（待核实）。',
    },
    {
      title: '苯炔（Benzyne）', pos: P[4], bonds: { 'C1-Cl': 0, 'C1-C2': 3 }, lp: { c2LP: 0, ClL4: 1 }, q: { Cl: '−', N2: '−' }, arrows: ['b5' + v, 'b6' + v], orbs: ['nu' + v], notes: lab, ep: 0.52,
      text: '苯炔（benzyne, 1,2-脱氢苯）：C1≡C2 中多出来的 π 键位于环平面内。它极其活泼，立即被第二个 NH₂⁻ 进攻。C1 和 C2 等价（除同位素标记外），NH₂⁻ 加到哪一端机会相等。',
      orb: '多出来的 π 键由 C1、C2 两个指向环外的 sp² 轨道侧面重叠形成，与芳香 π 体系（上下的 p 轨道）正交；两轨道几乎不平行，重叠差，所以这个 π 键很弱、对应的 π* 能量很低，是很好的亲核受体。图中画的是这个面内 π*（C1、C2 两叶反相，中间有节面）：NH₂⁻ 的孤对电子（HOMO）与被进攻碳上那一叶同相重叠。',
    },
    {
      title: 'NH₂⁻ 加成（TS3‡）', ts: true, pos: P[5], bonds: { [TN]: 0.5, 'C1-C2': 2.5 }, lp: { n2A: 0.4, [oLP]: 0.4 }, q: { N2: 'δ−', [O]: 'δ−', Cl: '−' }, arrows: ['b5' + v, 'b6' + v], orbs: ['nu' + v], notes: lab, ep: 0.62,
      text: c1 ? 'NH₂⁻ 加到 C1（原来连 Cl 的碳），环平面内 π 键的电子移到 C2。' : 'NH₂⁻ 加到 C2（相邻碳），环平面内 π 键的电子移到 C1。',
    },
    {
      title: '新的芳基负离子', pos: P[6], bonds: { [TN]: 1, 'C1-C2': 2 }, lp: { n2A: 0, [oLP]: 1 }, q: { [O]: '−', Cl: '−' }, arrows: ['b7' + v, 'b8'], orbs: ['an2' + v], notes: lab, ep: 0.74,
      text: `负电荷在 ${O} 上。` + ARYL_ANION_TEXT,
    },
    {
      title: '质子化（TS4‡）', ts: true, pos: P[7], bonds: { [OH]: 0.5, 'N1-H2': 0.5 }, lp: { [oLP]: 0.4, n1A: 0.4 }, q: { [O]: 'δ−', N1: 'δ−', Cl: '−' }, arrows: ['b7' + v, 'b8'], orbs: ['an2' + v], notes: lab, ep: 0.84,
      text: '质子从 NH₃ 转移到芳基负离子。',
    },
    {
      title: '产物（Products）', pos: P[8], bonds: { [OH]: 1, 'N1-H2': 0 }, lp: { [oLP]: 0, n1A: 1 }, q: { N1: '−', Cl: '−' }, orbs: ['aro'], notes: lab, ep: 1,
      text: c1 ? '得到苯胺，NH₂ 连在标记碳 C1 上（“直接”取代产物）。' : '得到苯胺，NH₂ 连在 C2 上，标记碳成为邻位（cine 取代产物）。',
      orb: AR.aroText,
    },
  ];
}
/* NH2⁻ HOMO and the in-plane benzyne π* (opposite phases on C1 and C2) */
const nu = (id: string, T: string, ph: 1 | -1): OrbitalDef => ({
  id,
  lobes: [{ at: 'N2', toward: T, len: 1.05, w: 0.6, ph }, { at: 'C1', away: 'C4', len: 0.9, w: 0.56, ph: -1 }, { at: 'C2', away: 'C5', len: 0.9, w: 0.56, ph: 1 }],
  nodes: [{ between: ['C1', 'C2'], f: 0.5, r: 0.55 }],
});

const rx: Reaction = {
  id: 'benzyne',
  module: 'substitution',
  netCharge: -2,
  equation: 'C₆H₅Cl（¹⁴C-1）+ 2 NH₂⁻ → C₆H₅NH₂ + Cl⁻ + NH₂⁻（液氨）',
  view: { target: [1.4, 0.8, 0.6], dir: [0.2, 0.75, 0.8], dist: 19 },
  atoms: [...AR.atoms([3, 4, 5, 6]), { id: 'H2', el: 'H' }, { id: 'Cl', el: 'Cl' }, { id: 'N1', el: 'N' }, { id: 'H1a', el: 'H' }, { id: 'H1b', el: 'H' }, { id: 'N2', el: 'N' }, { id: 'H2a', el: 'H' }, { id: 'H2b', el: 'H' }],
  bonds: [
    ...AR.bonds([3, 4, 5, 6]),
    { a: 'C2', b: 'H2', o: 1 }, { a: 'C1', b: 'H2', o: 0 }, { a: 'C1', b: 'Cl', o: 1 }, { a: 'N1', b: 'H1a', o: 1 }, { a: 'N1', b: 'H1b', o: 1 }, { a: 'N1', b: 'H2', o: 0 },
    { a: 'N2', b: 'H2a', o: 1 }, { a: 'N2', b: 'H2b', o: 1 }, { a: 'C1', b: 'N2', o: 0 }, { a: 'C2', b: 'N2', o: 0 },
  ],
  centers: AR.centers,
  lps: [
    { id: 'n1A', atom: 'N1', toward: 'H2' },
    { id: 'n1B', atom: 'N1', opp: ['H1a', 'H1b', 'H2'] },
    { id: 'n2A', atom: 'N2', toward: 'C1' },
    { id: 'n2B', atom: 'N2', opp: ['H2a', 'H2b', 'C1'] },
    { id: 'c1LP', atom: 'C1', away: 'C4', ang: 0, on: 0 },
    { id: 'c2LP', atom: 'C2', away: 'C5', ang: 0, on: 0 },
    ...lp3('Cl', 'C1', [0, 1, 0]),
    { id: 'ClL4', atom: 'Cl', toward: 'C1', on: 0 },
  ],
  orbitals: [
    {
      id: 'dep',
      lobes: [{ at: 'N1', toward: 'H2', len: 1.0, w: 0.55, ph: -1 }, { at: 'H2', toward: 'N1', len: 0.55, w: 0.38, ph: -1 }, { at: 'C2', toward: 'H2', len: 0.5, w: 0.36, ph: 1 }],
      nodes: [{ between: ['C2', 'H2'], f: 0.5, r: 0.5 }],
    },
    {
      id: 'anion',
      lobes: [
        { at: 'C2', away: 'C5', len: 1.1, w: 0.62, ph: 1 }, { at: 'C1', toward: 'Cl', len: 0.5, w: 0.36, ph: 1 },
        { at: 'Cl', toward: 'C1', len: 0.6, w: 0.42, ph: -1 }, { at: 'Cl', away: 'C1', len: 0.85, w: 0.52, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'Cl'], f: 0.45, r: 0.6 }],
    },
    nu('nuc1', 'C1', -1),
    nu('nuc2', 'C2', 1),
    { id: 'an2c1', lobes: [{ at: 'C2', away: 'C5', len: 1.05, w: 0.6, ph: -1 }, { at: 'H2', toward: 'C2', len: 0.55, w: 0.38, ph: -1 }] },
    { id: 'an2c2', lobes: [{ at: 'C1', away: 'C4', len: 1.05, w: 0.6, ph: -1 }, { at: 'H2', toward: 'C1', len: 0.55, w: 0.38, ph: -1 }] },
    AR.orb.aro(),
  ],
  arrows: [
    { id: 'b1', from: { lp: 'n1A' }, to: { atom: 'H2' }, side: [0, 1, 0] },
    { id: 'b2', from: { bond: ['C2', 'H2'] }, to: { atom: 'C2', off: [0, 0.45, 0] }, side: [0, 1, 0], bend: 0.4 },
    { id: 'b3', from: { lp: 'c2LP' }, to: { bond: ['C1', 'C2'], off: edge }, side: [0, 1, 0], bend: 0.4 },
    { id: 'b4', from: { bond: ['C1', 'Cl'] }, to: { atom: 'Cl' }, side: [0, 1, 0], bend: 0.5 },
    { id: 'b5c1', from: { lp: 'n2A' }, to: { atom: 'C1' }, side: [0, 1, 0] },
    { id: 'b5c2', from: { lp: 'n2A' }, to: { atom: 'C2' }, side: [0, 1, 0] },
    { id: 'b6c1', from: { bond: ['C1', 'C2'], off: edge }, to: { atom: 'C2', off: vmul(r2, 0.55) }, side: [0, 1, 0], bend: 0.35 },
    { id: 'b6c2', from: { bond: ['C1', 'C2'], off: edge }, to: { atom: 'C1', off: vmul(r1, 0.55) }, side: [0, 1, 0], bend: 0.35 },
    { id: 'b7c1', from: { lp: 'c2LP' }, to: { atom: 'H2' }, side: [0, 1, 0] },
    { id: 'b7c2', from: { lp: 'c1LP' }, to: { atom: 'H2' }, side: [0, 1, 0] },
    { id: 'b8', from: { bond: ['N1', 'H2'] }, to: { atom: 'N1' }, side: [0, 1, 0], bend: 0.4 },
  ],
  keyframes: frames('c1'),
  variantFactor: 'site',
  variants: { c1: frames('c1'), c2: frames('c2') },
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.35, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.14, E: 0.6, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.26, E: 0.5, type: 'I', label: 'Ar⁻' },
      { id: 'TS2', x: 0.38, E: 0.85, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.52, E: 0.75, type: 'I', label: '苯炔' },
      { id: 'TS3', x: 0.62, E: 0.8, type: 'TS', label: 'TS3‡' },
      { id: 'I3', x: 0.74, E: 0.4, type: 'I', label: 'Ar⁻' },
      { id: 'TS4', x: 0.84, E: 0.45, type: 'TS', label: 'TS4‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'site', label: 'NH₂⁻ 加成的位置（Site of addition）', def: 0,
      options: [
        { label: 'C1（原 Cl 所在碳）', variant: 'c1', text: '加成到 C1：NH₂ 出现在原来连 Cl 的碳上，看起来像“直接取代”。' },
        { label: 'C2（cine 取代）', variant: 'c2', text: '加成到 C2：NH₂ 出现在相邻碳上（cine 取代）。用 ¹⁴C 标记 C1 的氯苯与 KNH₂/NH₃ 反应时，两种苯胺约各占一半（J. D. Roberts 的经典实验），这是苯炔中间体的关键证据。' },
      ],
    },
    {
      id: 'lg', label: '离去基团（Leaving group）', def: 1,
      options: [
        { label: 'F', dE: { TS2: 0.12 }, text: 'F⁻ 离去最慢；去质子化可逆，F⁻ 的离去决速（F 的诱导效应同时使邻位 H 更酸）。' },
        { label: 'Cl（本例）', text: '图中把 Cl⁻ 的离去画成决速步（示意）。' },
        { label: 'Br', dE: { TS2: -0.15 }, text: 'Br⁻ 离去很快，去质子化（TS1）可能变为决速步。' },
      ],
    },
    {
      id: 'sub', label: '环上取代基（Substituent）', def: 0,
      options: [
        { label: '无（本例）', text: '苯炔对称，两端加成机会相等。' },
        { label: '间位 OCH₃', dE: { TS3: -0.03 }, text: '3-甲氧基苯炔：亲核试剂加到离 OMe 较远的炔碳上，使生成的碳负离子靠近吸电子的 O（诱导稳定），主要得到间位产物。' },
      ],
    },
  ],
  caveats: [
    '消除这一步可能是分步的（先去质子、后失去 Cl⁻，E1cB 型），也可能是协同的（E2 型）；哪一步决速与离去基团有关。图中按分步绘制，决速步的指定待核实。',
    '苯炔的寿命极短，可以被呋喃、蒽等双烯捕获（Diels–Alder 反应），这是它存在的另一类证据。',
    '图中用 ¹⁴C 标签标出 C1，仅为说明 cine 取代，不影响化学性质。',
  ],
};
export default rx;
