import type { LpDef, LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { merge, vfrom, vmul } from '../../../engine/geom.ts';
import { ALLYL, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const A = ALLYL;
/* propene skeleton C1=C2–C3H2(Hx): L1/L3 bond lengths, m1/m3 sp3 character of C1/C3 */
function sk(L1: number, L3: number, f1: number, m1: number, m3: number) {
  const p: Pos = { C2: [0, 0, 0], H2: [0, 1.08, 0] };
  p.C1 = vmul(A.dl, L1);
  p.C3 = vmul(A.dr, L3);
  const a = A.subs(A.dl, f1, m1, A.s1);
  p.H1a = vfrom(p.C1, a.a, 1.09);
  p.H1b = vfrom(p.C1, a.b, 1.09);
  const b = A.subs(A.dr, -1, m3, A.s3);
  p.H3a = vfrom(p.C3, b.a, 1.09);
  p.H3b = vfrom(p.C3, b.b, 1.09);
  return { p, X1: a.X, X3: b.X };
}
const G0 = sk(1.34, 1.5, 1, 0, 1);
const G1 = sk(1.37, 1.45, 1, 0, 0.6);
const G2 = sk(1.39, 1.39, 1, 0, 0);
const G4 = sk(1.43, 1.37, 1, 0.45, 0);
const G5 = sk(1.5, 1.34, 1, 1, 0);
const X3 = G0.X3;
const X1 = G5.X1;
const BrYZ = (dy: number, dyz: number): Pos => {
  const Bry = vfrom(G2.p.C1, X1, dy);
  return { Bry, Brz: vfrom(Bry, X1, dyz) };
};
const P: Pos[] = [
  merge(G0.p, { Hx: vfrom(G0.p.C3, X3, 1.09), Brx: vfrom(G0.p.C3, X3, 4.0) }, BrYZ(4.2, 2.28)),
  merge(G1.p, { Hx: vfrom(G0.p.C3, X3, 1.42), Brx: vfrom(G0.p.C3, X3, 3.02) }, BrYZ(4.2, 2.28)),
  merge(G2.p, { Hx: vfrom(G0.p.C3, X3, 3.0), Brx: vfrom(G0.p.C3, X3, 4.41) }, BrYZ(3.6, 2.28)),
  merge(G2.p, { Hx: vfrom(G0.p.C3, X3, 3.0), Brx: vfrom(G0.p.C3, X3, 4.41) }, BrYZ(3.0, 2.3)),
  merge(G4.p, { Hx: vfrom(G0.p.C3, X3, 3.0), Brx: vfrom(G0.p.C3, X3, 4.41) }, BrYZ(2.45, 2.65)),
  merge(G5.p, { Hx: vfrom(G0.p.C3, X3, 3.0), Brx: vfrom(G0.p.C3, X3, 4.41) }, { Bry: vfrom(G5.p.C1, X1, 1.95), Brz: vfrom(G5.p.C1, X1, 5.4) }),
];
const L = (id: string, atom: string, from: string): LpDef[] => [0, 120, 240].map((az, i) => ({ id: id + i, atom, away: from, ang: 70.5, az, hint: [1, 0, 0] as Vec3 }));
const S = (id: string, from: string): Record<string, LpMode> => {
  const o: Record<string, LpMode> = {};
  [0, 120, 240].forEach((az, i) => (o[id + i] = { away: from, ang: 70.5, az, hint: [1, 0, 0] }));
  return o;
};

const rx: Reaction = {
  id: 'nbs',
  module: 'substitution',
  netCharge: 0,
  equation: 'CH₂=CH–CH₃ + Br₂（由 NBS 低浓度供给）→(hν 或 ROOR) CH₂=CH–CH₂Br + HBr（链增长循环）',
  view: { target: [0, 0, 0.4], dir: [0.35, 0.5, 1], dist: 17 },
  atoms: [
    ...['C1', 'C2', 'C3'].map((id) => ({ id, el: 'C' })),
    ...['H1a', 'H1b', 'H2', 'H3a', 'H3b', 'Hx'].map((id) => ({ id, el: 'H' })),
    ...['Brx', 'Bry', 'Brz'].map((id) => ({ id, el: 'Br' })),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2, ref: 'C3' }, { a: 'C2', b: 'C3', o: 1, ref: 'C1' }, { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
    { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 }, { a: 'C3', b: 'Hx', o: 1 }, { a: 'Brx', b: 'Hx', o: 0 }, { a: 'Bry', b: 'Brz', o: 1 }, { a: 'C1', b: 'Bry', o: 0 },
  ],
  centers: { allyl: ['C1', 'C2', 'C3'] },
  lps: [
    ...L('brx', 'Brx', 'Hx'), ...L('bry', 'Bry', 'Brz'), ...L('brz', 'Brz', 'Bry'),
    { id: 'brxR', atom: 'Brx', toward: 'Hx', e: 1 },
    { id: 'brzR', atom: 'Brz', toward: 'Bry', e: 1, on: 0 },
    // the allyl-radical electron at C1 (delocalised; only the start point of the fish-hook arrow, not drawn)
    { id: 'c1R', atom: 'C1', dir: [0, 0, 1], e: 1, on: 0 },
  ],
  orbitals: [
    { id: 'habs', lobes: [{ at: 'Brx', toward: 'Hx', len: 0.95, w: 0.56, ph: 1 }, { between: ['C3', 'Hx'], w: 0.5, ph: 1 }, ...pz('C1', 1, 0.8, 0.5), ...pz('C2', -1, 0.8, 0.5)] },
    {
      id: 'psi2',
      lobes: [
        { at: 'C1', dir: [0, 0, 1], len: 1.15, w: 0.7, ph: -1 }, { at: 'C1', dir: [0, 0, -1], len: 1.15, w: 0.7, ph: 1 },
        { at: 'C3', dir: [0, 0, 1], len: 1.15, w: 0.7, ph: 1 }, { at: 'C3', dir: [0, 0, -1], len: 1.15, w: 0.7, ph: -1 },
      ],
      nodes: [{ between: ['C1', 'C3'], f: 0.46, r: 1.1 }],
    },
    {
      id: 'sigBr',
      lobes: [{ at: 'Bry', toward: 'C1', len: 0.8, w: 0.5, ph: -1 }, { at: 'Bry', toward: 'Brz', len: 0.5, w: 0.36, ph: 1 }, { at: 'Brz', toward: 'Bry', len: 0.5, w: 0.36, ph: -1 }],
      nodes: [{ between: ['Bry', 'Brz'], f: 0.5, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'n1', from: { lp: 'brxR' }, to: { bond: ['Brx', 'Hx'] }, half: true, side: [1, 0, 0] },
    { id: 'n2', from: { bond: ['C3', 'Hx'] }, to: { bond: ['Brx', 'Hx'] }, half: true, side: [-1, 0, 0], bend: 0.4 },
    { id: 'n3', from: { bond: ['C3', 'Hx'] }, to: { atom: 'C3', off: [0.35, 0.25, 0] }, half: true, side: [0, 1, 0], bend: 0.35 },
    { id: 'n4', from: { lp: 'c1R' }, to: { bond: ['C1', 'Bry'] }, half: true, side: [-1, 0, 0] },
    { id: 'n5', from: { bond: ['Bry', 'Brz'] }, to: { bond: ['C1', 'Bry'] }, half: true, side: [1, 0, 0], bend: 0.4 },
    { id: 'n6', from: { bond: ['Bry', 'Brz'] }, to: { atom: 'Brz' }, half: true, side: [-1, 0, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '链增长 1：夺取烯丙位 H', pos: P[0], q: { Brx: '•' }, arrows: ['n1', 'n2', 'n3'], orbs: ['habs'], radicals: ['Brx'], ep: 0,
      text: '链已由光或过氧化物引发。Br• 夺取丙烯甲基上的烯丙位 H（allylic H）。',
      orb: '烯丙位 C–H 键与 C=C 的 π 轨道平行（图中 H 指向分子平面下方），断键时生成的自由基能立即与 π 键共轭，所以烯丙位 C–H 键特别弱。',
    },
    {
      title: '过渡态 1（TS1‡）', ts: true, pos: P[1], bonds: { 'C3-Hx': 0.5, 'Brx-Hx': 0.5, 'C2-C3': 1.25, 'C1-C2': 1.75 }, lp: { brxR: 0.4 }, q: { Brx: 'δ•', C3: 'δ•' }, arrows: ['n1', 'n2', 'n3'], orbs: ['habs'], ep: 0.25,
      text: 'H 在 C 与 Br 之间转移；对 Br• 这一步接近热中性，过渡态较晚，选择性高。',
    },
    {
      title: '烯丙基自由基（Allyl radical）', pos: P[2], bonds: { 'C3-Hx': 0, 'Brx-Hx': 1, 'C2-C3': 1.5, 'C1-C2': 1.5 }, lp: { brxR: 0 }, lpSpec: S('brx', 'Hx'), q: { C1: 'δ•', C3: 'δ•' }, orbs: ['psi2'], ep: 0.45,
      text: '烯丙基自由基被共振稳定：单电子分布在 C1 和 C3 上，两个 C–C 键等长。',
      orb: '烯丙基 π 体系的 ψ₂ 为 SOMO：系数在 C1 与 C3 上，C2 处是节点（灰色圆盘）。所以 Br 只会连到两端碳上。',
    },
    {
      title: '链增长 2：与 Br₂ 反应', pos: P[3], q: { C1: 'δ•', C3: 'δ•' }, arrows: ['n4', 'n5', 'n6'], orbs: ['psi2', 'sigBr'], ep: 0.52,
      text: '烯丙基自由基从低浓度的 Br₂ 上夺取一个 Br 原子，生成烯丙基溴和新的 Br•。',
    },
    {
      title: '过渡态 2（TS2‡）', ts: true, pos: P[4], bonds: { 'C1-Bry': 0.5, 'Bry-Brz': 0.5, 'C1-C2': 1.25, 'C2-C3': 1.75 }, lp: { brzR: 0.4 }, q: { C1: 'δ•', Brz: 'δ•' }, arrows: ['n4', 'n5', 'n6'], orbs: ['psi2', 'sigBr'], ep: 0.66,
      text: 'C–Br 键形成、Br–Br 键断裂，双键定域到 C2=C3。',
    },
    {
      title: '产物 + 新的 Br•', pos: P[5], bonds: { 'C1-Bry': 1, 'Bry-Brz': 0, 'C1-C2': 1, 'C2-C3': 2 }, lp: { brzR: 1 }, lpSpec: S('bry', 'C1'), q: { Brz: '•' }, radicals: ['Brz'], ep: 1,
      text: '得到 3-溴丙烯（烯丙基溴）和新的 Br•，链继续。生成的 HBr 与 NBS 反应：NBS + HBr → 琥珀酰亚胺 + Br₂，持续提供低浓度的 Br₂。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.55, type: 'R', label: 'Br• + 烯烃' },
      { id: 'TS1', x: 0.25, E: 0.68, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.45, E: 0.5, type: 'I', label: '烯丙基•' },
      { id: 'TS2', x: 0.66, E: 0.56, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.3, type: 'P', label: '产物 + Br•' },
    ],
  },
  factors: [
    {
      id: 'src', label: '溴源（Bromine source）', def: 0,
      options: [
        { label: 'NBS（本例）', text: 'NBS 与链反应中生成的 HBr 反应，持续释放极低浓度的 Br₂，使自由基取代占优。' },
        { label: '高浓度 Br₂', dE: { TS2: -0.04 }, text: 'Br₂ 浓度高时，Br₂ 对 C=C 的离子型加成（生成 1,2-二溴代物）成为主要竞争反应；图中的自由基取代路径本身变化不大。' },
      ],
    },
    {
      id: 'h', label: '被夺取的 H（Type of H）', def: 0,
      options: [
        { label: '烯丙位 H（本例）', text: '烯丙位 C–H 弱，生成共振稳定的烯丙基自由基。' },
        { label: '苄位 H', dE: { TS1: -0.06, I1: -0.08 }, text: '苄位 C–H 同样很弱（苄基自由基与苯环共轭），NBS 也能高选择性地溴化苄位。' },
        { label: '普通仲 H', dE: { TS1: 0.15, I1: 0.18 }, text: '普通 C–H 键强得多，Br• 夺氢太慢，所以 NBS 条件下烷基位置基本不反应。', jump: 'radical-halogenation' },
      ],
    },
    {
      id: 'sub', label: '底物对称性（Substrate）', def: 0,
      options: [
        { label: '丙烯（本例）', text: '烯丙基自由基两端等价，只得到一种产物。环己烯同理，得到 3-溴环己烯。' },
        { label: '1-丁烯', dE: { P: 0.02 }, text: '不对称的烯丙基自由基两端都可被溴化，得到 3-溴-1-丁烯与 1-溴-2-丁烯的混合物（烯丙位重排）。' },
      ],
    },
  ],
  caveats: [
    '存在争议：主流（Goldfinger）机理认为真正的溴化试剂是 NBS 产生的低浓度 Br₂；早期曾提出琥珀酰亚胺自由基直接夺氢（Bloomfield 机理）。争议主要在特殊条件下。',
    '本动画只画链增长两步；引发（光照或过氧化物 / AIBN）与终止未画出。为减少原子数，用丙烯代替经典底物环己烯，烯丙位溴代的机理相同。',
    '经典溶剂为 CCl₄，现多改用其他溶剂。',
  ],
};
export default rx;
