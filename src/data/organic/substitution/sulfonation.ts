import type { LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, lerp, merge, vadd, vfrom, vlerp, vmul, vnorm } from '../../../engine/geom.ts';
import { AR, BISULF, RING } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const { dUp, dDn } = RING;
const C1 = AR.C1;
const ring = AR.ring([2, 3, 4, 5, 6]);
/* SO3 with S at position S, a = direction from S toward C1's side (where its 4th bond forms);
   m = 0 planar, 1 tetrahedral (O bent away from a) */
const so3 = (S: Vec3, a: Vec3, m: number): Pos => {
  const [U, V, W] = basis(a, [1, -1, 0]);
  const s8 = Math.sqrt(8 / 9);
  const o: Pos = { S };
  ['O1', 'O2', 'O3'].forEach((id, k) => {
    const g = 120 * k * D2R;
    const sl = vadd(vmul(V, Math.cos(g)), vmul(W, Math.sin(g)));
    o[id] = vfrom(S, vlerp(sl, vadd(vmul(U, 1 / 3), vmul(sl, s8)), m), lerp(1.42, 1.45, m));
  });
  return o;
};
const at = (d: Vec3, dist: number, m: number) => {
  const a = vnorm(d);
  return so3(vfrom(C1, a, dist), a, m);
};
const [H1a, H1t, H1c] = AR.H1;
const Ob6 = vfrom(C1, dDn, 5.4);
const aB = vmul(dDn, -1);
const B = BISULF.at;
const P: Pos[] = [
  merge(ring, { H1: H1a }, at([0.12, 1, 0], 4.4, 0), B(vfrom(H1a, dDn, 4.6))),
  merge(ring, { H1: H1a }, at([0.12, 1, 0], 3.0, 0), B(vfrom(H1a, dDn, 4.2))),
  merge(ring, { H1: H1t }, at([0.42, 0.91, 0], 2.2, 0.45), B(vfrom(H1t, dDn, 3.4))),
  merge(ring, { H1: H1c }, at(dUp, 1.8, 1), B(vfrom(H1c, dDn, 3.0))),
  merge(ring, { H1: H1c }, at(dUp, 1.8, 1), B(vfrom(H1c, dDn, 2.25))),
  merge(ring, { H1: vfrom(C1, dDn, 1.4) }, at([0.8, 0.6, 0], 1.79, 1), B(vfrom(C1, dDn, 2.65))),
  merge(ring, { H1: vfrom(Ob6, aB, 0.97) }, at([1, 0, 0], 1.77, 1), B(Ob6)),
];
const lpO = (O: string): LpDef[] => [
  { id: O + 'a', atom: O, away: 'S', ang: 60, az: 0, ref: 'C1' },
  { id: O + 'b', atom: O, away: 'S', ang: 60, az: 180, ref: 'C1' },
];
const qW = { ...AR.qW, O1: '−', Ob: '−' };

const rx: Reaction = {
  id: 'sulfonation',
  module: 'substitution',
  netCharge: -1,
  equation: 'C₆H₆ + SO₃ + HSO₄⁻ ⇌ C₆H₅SO₃⁻ + H₂SO₄（发烟硫酸中；C₆H₅SO₃⁻ 再质子化为 C₆H₅SO₃H）',
  view: { target: [1.6, -0.1, 0], dir: [0.2, 0.4, 1], dist: 20 },
  atoms: [...AR.atoms([1, 2, 3, 4, 5, 6]), { id: 'S', el: 'S' }, { id: 'O1', el: 'O' }, { id: 'O2', el: 'O' }, { id: 'O3', el: 'O' }, ...BISULF.atoms],
  bonds: [...AR.bonds([1, 2, 3, 4, 5, 6]), { a: 'C1', b: 'S', o: 0 }, { a: 'S', b: 'O1', o: 2 }, { a: 'S', b: 'O2', o: 2 }, { a: 'S', b: 'O3', o: 2 }, ...BISULF.bonds],
  centers: AR.centers,
  lps: [...lpO('O1'), { id: 'O1c', atom: 'O1', away: 'S', ang: 90, az: 90, ref: 'C1', on: 0 }, ...lpO('O2'), ...lpO('O3'), ...BISULF.lps],
  orbitals: [
    AR.orb.homo(),
    {
      id: 'lumoS',
      lobes: [
        { at: 'S', toward: 'C1', len: 1.15, w: 0.72, ph: 1 }, { at: 'S', away: 'C1', len: 1.15, w: 0.72, ph: -1 },
        ...['O1', 'O2', 'O3'].flatMap((o) => [
          { at: o, par: ['S', 'C1'] as [string, string], len: 0.6, w: 0.44, ph: -1 as const },
          { at: o, par: ['C1', 'S'] as [string, string], len: 0.6, w: 0.44, ph: 1 as const },
        ]),
      ],
    },
    AR.orb.wh(), AR.orb.ch('H1'), AR.orb.aro(),
  ],
  arrows: [
    { id: 's1', from: { bond: ['C1', 'C2'], off: [0, 0.38, 0] }, to: { atom: 'S' }, side: [0.3, 0, 1] },
    { id: 's2', from: { bond: ['S', 'O1'] }, to: { atom: 'O1' }, side: [0, 0, 1], bend: 0.45 },
    { id: 's3', from: { lp: 'obN' }, to: { atom: 'H1' }, side: [1, 0, 0] },
    { id: 's4', from: { bond: ['C1', 'H1'] }, to: { bond: ['C1', 'C2'], off: [0, -0.25, 0] }, side: [0.4, -0.5, 0.8], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], q: { Ob: '−' }, ep: 0,
      text: '发烟硫酸（含 SO₃ 的浓硫酸）中，亲电试剂写作中性 SO₃：硫连着三个强吸电子的氧，带很大的部分正电荷。HSO₄⁻ 随后充当碱。',
    },
    {
      title: 'π 电子进攻（π attack）', pos: P[1], q: { Ob: '−' }, arrows: ['s1', 's2'], orbs: ['homo', 'lumoS'], ep: 0.13,
      text: 'C1=C2 的 π 电子对进攻 S；一个 S=O 的 π 电子对移到 O 上。',
      orb: 'SO₃ 是平面分子，它的 LUMO 主要是 S 上垂直于分子平面的 p 轨道（与 O 的 p 轨道反相）。芳环 HOMO 在 C1 上的一叶与 S 朝向苯环的一叶同相重叠，所以 SO₃ 以“面”对准苯环接近。',
    },
    {
      title: '过渡态 1（TS1‡）', ts: true, pos: P[2], bonds: { 'C1-S': 0.5, 'C1-C2': 1.5, 'S-O1': 1.5 }, lp: { O1c: 0.5 }, q: { '@ring': 'δ+', O1: 'δ−', Ob: '−' }, arrows: ['s1', 's2'], orbs: ['homo', 'lumoS'], ep: 0.27,
      text: 'C–S 键部分形成，芳香性开始丧失，S 由平面三角形变为四面体。',
    },
    {
      title: 'σ 络合物（两性离子, zwitterion）', pos: P[3], bonds: { 'C1-S': 1, 'S-O1': 1, ...AR.wh }, lp: { O1c: 1 }, q: qW, orbs: ['wh'], ep: 0.5,
      text: 'C1 连 H 和 SO₃⁻；环带正电荷、磺酸根带负电荷。这一步可逆：σ 络合物也可以失去 SO₃ 回到苯。',
      orb: AR.whText,
    },
    {
      title: '去质子化（Deprotonation）', pos: P[4], q: qW, arrows: ['s3', 's4'], orbs: ['ch'], ep: 0.57,
      text: 'HSO₄⁻ 的氧孤对电子夺取 C1 上的 H；C1–H 键的电子对流回环中。',
      orb: AR.chText,
    },
    {
      title: '过渡态 2（TS2‡）', ts: true, pos: P[5], bonds: { 'C1-H1': 0.5, 'Ob-H1': 0.5, 'C1-C2': 1.5 }, lp: { obN: 0.4 }, q: { '@pd': 'δ+', O1: '−', Ob: 'δ−' }, arrows: ['s3', 's4'], orbs: ['ch'], ep: 0.7,
      text: 'C–H 断裂与 O–H 形成同步。磺化中 TS2 与 TS1 高度接近（示意），因此 σ 络合物回到原料与向前去质子化存在竞争。',
    },
    {
      title: '产物（Products）', pos: P[6], bonds: { 'C1-H1': 0, 'Ob-H1': 1, ...AR.kek }, lp: { obN: 0 }, q: { O1: '−' }, orbs: ['aro'], ep: 1,
      text: '得到苯磺酸根与 H₂SO₄；在强酸中苯磺酸根被质子化为苯磺酸（PhSO₃H），这一快速酸碱平衡未画出。',
      orb: AR.aroText,
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.35, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.27, E: 0.78, type: 'TS', label: 'TS1‡' },
      { id: 'I', x: 0.5, E: 0.6, type: 'I', label: 'σ 络合物' },
      { id: 'TS2', x: 0.7, E: 0.72, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.25, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'cond', label: '条件（Conditions）', def: 0,
      options: [
        { label: '发烟硫酸（正向）', text: '发烟硫酸提供高浓度 SO₃、含水少，平衡偏向磺化产物。' },
        { label: '稀硫酸、加热（逆向）', dE: { P: 0.5 }, text: '在稀酸中加热，H₃O⁺ 使 ipso 碳质子化，经同一个 σ 络合物失去 SO₃（被水捕获为 H₂SO₄），即脱磺化（desulfonation）。磺酸基因此可作为可移除的占位基团（blocking group）。' },
      ],
    },
    {
      id: 'iso', label: '被取代的氢（Isotope）', def: 0,
      options: [
        { label: 'C–H', text: 'C–H：TS2 略低于 TS1，σ 络合物的形成决速。' },
        { label: 'C–D', dE: { TS2: 0.1 }, text: 'C–D：零点能差使 TS2 升高并可能超过 TS1，去质子化变为部分决速，此时可观察到一级动力学同位素效应。磺化中同位素效应的大小随条件变化（待核实）。' },
      ],
    },
    {
      id: 'sub', label: '芳环（Arene）', def: 0,
      options: [
        { label: '苯（本例）', text: '基准。' },
        { label: '甲苯', dE: { TS1: -0.08, I: -0.08 }, text: '甲基活化芳环、邻对位定位；SO₃ 体积大，对位产物为主。' },
        { label: '硝基苯', dE: { TS1: 0.25, I: 0.25 }, text: '强钝化，需要加热的发烟硫酸，主要得到间位产物。' },
      ],
    },
  ],
  caveats: [
    '真正的亲电试剂存在争议：发烟硫酸中常写作 SO₃，也有写作 HSO₃⁺ 或 H₃SO₄⁺ 的；本动画采用中性 SO₃。',
    '可逆性的经典例子：萘低温磺化主要得到 1-萘磺酸（动力学产物），高温得到 2-萘磺酸（热力学产物）。',
    '同位素效应的数值与条件有关，图中 TS2 的升高只是示意（待核实）。',
  ],
};
export default rx;
