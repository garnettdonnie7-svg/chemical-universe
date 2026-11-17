import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, fill2, tet3, vadd, vfrom, vlerp, vnorm, vsub } from '../../../engine/geom.ts';
import { CYHEX_ATOMS, cyclohexene, cyhexBonds } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const X: Vec3 = [1, 0, 0];
/**
 * N,N-dimethylcyclohexylamine N-oxide. The cyclohexene builder run backwards: m = 1 is the cyclohexane with the
 * N-oxide on C1 and the syn β-H (Hx) on C2 on the same (+y) face; m = 0 is cyclohexene.
 */
function frame(m: number, dN: number, dH: number, dOH: number, away = 0): Pos {
  const r = cyclohexene(1.34 + 0.19 * m, m, 1, m, 1);
  const p: Pos = { ...r.p };
  const N = vadd(vfrom(p.C1, r.g.aX, dN), [-0.4 * away, 0.8 * away, 0]);
  const Hx = vfrom(p.C2, r.g.bX, dH);
  /* O on N, leaning toward C2 so that it can reach Hx through a five-membered ring */
  const back = vnorm(vsub(p.C1, vfrom(p.C1, r.g.aX, dN)));
  const dO = bent(back, X, 118);
  const O = away ? vfrom(N, dO, 1.42) : vadd(Hx, vmul(vnorm(vsub(vfrom(N, dO, 1.38), Hx)), dOH));
  const [ma, mb] = fill2(N, p.C1, O);
  p.N = N;
  p.O = O;
  p.Hx = away ? vfrom(O, vnorm([0.4, 0.9, 0.1]), 0.97) : Hx;
  (['Ma', 'Mb'] as const).forEach((M, i) => {
    const d = i ? mb : ma;
    p[M] = vfrom(N, d, 1.48);
    tet3(d, Y, 90).forEach((h, j) => (p['H' + M + (j + 1)] = vfrom(p[M], h, 1.09)));
  });
  return p;
}
function vmul(v: Vec3, s: number): Vec3 {
  return [v[0] * s, v[1] * s, v[2] * s];
}
const F: Pos[] = [frame(1, 1.5, 1.09, 2.1), frame(0.5, 1.95, 1.35, 1.25), frame(0, 3.2, 1.09, 0.97, 1)];
void vlerp;

const rx: Reaction = {
  id: 'cope-elimination',
  module: 'elimination',
  netCharge: 0,
  equation: 'C₆H₁₁–N⁺(CH₃)₂–O⁻ —约 120 °C→ 环己烯 + (CH₃)₂N–OH',
  view: { target: [-0.6, 1.0, -0.8], dir: [0.35, 0.3, 1], dist: 16 },
  atoms: [...CYHEX_ATOMS, { id: 'N', el: 'N' }, { id: 'O', el: 'O' }, { id: 'Hx', el: 'H' }, { id: 'Ma', el: 'C' }, { id: 'Mb', el: 'C' }, ...['Ma', 'Mb'].flatMap((M) => [1, 2, 3].map((j) => ({ id: 'H' + M + j, el: 'H' })))],
  bonds: [
    ...cyhexBonds(1), { a: 'C1', b: 'N', o: 1 }, { a: 'N', b: 'O', o: 1 }, { a: 'N', b: 'Ma', o: 1 }, { a: 'N', b: 'Mb', o: 1 }, { a: 'C2', b: 'Hx', o: 1 }, { a: 'O', b: 'Hx', o: 0 },
    ...['Ma', 'Mb'].flatMap((M) => [1, 2, 3].map((j) => ({ a: M, b: 'H' + M + j, o: 1 }))),
  ],
  lps: [
    { id: 'oA', atom: 'O', toward: 'Hx' }, { id: 'oB', atom: 'O', tet: ['N', 'Hx'], k: 0 }, { id: 'oC', atom: 'O', tet: ['N', 'Hx'], k: 1 },
    { id: 'nL', atom: 'N', toward: 'C1', on: 0 },
  ],
  orbitals: [
    {
      id: 'ei',
      lobes: [{ at: 'O', toward: 'Hx', len: 0.8, w: 0.5, ph: 1 }, { between: ['C2', 'Hx'], w: 0.45, ph: 1 }, { at: 'C1', away: 'N', len: 0.7, w: 0.45, ph: 1 }, { at: 'N', away: 'C1', len: 0.55, w: 0.38, ph: -1 }],
      nodes: [{ between: ['C1', 'N'], f: 0.45, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'oA' }, to: { atom: 'Hx' }, side: [0, 1, 0] },
    { id: 'a2', from: { bond: ['C2', 'Hx'] }, to: { bond: ['C1', 'C2'] }, side: [0, 0, 1], bend: 0.5 },
    { id: 'a3', from: { bond: ['C1', 'N'] }, to: { atom: 'N' }, side: [-1, 0, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '叔胺氧化物（Amine N-oxide）', pos: F[0], q: { N: '+', O: '−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['ei'], ep: 0,
      text: '叔胺用 H₂O₂ 或 m-CPBA 氧化得到 N-氧化物（图中从它开始）。带负电的 O 正好能够到同一面（顺式）的 β-H。',
      orb: 'O⁻ 的孤对电子、C2–H σ 键、C1–N σ* 在一个五元环状排列中依次重叠：协同的分子内（Ei）消除，不需要外加碱。',
    },
    {
      title: '五元环过渡态（Ei TS‡）', ts: true, pos: F[1], bonds: { 'O-Hx': 0.5, 'C2-Hx': 0.5, 'C1-C2': 1.5, 'C1-N': 0.5 }, lp: { oA: 0.5, nL: 0.5 }, q: { N: 'δ+', O: 'δ−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['ei'], ep: 0.45,
      text: 'O–H 形成、C–H 与 C–N 断裂、C=C 形成同时发生。N–C1–C2–H 二面角接近 0°：顺式（syn）消除，与 E2 的反式要求相反。',
    },
    {
      title: '环己烯 + N,N-二甲基羟胺', pos: F[2], bonds: { 'O-Hx': 1, 'C2-Hx': 0, 'C1-C2': 2, 'C1-N': 0 }, lp: { oA: 0, nL: 1 }, lpSpec: { nL: { opp: ['O', 'Ma', 'Mb'] }, oB: { tet: ['N', 'Hx'], k: 0 }, oC: { tet: ['N', 'Hx'], k: 1 } }, ep: 1,
      text: '得到环己烯和 Me₂N–OH。Cope 消除条件温和（约 100–150 °C），不发生重排；无环底物中以取代较少的烯烃为主（Hofmann 型选择性，待核实）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: 'N-氧化物' },
      { id: 'TS', x: 0.45, E: 0.82, type: 'TS', label: 'Ei TS‡' },
      { id: 'P', x: 1, E: 0.3, type: 'P', label: '烯烃 + R₂NOH' },
    ],
  },
  factors: [
    {
      id: 'stereo', label: '立体要求（Stereochemistry）', def: 0,
      options: [
        { label: '顺式 β-H（本例）', text: 'O 只能夺取与 N 处于同一侧（二面角 0–60°）的 β-H。' },
        { label: '对比 E2（反式）', text: 'E2 要求 H 与离去基团反式共平面（180°）；两种机理在环状底物中可能给出不同的区域选择性。', jump: 'e2' },
      ],
    },
    {
      id: 'ei', label: '其他热消除（Thermal syn eliminations）', def: 0,
      options: [
        { label: 'Cope 消除（本例，五元环 TS）', text: '最温和，约 100–150 °C。' },
        { label: '酯热解（六元环 TS）', dE: { TS: 0.15 }, text: '需要约 400–500 °C（示意）。', jump: 'ester-pyrolysis' },
        { label: 'Chugaev 消除（六元环 TS）', dE: { TS: 0.06 }, text: '黄原酸酯，约 150–250 °C（示意）。', jump: 'chugaev' },
        { label: '硒氧化物消除（五元环 TS）', dE: { TS: -0.12 }, text: '室温即可进行（示意）。', jump: 'selenoxide' },
      ],
    },
  ],
  caveats: [
    '起始构象中 N 与 Hx 被画成重叠（二面角 0°），以便显示五元环过渡态；实际分子先要旋转到这一构象。',
    '温度范围为常见数值，随底物变化（待核实）。',
  ],
};
export default rx;
