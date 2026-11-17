import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill1, fill2, vadd, vcross, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { CYHEX_ATOMS, cyclohexene, cyhexBonds } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
/*
 * 2-(phenylseleninyl)cyclohexanone. Built with the cyclohexene builder run backwards: builder C1 is the α-carbon
 * carrying Se (on the +y face), builder C2 the β-carbon with the syn H (Hx, also +y), builder C6 the C=O carbon.
 * m = 1 (sp3) → 0 (the new C=C, conjugated with C=O: cyclohex-2-enone).
 */
function phenyl(A: Vec3, d: Vec3, hint: Vec3): Pos {
  const v = vnorm(vsub(hint, vmul(d, d[0] * hint[0] + d[1] * hint[1] + d[2] * hint[2])));
  const Ci = vfrom(A, d, 1.93);
  const Cr = vfrom(Ci, d, 1.39);
  const o: Pos = {};
  for (let k = 0; k < 6; k++) {
    const th = k * 60 * D2R;
    const r = vnorm(vadd(vmul(d, -Math.cos(th)), vmul(v, Math.sin(th))));
    o['Cp' + (k + 1)] = vfrom(Cr, r, 1.39);
    if (k) o['Hp' + (k + 1)] = vfrom(Cr, r, 2.47);
  }
  return o;
}
function frame(m: number, dSe: number, dHx: number, dOH: number | null, away: number): Pos {
  const r = cyclohexene(1.34 + 0.19 * m, m, 1, m, 1);
  const p: Pos = { ...r.p };
  delete p.H6a;
  delete p.H6b;
  p.Ok = vfrom(p.C6, fill1(p.C6, p.C5, p.C1), 1.22);
  const lift: Vec3 = [-0.6 * away, 1.5 * away, 0.4 * away];
  const Se = vadd(vfrom(p.C1, r.g.aX, dSe), lift);
  const back = vnorm(vsub(vfrom(p.C1, r.g.aX, dSe), p.C1));
  const Hx = vfrom(p.C2, r.g.bX, dHx);
  /* Se–O leans toward the syn β-H (five-membered ring C1–Se–O···H–C2) */
  const dO = bent(vmul(back, -1), X, 108);
  const Os = dOH === null ? vfrom(Se, dO, 1.68) : vadd(Hx, vmul(vnorm(vsub(vfrom(Se, dO, 1.7), Hx)), dOH));
  const [u, v] = fill2(Se, vadd(p.C1, lift), Os);
  const dPh = u[2] > v[2] ? u : v;
  p.Se = Se;
  p.Os = Os;
  p.Hx = away ? vfrom(Os, vnorm(vcross(vsub(Os, Se), [0, 0, 1])), 0.97) : Hx;
  Object.assign(p, phenyl(Se, dPh, [0, 1, 0]));
  return p;
}
const F: Pos[] = [frame(1, 1.97, 1.09, null, 0), frame(0.5, 2.35, 1.35, 1.25, 0), frame(0, 3.0, 1.09, null, 1)];
F[2].Hx = vfrom(F[2].Os, vnorm(vsub(F[2].Os, F[2].Se)), 0.97);

const RING = CYHEX_ATOMS.filter((a) => a.id !== 'H6a' && a.id !== 'H6b');
const rx: Reaction = {
  id: 'selenoxide',
  module: 'elimination',
  netCharge: 0,
  equation: '2-(苯基亚硒酰基)环己酮 —室温→ 2-环己烯-1-酮 + PhSeOH',
  view: { target: [-0.6, 1.4, -0.6], dir: [0.4, 0.35, 1], dist: 18 },
  atoms: [
    ...RING, { id: 'Ok', el: 'O' }, { id: 'Se', el: 'Se' }, { id: 'Os', el: 'O' }, { id: 'Hx', el: 'H' },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ id: 'Cp' + k, el: 'C' })), ...[2, 3, 4, 5, 6].map((k) => ({ id: 'Hp' + k, el: 'H' })),
  ],
  bonds: [
    ...cyhexBonds(1).filter((b) => b.b !== 'H6a' && b.b !== 'H6b'), { a: 'C6', b: 'Ok', o: 2 },
    { a: 'C1', b: 'Se', o: 1 }, { a: 'Se', b: 'Os', o: 1 }, { a: 'Se', b: 'Cp1', o: 1 }, { a: 'C2', b: 'Hx', o: 1 }, { a: 'Os', b: 'Hx', o: 0 },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ a: 'Cp' + k, b: 'Cp' + ((k % 6) + 1), o: k % 2 ? 2 : 1, ref: '@ph' })), ...[2, 3, 4, 5, 6].map((k) => ({ a: 'Cp' + k, b: 'Hp' + k, o: 1 })),
  ],
  centers: { ph: ['Cp1', 'Cp2', 'Cp3', 'Cp4', 'Cp5', 'Cp6'] },
  lps: [
    { id: 'ok1', atom: 'Ok', away: 'C6', ang: 60, az: 0, ref: 'C5' }, { id: 'ok2', atom: 'Ok', away: 'C6', ang: 60, az: 180, ref: 'C5' },
    { id: 'oA', atom: 'Os', toward: 'Hx' }, { id: 'oB', atom: 'Os', tet: ['Se', 'Hx'], k: 0 }, { id: 'oC', atom: 'Os', tet: ['Se', 'Hx'], k: 1 },
    { id: 'se1', atom: 'Se', opp: ['C1', 'Os', 'Cp1'] }, { id: 'se2', atom: 'Se', toward: 'C1', on: 0 },
  ],
  orbitals: [
    {
      id: 'ei',
      lobes: [{ at: 'Os', toward: 'Hx', len: 0.8, w: 0.5, ph: 1 }, { between: ['C2', 'Hx'], w: 0.45, ph: 1 }, { at: 'C1', away: 'Se', len: 0.75, w: 0.48, ph: 1 }, { at: 'Se', away: 'C1', len: 0.6, w: 0.42, ph: -1 }],
      nodes: [{ between: ['C1', 'Se'], f: 0.45, r: 0.7 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'oA' }, to: { atom: 'Hx' }, side: [0, 1, 0] },
    { id: 'a2', from: { bond: ['C2', 'Hx'] }, to: { bond: ['C1', 'C2'] }, side: [0, 0, 1], bend: 0.5 },
    { id: 'a3', from: { bond: ['C1', 'Se'] }, to: { atom: 'Se' }, side: [-1, 0, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '硒氧化物（Selenoxide）', pos: F[0], q: { Se: '+', Os: '−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['ei'], ep: 0,
      text: '先用 LDA / PhSeBr 在酮的 α 位引入 PhSe，再用 H₂O₂（或 m-CPBA、NaIO₄）把硒醚氧化成硒氧化物（图中从硒氧化物开始）。Se⁺–O⁻ 的氧够到同一面的 β-H。',
      orb: 'O⁻ 的孤对电子、C–H σ 键、C–Se σ*（很弱、能量低）在五元环中依次重叠：与 Cope 消除相同的顺式 Ei 机理。',
    },
    {
      title: '五元环过渡态（Ei TS‡）', ts: true, pos: F[1], bonds: { 'Os-Hx': 0.5, 'C2-Hx': 0.5, 'C1-C2': 1.5, 'C1-Se': 0.5 }, lp: { oA: 0.5, se2: 0.5 }, q: { Se: 'δ+', Os: 'δ−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['ei'], ep: 0.45,
      text: 'C–Se 键很弱，Se–O 键极性大，所以室温甚至更低温度下就能顺式消除。',
    },
    {
      title: '2-环己烯-1-酮 + PhSeOH', pos: F[2], bonds: { 'Os-Hx': 1, 'C2-Hx': 0, 'C1-C2': 2, 'C1-Se': 0 }, lp: { oA: 0, se2: 1 }, lpSpec: { se2: { opp: ['Os', 'Cp1'] }, se1: { tet: ['Os', 'Cp1'], k: 0 }, oB: { tet: ['Se', 'Hx'], k: 0 }, oC: { tet: ['Se', 'Hx'], k: 1 } }, ep: 1,
      text: '得到与羰基共轭的 α,β-不饱和酮。这是由饱和酮制备烯酮的常用方法：只朝不含 O 一侧的 β-H 消除，羰基一侧没有 β-H（羰基碳不带 H），所以区域选择性很好。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: '硒氧化物' },
      { id: 'TS', x: 0.45, E: 0.68, type: 'TS', label: 'Ei TS‡' },
      { id: 'P', x: 1, E: 0.15, type: 'P', label: '烯酮 + PhSeOH' },
    ],
  },
  factors: [
    {
      id: 'chalc', label: '硫族元素（Chalcogen）', def: 0,
      options: [
        { label: '硒氧化物（本例）', text: '室温即可消除。' },
        { label: '亚砜（S=O）', dE: { TS: 0.2 }, text: 'C–S 键较强，亚砜消除通常需要 100 °C 以上（示意）。' },
      ],
    },
    {
      id: 'cmp', label: '其他顺式热消除（Comparison）', def: 0,
      options: [
        { label: '硒氧化物消除（本例）', text: '五元环 Ei，最温和。' },
        { label: 'Cope 消除', dE: { TS: 0.12 }, text: '同为五元环 Ei，需加热（示意）。', jump: 'cope-elimination' },
      ],
    },
  ],
  caveats: [
    '起始构象中 Se 与 β-H 画成重叠（二面角 0°）以显示五元环过渡态；Ph 的取向为示意。',
    '有机硒化合物有毒，PhSeOH 会进一步歧化；图中未画后续变化。',
  ],
};
export default rx;
