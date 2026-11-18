import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
/* tunables */
const CR_ANG = 125;
/*
 * 2-Butyl chromate ester (formed quickly and reversibly from 2-butanol + H₂CrO₄; not drawn). C2 at the origin, ester O
 * on +x, Cr up-right. The α-H on C2 points down at a water molecule (base). E2-like elimination: H⁺ to water, C=O forms,
 * the O–Cr bond pair goes to Cr: Cr(VI) → Cr(IV).
 */
const C2: Vec3 = [0, 0, 0];
const tR = tet3(vmul(X, -1), vmul(Y, -1), 0); /* [down (H2), C1, C3] */
const dH2 = tR[0];
const dC1R = tR[2];
const dC3R = tR[1];
/* product sp2: C1 and C3 in a plane with the C=O */
const w = vnorm(vsub(vsub(dC1R, dC3R), vmul(X, vdot(vsub(dC1R, dC3R), X))));
const dC1P = vnorm(vadd(vmul(X, -0.5), vmul(w, 0.866)));
const dC3P = vnorm(vadd(vmul(X, -0.5), vmul(w, -0.866)));
const lastM: Record<string, Vec3[]> = {};
function tetMatch(key: string, d: Vec3): Vec3[] {
  let best = tet3(d, Y, 0);
  const prev = lastM[key];
  if (prev) {
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const t = tet3(d, Y, r);
      const sc = t.reduce((s, x, i) => s + vdot(x, prev[i]), 0);
      if (sc > bs) [bs, best] = [sc, t];
    }
  }
  lastM[key] = best;
  return best;
}
function skeleton(t: number): Pos {
  const d1 = vnorm(vlerp(dC1R, dC1P, t));
  const d3 = vnorm(vlerp(dC3R, dC3P, t));
  const C1 = vfrom(C2, d1, 1.52);
  const C3 = vfrom(C2, d3, 1.52);
  const t1 = tetMatch('c1', d1);
  /* C3: two H + C4 (C4 anti to C2–O) */
  const t3 = tetMatch('c3', d3);
  /* C4 anti to C1 across the C2–C3 bond */
  const toC1 = vnorm(vsub(C1, C3));
  const i4 = [0, 1, 2].reduce((a, b) => (vdot(t3[a], toC1) < vdot(t3[b], toC1) ? a : b));
  const hs = [0, 1, 2].filter((i) => i !== i4);
  const C4 = vfrom(C3, t3[i4], 1.53);
  const t4 = tetMatch('c4', t3[i4]);
  return {
    C2, C1, C3, C4,
    H1a: vfrom(C1, t1[0], 1.09), H1b: vfrom(C1, t1[1], 1.09), H1c: vfrom(C1, t1[2], 1.09),
    H3a: vfrom(C3, t3[hs[0]], 1.09), H3b: vfrom(C3, t3[hs[1]], 1.09),
    H4a: vfrom(C4, t4[0], 1.09), H4b: vfrom(C4, t4[1], 1.09), H4c: vfrom(C4, t4[2], 1.09),
  };
}
/* chromium unit: Cr on Oe, then OH and two oxo ligands tetrahedral (pyramidal Cr(IV) after leaving) */
const dCr = bent(vmul(X, -1), Y, CR_ANG);
function chromium(Oe: Vec3, dist: number): Pos {
  const Cr = vfrom(Oe, dCr, dist);
  const t = tet3(dCr, [0, 0, 1], 0);
  const Oh = vfrom(Cr, t[0], 1.72);
  return { Cr, Oh, Ox1: vfrom(Cr, t[1], 1.6), Ox2: vfrom(Cr, t[2], 1.6), Hh: vfrom(Oh, bent(vmul(t[0], -1), dCr, 108), 0.97) };
}
const water = (Ow: Vec3, H: Vec3): Pos => {
  const t = tet3(vnorm(vsub(Ow, H)), [0, 0, 1], 0);
  return { Ow, Hw1: vfrom(Ow, t[0], 0.97), Hw2: vfrom(Ow, t[1], 0.97) };
};
const OeR = vfrom(C2, X, 1.43);
const F: Pos[] = [];
F.push({ ...skeleton(0), Oe: OeR, H2: vfrom(C2, dH2, 1.1), ...chromium(OeR, 1.62), ...water(vfrom(C2, dH2, 2.8), vfrom(C2, dH2, 1.1)) });
const OeT = vfrom(C2, X, 1.33);
F.push({ ...skeleton(0.45), Oe: OeT, H2: vfrom(C2, dH2, 1.38), ...chromium(OeT, 2.0), ...water(vfrom(C2, dH2, 2.6), vfrom(C2, dH2, 1.1)) });
const OeP = vfrom(C2, X, 1.22);
const OwP = vfrom(C2, dH2, 3.0);
F.push({ ...skeleton(1), Oe: OeP, H2: vfrom(OwP, vmul(dH2, -1), 0.98), ...chromium(OeP, 3.2), ...water(OwP, vfrom(C2, dH2, 1.1)) });

const rx: Reaction = {
  id: 'chromium-oxidation',
  module: 'oxidation',
  netCharge: 0,
  equation: '2-丁醇 + H₂CrO₄（CrO₃ / H₂SO₄，Jones 试剂）→ 2-丁酮 + Cr(IV)（图中从铬酸酯开始）',
  view: { target: [0.8, 0.2, 0], dir: [0.3, 0.3, 1], dist: 15 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4'].map((id) => ({ id, el: 'C' })), ...['H1a', 'H1b', 'H1c', 'H2', 'H3a', 'H3b', 'H4a', 'H4b', 'H4c'].map((id) => ({ id, el: 'H' })),
    { id: 'Oe', el: 'O' }, { id: 'Cr', el: 'Cr' }, { id: 'Oh', el: 'O' }, { id: 'Hh', el: 'H' }, { id: 'Ox1', el: 'O' }, { id: 'Ox2', el: 'O' },
    { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' },
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C2', b: 'Oe', o: 1 },
    ...['a', 'b', 'c'].map((s) => ({ a: 'C1', b: 'H1' + s, o: 1 })), { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 }, ...['a', 'b', 'c'].map((s) => ({ a: 'C4', b: 'H4' + s, o: 1 })),
    { a: 'Oe', b: 'Cr', o: 1 }, { a: 'Cr', b: 'Oh', o: 1 }, { a: 'Oh', b: 'Hh', o: 1 }, { a: 'Cr', b: 'Ox1', o: 2 }, { a: 'Cr', b: 'Ox2', o: 2 },
    { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'Ow', b: 'H2', o: 0 },
  ],
  lps: [
    { id: 'oe1', atom: 'Oe', tet: ['C2', 'Cr'], k: 0 }, { id: 'oe2', atom: 'Oe', tet: ['C2', 'Cr'], k: 1 },
    { id: 'oh1', atom: 'Oh', tet: ['Cr', 'Hh'], k: 0 }, { id: 'oh2', atom: 'Oh', tet: ['Cr', 'Hh'], k: 1 },
    { id: 'x11', atom: 'Ox1', away: 'Cr', ang: 60, az: 0, ref: 'Oe' }, { id: 'x12', atom: 'Ox1', away: 'Cr', ang: 60, az: 180, ref: 'Oe' },
    { id: 'x21', atom: 'Ox2', away: 'Cr', ang: 60, az: 0, ref: 'Oe' }, { id: 'x22', atom: 'Ox2', away: 'Cr', ang: 60, az: 180, ref: 'Oe' },
    { id: 'owA', atom: 'Ow', toward: 'H2' }, { id: 'owB', atom: 'Ow', opp: ['Hw1', 'Hw2', 'H2'] },
  ],
  orbitals: [
    {
      id: 'e2',
      lobes: [{ between: ['C2', 'H2'], w: 0.48, ph: 1 }, { at: 'Oe', away: 'Cr', len: 0.7, w: 0.45, ph: 1 }, { at: 'Cr', away: 'Oe', len: 0.6, w: 0.45, ph: -1 }],
      nodes: [{ between: ['Oe', 'Cr'], f: 0.5, r: 0.5 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'owA' }, to: { atom: 'H2' } },
    { id: 'a2', from: { bond: ['C2', 'H2'] }, to: { bond: ['C2', 'Oe'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'a3', from: { bond: ['Oe', 'Cr'] }, to: { atom: 'Cr' }, side: [0, 0, 1], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '铬酸酯 + H₂O（Chromate ester）', pos: F[0], arrows: ['a1', 'a2', 'a3'], orbs: ['e2'], ep: 0,
      text: '醇与铬酸快速、可逆地生成铬酸酯 R₂CH–O–CrO₂(OH)（Cr 为 +6 价，图中从这里开始）。随后水夺去 C–H 质子，O–Cr 键断裂：类似 E2 的消除，生成 C=O。',
      orb: 'C2–H σ 电子流入 C–O 区域形成 π 键，O–Cr 键的电子对转移到 Cr 上（Cr 被还原）。',
    },
    {
      title: '过渡态（类 E2，决速步‡）', ts: true, pos: F[1], bonds: { 'C2-H2': 0.5, 'Ow-H2': 0.5, 'C2-Oe': 1.5, 'Oe-Cr': 0.5 }, lp: { owA: 0.5 }, q: { Ow: 'δ+', Cr: 'δ−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['e2'], ep: 0.5,
      text: 'C–H 键在决速步中断裂：用 C–D 代替 C–H 时反应明显变慢（一级动力学同位素效应，kH/kD 约 6–7，待核实）。',
    },
    {
      title: '2-丁酮 + H₃O⁺ + HCrO₃⁻', pos: F[2], bonds: { 'C2-H2': 0, 'Ow-H2': 1, 'C2-Oe': 2, 'Oe-Cr': 0 }, lp: { owA: 0 }, lpSpec: { oe1: { away: 'C2', ang: 60, az: 0, ref: 'C1' }, oe2: { away: 'C2', ang: 60, az: 180, ref: 'C1' }, owB: { opp: ['Hw1', 'Hw2', 'H2'] } }, q: { Ow: '+', Cr: '−' }, ep: 1,
      text: '得到酮；铬由 +6 价降为 +4 价（HCrO₃⁻），之后经歧化等步骤最终变为绿色的 Cr(III)。Cr 的形式电荷按 Lewis 结构记账。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '铬酸酯' },
      { id: 'TS1', x: 0.5, E: 0.85, type: 'TS', label: 'TS‡（决速）' },
      { id: 'P', x: 1, E: 0.2, type: 'P', label: '酮 + Cr(IV)' },
    ],
  },
  factors: [
    {
      id: 'reagent', label: '试剂与底物（Reagent / substrate）', def: 0,
      options: [
        { label: 'Jones（CrO₃ / H₂SO₄ / 丙酮），仲醇（本例）', text: '仲醇 → 酮。' },
        { label: 'Jones，伯醇', text: '先得到醛；醛在水中与其水合物（偕二醇）平衡，水合物再被氧化，最终得到羧酸。' },
        { label: 'PCC（CH₂Cl₂，无水）', text: '伯醇停在醛：没有水，醛不形成水合物，不会继续被氧化。' },
        { label: '叔醇', dE: { TS1: 0.4 }, text: '没有 α-H，不能发生这种消除，叔醇不被氧化（示意）。' },
      ],
    },
    {
      id: 'base', label: '谁夺取 α-H（Base）', def: 0,
      options: [
        { label: '水（本例）', text: '分子间的水作碱。' },
        { label: '分子内 Cr=O', text: '也有观点认为由铬酸酯自身的 Cr=O 经环状过渡态分子内夺取 H（两种画法在教材中都常见，待核实）。' },
      ],
    },
  ],
  caveats: ['铬酸酯的生成（醇 + 铬酸，快速可逆）没有画出；Cr 周围画成四面体，键长为示意。'],
};
export default rx;
