import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, fill1, fill2, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
/* tunables */
const TW = 0.5;
const W_T2: Vec3 = [2.4, 2.4, 1.6];
const W_TOP: Vec3 = [0.9, 2.6, -1.6];
const W_DIENOL: Vec3 = [0.4, 1.6, -0.8];
const W_MID: Vec3 = [-0.4, 3.2, -0.3];
const W_UPF: Vec3 = [0, 2.2, 0];
const BIAS = 3.0;
/*
 * (2E,5E)-Hepta-2,5-dien-4-one: Me–Cb1=Ca1–Co(=O)–Ca2=Cb2–Me in the U (s-trans/s-trans) conformation, xz plane, O at +z.
 * After O-protonation the pentadienyl cation closes Cb1–Cb2 by a thermal conrotatory 4π electrocyclisation:
 * Cb1-methyl turns down, Cb2-methyl turns up (trans). H₃O⁺ / H₂O shuttle protons.
 */
/* the reactive U conformer is twisted: termini slightly above / below the plane so the inside H's clear each other */
const R: Pos = { Co: [0, 0, 1.0], Ca1: [1.23, 0, 0.28], Ca2: [-1.23, 0, 0.28], Cb1: [1.35, TW, -1.05], Cb2: [-1.35, -TW, -1.05] };
const pent = (deg: number, y = 0): Vec3 => [1.22 * Math.cos((deg * Math.PI) / 180), y, 1.22 * Math.sin((deg * Math.PI) / 180)];
const P: Pos = { Co: pent(90), Ca1: pent(18), Ca2: pent(162), Cb1: pent(-54, 0.2), Cb2: pent(-126, -0.2) };
const lastH: Record<string, Vec3[]> = {};
function methyl(key: string, C: Vec3, d: Vec3, p: string): Pos {
  let best = tet3(d, Y, 0);
  const prev = lastH[key];
  if (prev) {
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const t = tet3(d, Y, r);
      const sc = t.reduce((s, x, i) => s + vdot(x, prev[i]), 0);
      if (sc > bs) [bs, best] = [sc, t];
    }
  }
  lastH[key] = best;
  return { [p]: C, [p + 'a']: vfrom(C, best[0], 1.09), [p + 'b']: vfrom(C, best[1], 1.09), [p + 'c']: vfrom(C, best[2], 1.09) };
}
/* termini: open (in-plane, methyl outside) and ring (sp3: Cb1 methyl down, Cb2 methyl up) */
const open = (C: Vec3, nb: Vec3, outSign: number) => {
  const back = vnorm(vsub(nb, C));
  const a = bent(back, X, 120);
  const b = bent(back, [-1, 0, 0], 120);
  const out = (outSign > 0 ? a[0] > b[0] : a[0] < b[0]) ? a : b;
  return { me: out, h: out === a ? b : a };
};
const o1 = open(R.Cb1, R.Ca1, 1);
const o2 = open(R.Cb2, R.Ca2, -1);
const ringD = (C: string, a: string, b: string) => {
  const [u, v] = fill2(P[C], P[a], P[b]);
  return u[1] > v[1] ? { up: u, dn: v } : { up: v, dn: u };
};
const q1 = ringD('Cb1', 'Ca1', 'Cb2');
const q2 = ringD('Cb2', 'Ca2', 'Cb1');
/* Cb1 after losing Hb1: sp2, methyl in the ring plane */
const sp2Me1 = fill1(P.Cb1, P.Ca1, P.Cb2);
/* Ca2 after C-protonation: sp3, new H (Hw1) from above, old H (Ha2) turns down */
const q5 = ringD('Ca2', 'Co', 'Cb2');
type Stage = 'open' | 'ts' | 'ring' | 'ring2';
/** skeleton + substituents; t interpolates open → ring; stage controls Cb1 (sp3 / sp2) and Ca2 */
function skel(t: number, cb1sp2 = 0, ca2sp3 = 0): Pos {
  const p: Pos = {};
  for (const k in R) p[k] = vlerp(R[k], P[k], t);
  const d = (a: Vec3, b: Vec3) => vnorm(vlerp(a, b, t));
  const m1 = vnorm(vlerp(d(o1.me, q1.dn), sp2Me1, cb1sp2));
  const h1 = d(o1.h, q1.up);
  const m2 = d(o2.me, q2.up);
  const h2 = d(o2.h, q2.dn);
  p.Hb1 = vfrom(p.Cb1, h1, 1.09);
  p.Hb2 = vfrom(p.Cb2, h2, 1.09);
  Object.assign(p, methyl('m1', vfrom(p.Cb1, m1, 1.5), m1, 'M1'), methyl('m2', vfrom(p.Cb2, m2, 1.5), m2, 'M2'));
  p.Ha1 = vfrom(p.Ca1, fill1(p.Ca1, p.Co, p.Cb1), 1.08);
  p.Ha2 = vfrom(p.Ca2, vnorm(vlerp(fill1(p.Ca2, p.Co, p.Cb2), q5.dn, ca2sp3)), 1.09);
  p.O = vfrom(p.Co, fill1(p.Co, p.Ca1, p.Ca2), 1.25);
  return p;
}
void ([] as Stage[]);
/* water / hydronium: H directions chosen tetrahedral around an axis, rolled to match the previous frame (no H collapse) */
const prevW: Record<string, Vec3> = {};
/** axis = direction of the lone pair (water) or of a fixed H; ids = the hydrogens placed around it */
function orient(O: Vec3, axis: Vec3, ids: string[], fixed: Record<string, Vec3> = {}, bias?: { id: string; dir: Vec3; w: number }): Pos {
  let best: Vec3[] = tet3(vmul(axis, -1), Y, 0);
  let bs = -Infinity;
  for (let r = 0; r < 360; r += 5) {
    const t = tet3(vmul(axis, -1), Y, r);
    let sc = ids.reduce((s, id, i) => s + (prevW[id] ? vdot(t[i], prevW[id]) : 0), 0);
    if (bias) sc += bias.w * vdot(t[ids.indexOf(bias.id)], bias.dir);
    if (sc > bs) [bs, best] = [sc, t];
  }
  const o: Pos = { Ow: O };
  ids.forEach((id, i) => {
    prevW[id] = best[i];
    o[id] = vfrom(O, best[i], 0.98);
  });
  for (const id in fixed) {
    prevW[id] = vnorm(vsub(fixed[id], O));
    o[id] = fixed[id];
  }
  return o;
}
const F: Pos[] = [];
/* k0 ketone + H3O+ in front of O */
const s0 = skel(0);
const dOH = bent(vnorm(vsub(s0.Co, s0.O)), X, 115);
const OwR = vfrom(s0.O, dOH, 2.6);
const toO = vnorm(vsub(s0.O, OwR));
F.push({ ...s0, ...orient(OwR, toO, ['Hw1', 'Hw2'], { Hw3: vfrom(OwR, toO, 0.98) }) });
/* k1 TS1 protonation */
const OwT1 = vfrom(s0.O, dOH, 2.45);
F.push({ ...s0, ...orient(OwT1, toO, ['Hw1', 'Hw2'], { Hw3: vfrom(s0.O, dOH, 1.25) }) });
/* k2 hydroxypentadienyl cation; water steps back */
const OwB = vfrom(s0.O, dOH, 2.9);
F.push({ ...s0, Hw3: vfrom(s0.O, dOH, 0.98), ...orient(OwB, toO, ['Hw1', 'Hw2']) });
/* k3 TS2 conrotatory closure; water moves up and over */
const s3 = skel(0.5);
const Hw3At = (p: Pos) => vfrom(p.O, bent(vnorm(vsub(p.Co, p.O)), X, 112), 0.98);
const lpTo = (O: Vec3, T: Vec3) => vnorm(vsub(T, O));
F.push({ ...s3, Hw3: Hw3At(s3), ...orient(W_T2, lpTo(W_T2, s3.Cb1), ['Hw1', 'Hw2']) });
/* k4 oxyallyl cation; water above Cb1–H */
const s4 = skel(1);
const towardCa2 = (O: Vec3) => ({ id: 'Hw1', dir: vnorm(vsub(P.Ca2, O)), w: BIAS });
F.push({ ...s4, Hw3: Hw3At(s4), ...orient(W_TOP, lpTo(W_TOP, s4.Hb1), ['Hw1', 'Hw2'], {}, towardCa2(W_TOP)) });
/* k5 TS3 elimination of Hb1 */
const s5 = skel(1, 0.5);
const OwT3 = vlerp(W_TOP, s4.Hb1, 0.12);
F.push({ ...s5, Hw3: Hw3At(s5), ...orient(OwT3, lpTo(OwT3, s4.Hb1), ['Hw1', 'Hw2'], { Hb1: vlerp(s4.Hb1, W_TOP, 0.45) }, towardCa2(OwT3)) });
/* k6 dienol + H3O+ (Hb1 now on Ow); the hydronium lifts away from the methyl */
const s6 = skel(1, 1);
const kdTop = vnorm(vsub(s4.Hb1, W_TOP));
const O6 = vadd(W_TOP, W_DIENOL);
const kd6 = vnorm(vadd(kdTop, [0, 0.8, 0]));
F.push({ ...s6, Hw3: Hw3At(s6), ...orient(O6, kd6, ['Hw1', 'Hw2'], { Hb1: vfrom(O6, kd6, 0.98) }, towardCa2(O6)) });
/* k7 H3O+ moves over the ring toward Ca2 (waypoint frame) */
const toCa2 = vnorm(vsub(s6.Ca2, W_MID));
F.push({ ...s6, Hw3: Hw3At(s6), ...orient(W_MID, toCa2, ['Hw1', 'Hw2'], { Hb1: vfrom(W_MID, toCa2, 0.98) }) });
/* k8 TS4 C-protonation of Ca2 from above (Cb2-methyl is up but further back) */
const ca2Top = vfrom(s6.Ca2, q5.up, 1.1);
const OwC = vfrom(s6.Ca2, q5.up, 2.75);
const dW1 = vnorm(vsub(s6.Ca2, OwC));
const s8 = skel(1, 1, 0.5);
const Ow8 = vfrom(s6.Ca2, q5.up, 2.5);
F.push({ ...s8, Hw3: Hw3At(s8), ...orient(Ow8, dW1, ['Hw1', 'Hw2'], { Hb1: vfrom(s6.Ca2, q5.up, 1.35) }) });
/* k9 protonated enone */
const s9 = skel(1, 1, 1);
F.push({ ...s9, Hw3: Hw3At(s9), Hb1: ca2Top, ...orient(OwC, dW1, ['Hw1', 'Hw2']) });
/* k10 water moves (over the top) to the O–H; k11 TS5; k12 product */
const dOH9 = vnorm(vsub(Hw3At(s9), s9.O));
const OwF = vfrom(s9.O, dOH9, 2.62);
const O10 = vadd(vfrom(s9.O, dOH9, 2.9), W_UPF);
F.push({ ...s9, Hb1: ca2Top, Hw3: Hw3At(s9), ...orient(O10, lpTo(O10, Hw3At(s9)), ['Hw1', 'Hw2']) });
F.push({ ...s9, Hb1: ca2Top, Hw3: vfrom(s9.O, dOH9, 1.3), ...orient(OwF, vmul(dOH9, -1), ['Hw1', 'Hw2']) });
const OwP = vfrom(s9.O, dOH9, 2.75);
F.push({ ...s9, Hb1: ca2Top, ...orient(OwP, vmul(dOH9, -1), ['Hw1', 'Hw2'], { Hw3: vfrom(s9.O, dOH9, 1.77) }) });
const meAt = (p: string) => [{ id: p, el: 'C' }, ...['a', 'b', 'c'].map((s) => ({ id: p + s, el: 'H' }))];
const meB = (C: string, p: string) => [{ a: C, b: p, o: 1 }, ...['a', 'b', 'c'].map((s) => ({ a: p, b: p + s, o: 1 }))];
const term = (C: string, nb: string, me: string, ph: 1 | -1) => [
  { at: C, perp: [nb, me] as [string, string], len: 0.95, w: 0.56, ph },
  { at: C, perp: [me, nb] as [string, string], len: 0.95, w: 0.56, ph: -ph as 1 | -1 },
];
const OHspec = { oA: { tet: ['Co', 'Hw3'] as [string, string], k: 0 as const }, oP: { tet: ['Co', 'Hw3'] as [string, string], k: 1 as const } };
const rx: Reaction = {
  id: 'nazarov',
  module: 'pericyclic',
  netCharge: 1,
  equation: '(2E,5E)-2,5-庚二烯-4-酮 —H⁺（或 Lewis 酸）→ 3,4-二甲基-2-环戊烯-1-酮',
  view: { target: [0, 0.3, 0], dir: [0.3, 0.75, 0.7], dist: 18 },
  atoms: [
    { id: 'Co', el: 'C' }, { id: 'O', el: 'O' }, ...['Ca1', 'Ca2', 'Cb1', 'Cb2'].map((id) => ({ id, el: 'C' })), ...['Ha1', 'Ha2', 'Hb1', 'Hb2'].map((id) => ({ id, el: 'H' })),
    ...meAt('M1'), ...meAt('M2'), { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' }, { id: 'Hw3', el: 'H' },
  ],
  bonds: [
    { a: 'Co', b: 'O', o: 2 }, { a: 'Co', b: 'Ca1', o: 1 }, { a: 'Co', b: 'Ca2', o: 1 }, { a: 'Ca1', b: 'Cb1', o: 2 }, { a: 'Ca2', b: 'Cb2', o: 2 }, { a: 'Cb1', b: 'Cb2', o: 0 },
    { a: 'Ca1', b: 'Ha1', o: 1 }, { a: 'Ca2', b: 'Ha2', o: 1 }, { a: 'Cb1', b: 'Hb1', o: 1 }, { a: 'Cb2', b: 'Hb2', o: 1 }, ...meB('Cb1', 'M1'), ...meB('Cb2', 'M2'),
    { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'Ow', b: 'Hw3', o: 1 }, { a: 'O', b: 'Hw3', o: 0 }, { a: 'Ow', b: 'Hb1', o: 0 }, { a: 'Ca2', b: 'Hb1', o: 0 },
  ],
  centers: { pent: ['Ca1', 'Co', 'Ca2', 'Cb1', 'Cb2'] },
  lps: [
    { id: 'oA', atom: 'O', away: 'Co', ang: 60, az: 180, ref: 'Hw3' }, { id: 'oH', atom: 'O', toward: 'Hw3' }, { id: 'oP', atom: 'O', dir: [0, 1, 0], on: 0 },
    { id: 'owA', atom: 'Ow', opp: ['Hw1', 'Hw2', 'Hw3'] }, { id: 'owB', atom: 'Ow', toward: 'Hw3', on: 0 }, { id: 'owC', atom: 'Ow', toward: 'Hb1', on: 0 },
  ],
  orbitals: [
    {
      id: 'psi2',
      lobes: [...term('Cb1', 'Ca1', 'M1', 1), ...pz('Ca1', 1, 0.85, 0.52), ...pz('Ca2', -1, 0.85, 0.52), ...term('Cb2', 'Ca2', 'M2', 1)],
      nodes: [{ at: 'Co', normal: [1, 0, 0], r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'p1', from: { lp: 'oH' }, to: { atom: 'Hw3' } },
    { id: 'p2', from: { bond: ['Ow', 'Hw3'] }, to: { atom: 'Ow' }, side: [0, 1, 0], bend: 0.4 },
    { id: 'c1', from: { bond: ['Ca1', 'Cb1'] }, to: { bond: ['Cb1', 'Cb2'] }, side: [0, 1, 0], bend: 0.5 },
    { id: 'c2', from: { bond: ['Ca2', 'Cb2'] }, to: { bond: ['Ca2', 'Co'] }, side: [0, 1, 0], bend: 0.5 },
    { id: 'c3', from: { bond: ['Co', 'O'] }, to: { atom: 'O' }, side: [0, 1, 0], bend: 0.4 },
    { id: 'e1', from: { lp: 'owB' }, to: { atom: 'Hb1' } },
    { id: 'e2', from: { bond: ['Cb1', 'Hb1'] }, to: { bond: ['Cb1', 'Ca1'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 't1', from: { lp: 'oP' }, to: { bond: ['Co', 'O'] }, side: [0, 1, 0], bend: 0.4 },
    { id: 't2', from: { bond: ['Co', 'Ca2'] }, to: { atom: 'Hb1' }, side: [0, 1, 0], bend: 0.45 },
    { id: 't3', from: { bond: ['Ow', 'Hb1'] }, to: { atom: 'Ow' }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'f1', from: { lp: 'owC' }, to: { atom: 'Hw3' } },
    { id: 'f2', from: { bond: ['O', 'Hw3'] }, to: { atom: 'O' }, side: [0, 1, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '二乙烯基酮 + H₃O⁺（Reactants）', pos: F[0], q: { Ow: '+' }, arrows: ['p1', 'p2'], ep: 0,
      text: '酸（常用 Lewis 酸，图中用 H₃O⁺ 代表）使羰基 O 质子化，得到 3-羟基戊二烯基正离子。分子先取 U 形构象，两个末端碳 Cb1、Cb2 相互靠近。',
    },
    {
      title: '过渡态 1（TS1‡，质子化）', ts: true, pos: F[1], bonds: { 'O-Hw3': 0.5, 'Ow-Hw3': 0.5 }, lp: { oH: 0.5, owB: 0.5 }, q: { O: 'δ+', Ow: 'δ+' }, arrows: ['p1', 'p2'], ep: 0.07,
      text: '快速、可逆的质子转移。',
    },
    {
      title: '3-羟基戊二烯基正离子', pos: F[2], bonds: { 'O-Hw3': 1, 'Ow-Hw3': 0 }, lp: { oH: 0, owB: 1 }, lpSpec: { owA: { tet: ['Hw1', 'Hw2'], k: 0 }, owB: { tet: ['Hw1', 'Hw2'], k: 1 } }, q: { O: '+' }, arrows: ['c1', 'c2', 'c3'], orbs: ['psi2'], ep: 0.15,
      text: '五个 p 轨道、4 个 π 电子的戊二烯基正离子（4π 体系）。加热时发生电环化，形成 Cb1–Cb2 σ 键。',
      orb: '4π 体系的 HOMO 是 ψ₂：两个末端系数符号相反（中心碳 Co 处为节点）。',
    },
    {
      title: '过渡态 2（顺旋电环化‡，决速步）', ts: true, pos: F[3], bonds: { 'Cb1-Cb2': 0.5, 'Ca1-Cb1': 1.5, 'Ca2-Cb2': 1.5, 'Co-Ca2': 1.5, 'Co-O': 1.5 }, lp: { oP: 0.5 }, lpSpec: { ...OHspec, owA: { tet: ['Hw1', 'Hw2'], k: 0 }, owB: { tet: ['Hw1', 'Hw2'], k: 1 } }, q: { O: 'δ+', '@pent': 'δ+' }, arrows: ['c1', 'c2', 'c3'], orbs: ['psi2'], ep: 0.32,
      text: '热反应、4 个电子：顺旋允许（与 4π 电环化相同的规则）。两个末端甲基一个转向下、一个转向上，得到反式关系。',
      orb: 'ψ₂ 末端系数反号，两端同向转动（顺旋）才能使同色叶相对重叠成键。',
    },
    {
      title: '氧烯丙基正离子（Oxyallyl cation）', pos: F[4], bonds: { 'Cb1-Cb2': 1, 'Ca1-Cb1': 1, 'Ca2-Cb2': 1, 'Co-Ca2': 2, 'Co-O': 1 }, lp: { oP: 1 }, lpSpec: { ...OHspec, owA: { tet: ['Hw1', 'Hw2'], k: 0 }, owB: { toward: 'Hb1' } }, q: { Ca1: '+' }, exceptions: { Ca1: 'carbocation' }, arrows: ['e1', 'e2'], ep: 0.46,
      text: '得到环状 2-羟基烯丙基正离子（正电荷离域在 Ca1、Ca2 上）。两个甲基互为反式。水夺取与正电荷相邻的 Cb1–H，形成取代较多的 C=C。',
    },
    {
      title: '过渡态 3（TS3‡，消除 H⁺）', ts: true, pos: F[5], bonds: { 'Cb1-Hb1': 0.5, 'Ow-Hb1': 0.5, 'Cb1-Ca1': 1.5 }, lp: { owB: 0.5 }, lpSpec: { ...OHspec, owA: { tet: ['Hw1', 'Hw2'], k: 0 }, owB: { toward: 'Hb1' } }, q: { Ca1: 'δ+', Ow: 'δ+' }, arrows: ['e1', 'e2'], ep: 0.56,
      text: '消除质子。Cb1 的立体中心随之消失。',
    },
    {
      title: '交叉共轭二烯醇 + H₃O⁺', pos: F[6], bonds: { 'Cb1-Hb1': 0, 'Ow-Hb1': 1, 'Cb1-Ca1': 2 }, lp: { owB: 0 }, lpSpec: { ...OHspec, owA: { opp: ['Hw1', 'Hw2', 'Hb1'] } }, q: { Ow: '+' }, ep: 0.64,
      text: '得到烯醇。接下来经酸催化互变异构变成酮：先在 Ca2 上 C-质子化。',
    },
    {
      title: 'H₃O⁺ 移到 Ca2 上方', pos: F[7], lpSpec: { ...OHspec, owA: { opp: ['Hw1', 'Hw2', 'Hb1'] } }, q: { Ow: '+' }, arrows: ['t1', 't2', 't3'], ep: 0.7,
      text: '烯醇的 C=C 进攻 H₃O⁺ 的质子，O 的孤对电子同时推向 C–O。',
    },
    {
      title: '过渡态 4（TS4‡，C-质子化）', ts: true, pos: F[8], bonds: { 'Ca2-Hb1': 0.5, 'Ow-Hb1': 0.5, 'Co-Ca2': 1.5, 'Co-O': 1.5 }, lp: { oP: 0.5, owC: 0.5 }, lpSpec: { ...OHspec, owA: { opp: ['Hw1', 'Hw2', 'Hb1'] } }, q: { O: 'δ+', Ow: 'δ+' }, arrows: ['t1', 't2', 't3'], ep: 0.77,
      text: '质子转移到碳上。',
    },
    {
      title: 'O-质子化的环戊烯酮', pos: F[9], bonds: { 'Ca2-Hb1': 1, 'Ow-Hb1': 0, 'Co-Ca2': 1, 'Co-O': 2 }, lp: { oP: 0, owC: 1 }, lpSpec: { oA: { away: 'Co', ang: 60, az: 180, ref: 'Hw3' }, owA: { tet: ['Hw2', 'Hw1'], k: 0 }, owC: { tet: ['Hw2', 'Hw1'], k: 1 } }, q: { O: '+' }, ep: 0.84,
      text: '水移到 O–H 旁边，夺去质子。',
    },
    {
      title: '水接近 O–H', pos: F[10], lpSpec: { oA: { away: 'Co', ang: 60, az: 180, ref: 'Hw3' }, owA: { tet: ['Hw2', 'Hw1'], k: 0 }, owC: { toward: 'Hw3' } }, q: { O: '+' }, arrows: ['f1', 'f2'], ep: 0.88,
      text: '去质子。',
    },
    {
      title: '过渡态 5（TS5‡，去质子）', ts: true, pos: F[11], bonds: { 'O-Hw3': 0.5, 'Ow-Hw3': 0.5 }, lp: { owC: 0.5, oH: 0.5 }, lpSpec: { oA: { away: 'Co', ang: 60, az: 180, ref: 'Hw3' }, owA: { tet: ['Hw2', 'Hw1'], k: 0 }, owC: { toward: 'Hw3' } }, q: { O: 'δ+', Ow: 'δ+' }, arrows: ['f1', 'f2'], ep: 0.93,
      text: '质子转移给水。',
    },
    {
      title: '3,4-二甲基-2-环戊烯-1-酮 + H₃O⁺', pos: F[12], bonds: { 'O-Hw3': 0, 'Ow-Hw3': 1 }, lp: { owC: 0, oH: 1 }, lpSpec: { oA: { away: 'Co', ang: 60, az: 180, ref: 'Ca1' }, oH: { away: 'Co', ang: 60, az: 0, ref: 'Ca1' }, owA: { opp: ['Hw2', 'Hw1', 'Hw3'] } }, q: { Ow: '+' }, ep: 1,
      text: '得到环戊烯酮，酸再生。Nazarov 环化把二乙烯基酮变成五元环烯酮。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: '二乙烯基酮 + H⁺' },
      { id: 'TS1', x: 0.07, E: 0.53, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.15, E: 0.48, type: 'I', label: '戊二烯基正离子' },
      { id: 'TS2', x: 0.32, E: 0.86, type: 'TS', label: 'TS2‡（电环化，决速）' },
      { id: 'I2', x: 0.46, E: 0.58, type: 'I', label: '氧烯丙基正离子' },
      { id: 'TS3', x: 0.56, E: 0.64, type: 'TS', label: 'TS3‡' },
      { id: 'I3', x: 0.64, E: 0.35, type: 'I', label: '二烯醇' },
      { id: 'TS4', x: 0.77, E: 0.48, type: 'TS', label: 'TS4‡' },
      { id: 'I4', x: 0.84, E: 0.3, type: 'I', label: '质子化烯酮' },
      { id: 'TS5', x: 0.93, E: 0.35, type: 'TS', label: 'TS5‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '环戊烯酮' },
    ],
  },
  factors: [
    {
      id: 'acid', label: '酸（Acid）', def: 0,
      options: [
        { label: 'Brønsted 酸 / H₃O⁺（本例）', text: '质子化羰基 O。' },
        { label: 'Lewis 酸（BF₃、FeCl₃、Cu(OTf)₂ 等）', dE: { TS2: -0.05 }, text: '与羰基 O 配位，同样生成戊二烯基正离子；常为当量或催化量（示意）。' },
      ],
    },
    {
      id: 'stereo', label: '立体化学（Stereochemistry）', def: 0,
      options: [
        { label: '顺旋：末端取代基反式（本例）', text: '热 4π 顺旋使两个末端甲基在氧烯丙基正离子中互为反式。消除 H⁺ 时其中一个立体中心消失，产物只剩 C4 一个立体中心（外消旋）。' },
        { label: '对旋（禁阻）', dE: { TS2: 0.3 }, text: '对旋会使两个甲基处于顺式，对热 4π 体系是禁阻的（示意）。', jump: 'electrocyclic-4pi' },
      ],
    },
    {
      id: 'elim', label: '消除方向（Elimination）', def: 0,
      options: [
        { label: '生成取代较多的烯烃（本例）', text: '质子通常从能生成更稳定（取代较多）C=C 的一侧消除。' },
        { label: '硅导向 Nazarov', text: '在 β 位引入三甲硅基，消除时失去硅而不是 H，可控制双键位置（示意）。' },
      ],
    },
  ],
  caveats: ['酸用 H₃O⁺ 代表，抗衡离子未画出；一分子水在各步之间来回传递质子。', '环戊烯酮的五元环画成平面五边形加少许扭曲，键角为示意。'],
};
export default rx;
