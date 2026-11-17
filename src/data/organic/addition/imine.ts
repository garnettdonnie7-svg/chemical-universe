import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill1, fill2, tet3, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
/* rigid chair cyclohexane skeleton in the xz plane (C1 an "up" atom); only C1's exocyclic groups move */
const R0 = 1.446;
const H0 = 0.25;
const RING: Pos = {};
for (let k = 1; k <= 6; k++) {
  const th = (k - 1) * 60 * D2R;
  RING['C' + k] = [R0 * Math.cos(th), k % 2 ? H0 : -H0, R0 * Math.sin(th)];
}
const C1 = RING.C1;
for (let k = 2; k <= 6; k++) {
  const [u, v] = fill2(RING['C' + k], RING['C' + (k - 1)], RING['C' + ((k % 6) + 1)]);
  RING['H' + k + 'a'] = vfrom(RING['C' + k], u, 1.09);
  RING['H' + k + 'b'] = vfrom(RING['C' + k], v, 1.09);
}
const d0 = fill1(C1, RING.C2, RING.C6); // trigonal exocyclic direction
const [fa, fb] = fill2(C1, RING.C2, RING.C6);
const ax = fa[1] > fb[1] ? fa : fb; // axial (up)
const eq = fa[1] > fb[1] ? fb : fa; // equatorial
let n1 = vnorm(vcross(vsub(RING.C2, C1), vsub(RING.C6, C1)));
if (vdot(n1, ax) < 0) n1 = vmul(n1, -1); // π direction of the trigonal C1, on the axial side
const w = vnorm(vcross(n1, d0)); // in-plane direction perpendicular to C1=X
const dirC = (from: Vec3, to: Vec3, t: number) => vnorm(vlerp(from, to, t));

/** methylamine N with its methyl, Hn1, Hn2. u = C1→N direction, m = 0 (planar, imine side) … 1 (sp3) */
function amine(N: Vec3, u: Vec3, m: number, withHn1: boolean): Pos {
  const t = tet3(u, vmul(w, -1), 0); // t[0] on the −w (front) side: Hn1, the proton removed first
  const wp = vnorm(vcross(n1, u));
  const sA = vnorm(vadd(vmul(u, 0.5), vmul(wp, -0.866)));
  const sB = vnorm(vadd(vmul(u, 0.5), vmul(wp, 0.866)));
  const [tMe, tH] = vdot(t[1], sA) > vdot(t[2], sA) ? [t[1], t[2]] : [t[2], t[1]];
  const dMe = vnorm(vlerp(sA, tMe, m));
  const dH2 = vnorm(vlerp(sB, tH, m));
  const Cm = vfrom(N, dMe, 1.47);
  const o: Pos = { N, Cm, Hn2: vfrom(N, dH2, 1.01) };
  if (withHn1) o.Hn1 = vfrom(N, t[0], 1.01);
  tet3(dMe, n1, 60).forEach((h, k) => (o['Hm' + (k + 1)] = vfrom(Cm, h, 1.09)));
  return o;
}

/* ---------- proton shuttle O1 (H3O+ / H2O); hydrogens J2, J3 kept consistent from frame to frame ---------- */
let prev: Pos | null = null;
function shuttle(O: Vec3, toward: Vec3, extra?: string): Pos {
  const t = tet3(vmul(toward, -1), n1, 0);
  let pair: [Vec3, Vec3] = [t[0], t[1]];
  if (prev) {
    const r2 = vnorm(vsub(prev.J2, prev.O1));
    const r3 = vnorm(vsub(prev.J3, prev.O1));
    let best = -9;
    for (let i = 0; i < 3; i++)
      for (let j = 0; j < 3; j++) {
        if (i === j) continue;
        const s = vdot(t[i], r2) + vdot(t[j], r3);
        if (s > best) {
          best = s;
          pair = [t[i], t[j]];
        }
      }
  }
  const o: Pos = { O1: O, J2: vfrom(O, pair[0], 0.98), J3: vfrom(O, pair[1], 0.98) };
  if (extra) o[extra] = vfrom(O, toward, 0.98);
  prev = o;
  return o;
}

const F: Pos[] = [];
/* carbonyl O: trigonal (d0) → equatorial (eq) as C1 becomes sp3 */
const Oat = (m: number, d: number) => vfrom(C1, dirC(d0, eq, m), d);
const Nat = (d: number) => vfrom(C1, ax, d);
/* the H3O+ starts next to the carbonyl O, in the C2–C1–C6 plane */
const O0 = Oat(0, 1.22);
const dJ0 = vnorm(vadd(vmul(d0, 0.5), vmul(w, -0.866)));
F.push({ ...RING, Oc: O0, ...amine(Nat(3.2), ax, 1, true), ...shuttle(vfrom(O0, dJ0, 3.3), vmul(dJ0, -1), 'J1') }); // 0 R
F.push({ ...RING, Oc: Oat(0.45, 1.3), ...amine(Nat(2.05), ax, 1, true), ...shuttle(vfrom(O0, dJ0, 3.3), vmul(dJ0, -1), 'J1') }); // 1 TS1
/* zwitterion: O⁻ equatorial; its free lone pair along dJ (109° from O→C1, toward +w) */
const OI = Oat(1, 1.38);
const dJ = bent(vnorm(vsub(C1, OI)), vmul(w, -1), 109);
F.push({ ...RING, Oc: OI, ...amine(Nat(1.52), ax, 1, true), ...shuttle(vfrom(OI, dJ, 2.62), vmul(dJ, -1), 'J1') }); // 2 I1
F.push({ ...RING, Oc: OI, ...amine(Nat(1.52), ax, 1, true), ...shuttle(vfrom(OI, dJ, 2.45), vmul(dJ, -1)), J1: vfrom(OI, dJ, 1.22) }); // 3 TS2
const OH = Oat(1, 1.42);
const J1on = vfrom(OH, dJ, 0.97);
const NI = Nat(1.5);
const am = amine(NI, ax, 1, true);
const dHn1 = vnorm(vsub(am.Hn1, NI));
F.push({ ...RING, Oc: OH, J1: J1on, ...am, ...shuttle(vfrom(OH, dJ, 3.4), vmul(dJ, -1)) }); // 4 I2 (OH, N+H2)
F.push({ ...RING, Oc: OH, J1: J1on, ...am, ...shuttle(vfrom(NI, dHn1, 2.62), vmul(dHn1, -1)) }); // 5 water next to N–H
F.push({ ...RING, Oc: OH, J1: J1on, ...am, Hn1: vfrom(NI, dHn1, 1.25), ...shuttle(vfrom(NI, dHn1, 2.45), vmul(dHn1, -1)) }); // 6 TS3
const O1c = vfrom(NI, dHn1, 3.5);
F.push({ ...RING, Oc: OH, J1: J1on, ...am, ...shuttle(O1c, vmul(dHn1, -1), 'Hn1') }); // 7 I3 carbinolamine + H3O+
/* second lone pair of the OH (the one not used by J1) */
const [l1, l2] = fill2(OH, C1, J1on);
const toO1 = vnorm(vsub(O1c, OH));
const dLp = l1[1] < l2[1] ? l1 : l2; // the lower OH lone pair, away from the N-methyl
void toO1;
const O1o = vfrom(OH, dLp, 2.6);
const WPo: Vec3 = [4.0, -3.2, 3.6];
F.push({ ...RING, Oc: OH, J1: J1on, ...am, ...shuttle(WPo, vnorm(vadd(vmul(dHn1, -1), vmul(dLp, -1))), 'Hn1') }); // 8a (turns halfway) H3O+ goes round below
F.push({ ...RING, Oc: OH, J1: J1on, ...am, ...shuttle(O1o, vmul(dLp, -1), 'Hn1') }); // 8 H3O+ next to OH
F.push({ ...RING, Oc: OH, J1: J1on, ...am, ...shuttle(vfrom(OH, dLp, 2.45), vmul(dLp, -1)), Hn1: vfrom(OH, dLp, 1.22) }); // 9 TS4
const water = (O: Vec3): Pos => ({ Oc: O, J1: vadd(O, vsub(J1on, OH)), Hn1: vfrom(O, dLp, 0.98) });
const O1p = vfrom(OH, dLp, 3.5);
F.push({ ...RING, ...am, ...water(OH), ...shuttle(O1p, vmul(dLp, -1)) }); // 10 I4 –OH2+
/* dehydration: N swings from axial into the trigonal position, water leaves along eq */
const uT = dirC(ax, d0, 0.5);
F.push({ ...RING, ...water(vfrom(C1, eq, 2.15)), ...amine(vfrom(C1, uT, 1.4), uT, 0.5, false), ...shuttle(O1p, vmul(dLp, -1)) }); // 11 TS5
const NP = vfrom(C1, d0, 1.29);
const imm = amine(NP, d0, 0, false);
const wOut = vfrom(C1, eq, 3.4);
const dHn2 = vnorm(vsub(imm.Hn2, NP));
F.push({ ...RING, ...water(wOut), ...imm, ...shuttle(O1p, vmul(dLp, -1)) }); // 12 I5 iminium
F.push({ ...RING, ...water(wOut), ...imm, ...shuttle(vfrom(NP, dHn2, 2.62), vmul(dHn2, -1)) }); // 13 water next to N–H
F.push({ ...RING, ...water(wOut), ...imm, Hn2: vfrom(NP, dHn2, 1.25), ...shuttle(vfrom(NP, dHn2, 2.45), vmul(dHn2, -1)) }); // 14 TS6
F.push({ ...RING, ...water(wOut), ...amine(vfrom(C1, d0, 1.28), d0, 0, false), ...shuttle(vfrom(NP, dHn2, 3.6), vmul(dHn2, -1), 'Hn2') }); // 15 P
void vdot;

const W1 = { o1a: { tet: ['J2', 'J3'] as [string, string], k: 0 as const }, o1b: { tet: ['J2', 'J3'] as [string, string], k: 1 as const } };
const OC_OH = { oc2: { tet: ['C1', 'J1'] as [string, string], k: 0 as const }, oc3: { tet: ['C1', 'J1'] as [string, string], k: 1 as const } };
const ringAtoms = [
  ...[1, 2, 3, 4, 5, 6].map((k) => ({ id: 'C' + k, el: 'C' })),
  ...[2, 3, 4, 5, 6].flatMap((k) => [{ id: 'H' + k + 'a', el: 'H' }, { id: 'H' + k + 'b', el: 'H' }]),
];
const ringBonds = [
  ...[1, 2, 3, 4, 5, 6].map((k) => ({ a: 'C' + k, b: 'C' + ((k % 6) + 1), o: 1 })),
  ...[2, 3, 4, 5, 6].flatMap((k) => [{ a: 'C' + k, b: 'H' + k + 'a', o: 1 }, { a: 'C' + k, b: 'H' + k + 'b', o: 1 }]),
];

const rx: Reaction = {
  id: 'imine',
  module: 'addition',
  netCharge: 1,
  equation: '环己酮 + CH₃NH₂ ⇌（pH ≈ 4–5）N-甲基环己亚胺 + H₂O',
  view: { target: [1.5, 0.8, 0], dir: [0.55, 0.5, 1], dist: 20 },
  atoms: [
    ...ringAtoms, { id: 'Oc', el: 'O' },
    { id: 'N', el: 'N' }, { id: 'Cm', el: 'C' }, { id: 'Hm1', el: 'H' }, { id: 'Hm2', el: 'H' }, { id: 'Hm3', el: 'H' }, { id: 'Hn1', el: 'H' }, { id: 'Hn2', el: 'H' },
    { id: 'O1', el: 'O' }, { id: 'J1', el: 'H' }, { id: 'J2', el: 'H' }, { id: 'J3', el: 'H' },
  ],
  bonds: [
    ...ringBonds, { a: 'C1', b: 'Oc', o: 2 },
    { a: 'N', b: 'Cm', o: 1 }, { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 }, { a: 'N', b: 'Hn1', o: 1 }, { a: 'N', b: 'Hn2', o: 1 },
    { a: 'O1', b: 'J1', o: 1 }, { a: 'O1', b: 'J2', o: 1 }, { a: 'O1', b: 'J3', o: 1 },
    { a: 'C1', b: 'N', o: 0 }, { a: 'Oc', b: 'J1', o: 0 }, { a: 'O1', b: 'Hn1', o: 0 }, { a: 'Oc', b: 'Hn1', o: 0 }, { a: 'O1', b: 'Hn2', o: 0 },
  ],
  lps: [
    { id: 'oc1', atom: 'Oc', away: 'C1', ang: 60, az: 0, ref: 'C2' },
    { id: 'oc2', atom: 'Oc', away: 'C1', ang: 60, az: 180, ref: 'C2' },
    { id: 'oc3', atom: 'Oc', toward: 'J1', on: 0 },
    { id: 'nA', atom: 'N', toward: 'C1' }, { id: 'nB', atom: 'N', toward: 'Hn1', on: 0 },
    { id: 'o1a', atom: 'O1', opp: ['J1', 'J2', 'J3'] }, { id: 'o1b', atom: 'O1', toward: 'J1', on: 0 },
  ],
  orbitals: [
    {
      id: 'pistar',
      lobes: [
        { at: 'C1', dir: n1, len: 1.2, w: 0.72, ph: 1 }, { at: 'C1', dir: vmul(n1, -1), len: 1.2, w: 0.72, ph: -1 },
        { at: 'Oc', dir: n1, len: 0.55, w: 0.42, ph: -1 }, { at: 'Oc', dir: vmul(n1, -1), len: 0.55, w: 0.42, ph: 1 },
        { at: 'N', toward: 'C1', len: 1.0, w: 0.56, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'Oc'], f: 0.55, r: 0.6 }],
    },
    {
      id: 'leave',
      lobes: [{ at: 'N', toward: 'C1', len: 0.85, w: 0.5, ph: 1 }, { at: 'C1', away: 'Oc', len: 0.9, w: 0.55, ph: 1 }, { at: 'C1', toward: 'Oc', len: 0.45, w: 0.32, ph: -1 }, { at: 'Oc', toward: 'C1', len: 0.5, w: 0.35, ph: 1 }],
      nodes: [{ between: ['C1', 'Oc'], f: 0.5, r: 0.55 }],
    },
  ],
  arrows: [
    { id: 'n1', from: { lp: 'nA' }, to: { atom: 'C1' }, side: [0, 0, 1] },
    { id: 'n2', from: { bond: ['C1', 'Oc'] }, to: { atom: 'Oc' }, side: [0, 0, 1], bend: 0.4 },
    { id: 'p1', from: { lp: 'oc3' }, to: { atom: 'J1' } },
    { id: 'p2', from: { bond: ['O1', 'J1'] }, to: { atom: 'O1' }, bend: 0.4 },
    { id: 'p3', from: { lp: 'o1b' }, to: { atom: 'Hn1' } },
    { id: 'p4', from: { bond: ['N', 'Hn1'] }, to: { atom: 'N' }, bend: 0.4 },
    { id: 'p5', from: { lp: 'oc1' }, to: { atom: 'Hn1' } },
    { id: 'p6', from: { bond: ['O1', 'Hn1'] }, to: { atom: 'O1' }, bend: 0.4 },
    { id: 'e1', from: { lp: 'nB' }, to: { bond: ['C1', 'N'] }, side: [0, 1, 0], bend: 0.4 },
    { id: 'e2', from: { bond: ['C1', 'Oc'] }, to: { atom: 'Oc' }, side: [0, -1, 0], bend: 0.4 },
    { id: 'p7', from: { lp: 'o1b' }, to: { atom: 'Hn2' } },
    { id: 'p8', from: { bond: ['N', 'Hn2'] }, to: { atom: 'N' }, bend: 0.4 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: F[0], q: { O1: '+' }, arrows: ['n1', 'n2'], orbs: ['pistar'], ep: 0,
      text: '在 pH ≈ 4–5 时，部分胺仍是游离碱（有孤对电子），同时溶液中又有足够的 H₃O⁺ 来活化后面的失水步骤。甲胺的孤对电子从直立方向进攻羰基碳。',
      orb: 'N 的孤对电子（HOMO）与 C=O 的 π*（LUMO）在碳上的大叶同相重叠。',
    },
    {
      title: '过渡态 1（TS1‡，加成）', ts: true, pos: F[1], bonds: { 'C1-N': 0.5, 'C1-Oc': 1.5 }, lp: { nA: 0.5, oc3: 0.5 }, q: { N: 'δ+', Oc: 'δ−', O1: '+' }, arrows: ['n1', 'n2'], orbs: ['pistar'], ep: 0.08,
      text: 'C–N 键形成，羰基碳变为四面体。',
    },
    {
      title: '两性离子（Zwitterion）', pos: F[2], bonds: { 'C1-N': 1, 'C1-Oc': 1 }, lp: { nA: 0, oc3: 1 }, q: { N: '+', Oc: '−', O1: '+' }, arrows: ['p1', 'p2'], ep: 0.16,
      text: 'N 带正电、O 带负电。接下来两次质子转移把它变成中性的甲醇胺（半缩胺）。',
    },
    {
      title: '过渡态 2（TS2‡，O 质子化）', ts: true, pos: F[3], bonds: { 'Oc-J1': 0.5, 'O1-J1': 0.5 }, lp: { oc3: 0.5, o1b: 0.5 }, q: { N: '+', Oc: 'δ−', O1: 'δ+' }, arrows: ['p1', 'p2'], ep: 0.21,
      text: 'H₃O⁺ 把质子交给 O⁻。',
    },
    {
      title: 'N 上带正电的中间体', pos: F[4], bonds: { 'Oc-J1': 1, 'O1-J1': 0 }, lp: { oc3: 0, o1b: 1 }, lpSpec: { ...W1, ...OC_OH }, q: { N: '+' }, ep: 0.27,
      text: '再由水夺取 N 上的质子。',
    },
    {
      title: '水接近 N–H', pos: F[5], lpSpec: { ...W1, ...OC_OH, o1b: { toward: 'Hn1' } }, q: { N: '+' }, arrows: ['p3', 'p4'], ep: 0.31,
      text: '溶液中质子经多个水分子接力传递；图中用同一个水分子（O1）表示。',
    },
    {
      title: '过渡态 3（TS3‡，N 去质子）', ts: true, pos: F[6], bonds: { 'N-Hn1': 0.5, 'O1-Hn1': 0.5 }, lp: { o1b: 0.5, nB: 0.5 }, lpSpec: { ...W1, ...OC_OH, o1b: { toward: 'Hn1' } }, q: { N: 'δ+', O1: 'δ+' }, arrows: ['p3', 'p4'], ep: 0.35,
      text: '质子转移。',
    },
    {
      title: '甲醇胺（Carbinolamine）', pos: F[7], bonds: { 'N-Hn1': 0, 'O1-Hn1': 1 }, lp: { o1b: 0, nB: 1 }, lpSpec: { ...OC_OH, o1a: { opp: ['J2', 'J3', 'Hn1'] }, nB: { opp: ['C1', 'Cm', 'Hn2'] } }, q: { O1: '+' }, ep: 0.41,
      text: '得到中性的甲醇胺和 H₃O⁺。OH 不是好的离去基团，需要先质子化。',
    },
    {
      title: 'H₃O⁺ 绕到 OH 下方', pos: F[8], lpSpec: { ...OC_OH, o1a: { opp: ['J2', 'J3', 'Hn1'] }, nB: { opp: ['C1', 'Cm', 'Hn2'] } }, q: { O1: '+' }, ep: 0.44,
      text: 'H₃O⁺ 从下方绕到 OH 的另一对孤对电子旁（避开 N 上的甲基）。',
    },
    {
      title: 'H₃O⁺ 接近 OH', pos: F[9], lpSpec: { ...OC_OH, o1a: { opp: ['J2', 'J3', 'Hn1'] }, nB: { opp: ['C1', 'Cm', 'Hn2'] }, oc1: { toward: 'Hn1' } }, q: { O1: '+' }, arrows: ['p5', 'p6'], ep: 0.46,
      text: 'OH 的孤对电子夺取 H₃O⁺ 的质子。酸太少（pH 高）时这一步跟不上，失水变慢。',
    },
    {
      title: '过渡态 4（TS4‡，OH 质子化）', ts: true, pos: F[10], bonds: { 'Oc-Hn1': 0.5, 'O1-Hn1': 0.5 }, lp: { oc1: 0.5, o1b: 0.5 }, lpSpec: { ...OC_OH, ...W1, nB: { opp: ['C1', 'Cm', 'Hn2'] }, oc1: { toward: 'Hn1' } }, q: { Oc: 'δ+', O1: 'δ+' }, arrows: ['p5', 'p6'], ep: 0.5,
      text: '质子转移。',
    },
    {
      title: '质子化的甲醇胺（–OH₂⁺）', pos: F[11], bonds: { 'Oc-Hn1': 1, 'O1-Hn1': 0 }, lp: { oc1: 0, o1b: 1 }, lpSpec: { ...W1, nB: { opp: ['C1', 'Cm', 'Hn2'] }, oc2: { opp: ['C1', 'J1', 'Hn1'] } }, q: { Oc: '+' }, arrows: ['e1', 'e2'], orbs: ['leave'], ep: 0.56,
      text: 'N 的孤对电子推入，把水挤出。',
      orb: 'N 的孤对电子与 σ*(C–OH₂⁺) 同相重叠（C 与 O 之间有节面），C–O 键断裂。',
    },
    {
      title: '过渡态 5（TS5‡，失水，决速步）', ts: true, pos: F[12], bonds: { 'C1-Oc': 0.5, 'C1-N': 1.5 }, lp: { nB: 0.5, oc3: 0.5 }, lpSpec: { ...W1, nB: { toward: 'C1' }, oc2: { opp: ['C1', 'J1', 'Hn1'] }, oc3: { toward: 'C1' } }, q: { N: 'δ+', Oc: 'δ+' }, arrows: ['e1', 'e2'], orbs: ['leave'], ep: 0.65,
      text: '在 pH ≈ 4–5 时失水生成亚胺鎓离子通常是决速步；酸性更强时胺大多被质子化，第一步加成变成决速步——所以速率对 pH 呈钟形曲线。',
    },
    {
      title: '亚胺鎓离子（Iminium）+ H₂O', pos: F[13], bonds: { 'C1-Oc': 0, 'C1-N': 2 }, lp: { nB: 0, oc3: 1 }, lpSpec: { ...W1, oc2: { tet: ['J1', 'Hn1'], k: 0 }, oc3: { tet: ['J1', 'Hn1'], k: 1 } }, q: { N: '+' }, ep: 0.75,
      text: 'C=N⁺ 平面，与 C=O⁺H 类似。最后由水夺取 N–H 质子。',
    },
    {
      title: '水接近 N–H', pos: F[14], lpSpec: { ...W1, o1b: { toward: 'Hn2' }, oc2: { tet: ['J1', 'Hn1'], k: 0 }, oc3: { tet: ['J1', 'Hn1'], k: 1 } }, q: { N: '+' }, arrows: ['p7', 'p8'], ep: 0.82,
      text: '水作为碱。',
    },
    {
      title: '过渡态 6（TS6‡）', ts: true, pos: F[15], bonds: { 'N-Hn2': 0.5, 'O1-Hn2': 0.5 }, lp: { o1b: 0.5, nA: 0.5 }, lpSpec: { ...W1, o1b: { toward: 'Hn2' }, nA: { toward: 'Hn2' }, oc2: { tet: ['J1', 'Hn1'], k: 0 }, oc3: { tet: ['J1', 'Hn1'], k: 1 } }, q: { N: 'δ+', O1: 'δ+' }, arrows: ['p7', 'p8'], ep: 0.9,
      text: '质子转移。',
    },
    {
      title: '亚胺 + H₃O⁺（Imine）', pos: F[16], bonds: { 'N-Hn2': 0, 'O1-Hn2': 1 }, lp: { o1b: 0, nA: 1 }, lpSpec: { o1a: { opp: ['J2', 'J3', 'Hn2'] }, nA: { opp: ['C1', 'Cm'] }, oc2: { tet: ['J1', 'Hn1'], k: 0 }, oc3: { tet: ['J1', 'Hn1'], k: 1 } }, q: { O1: '+' }, ep: 1,
      text: '得到 N-甲基环己亚胺，H₃O⁺ 再生。整个过程可逆：亚胺在酸性水溶液中按相反顺序水解回酮和胺；除水推动亚胺生成。用仲胺时最后一步无法从 N 上脱质子，改从 α-C 上脱质子，得到烯胺。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.4, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.08, E: 0.62, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.16, E: 0.55, type: 'I', label: '两性离子' },
      { id: 'TS2', x: 0.21, E: 0.6, type: 'TS', label: '‡' },
      { id: 'I2', x: 0.27, E: 0.42, type: 'I', label: '' },
      { id: 'TS3', x: 0.35, E: 0.48, type: 'TS', label: '‡' },
      { id: 'I3', x: 0.41, E: 0.35, type: 'I', label: '甲醇胺' },
      { id: 'TS4', x: 0.5, E: 0.45, type: 'TS', label: '‡' },
      { id: 'I4', x: 0.56, E: 0.43, type: 'I', label: '' },
      { id: 'TS5', x: 0.65, E: 0.78, type: 'TS', label: 'TS5‡（决速）' },
      { id: 'I5', x: 0.75, E: 0.5, type: 'I', label: '亚胺鎓离子' },
      { id: 'TS6', x: 0.9, E: 0.56, type: 'TS', label: '‡' },
      { id: 'P', x: 1, E: 0.38, type: 'P', label: '亚胺' },
    ],
  },
  factors: [
    {
      id: 'ph', label: 'pH', def: 1,
      options: [
        { label: 'pH ≈ 1–2（强酸）', dE: { TS1: 0.3, I1: 0.1 }, text: '胺几乎全部被质子化成 RNH₃⁺，没有孤对电子，第一步加成极慢，成为决速步（示意）。' },
        { label: 'pH ≈ 4–5（本例）', text: '游离胺与 H₃O⁺ 都有一定浓度，总速率最大。' },
        { label: 'pH ≈ 8–9（弱碱）', dE: { TS4: 0.15, I4: 0.12, TS5: 0.22 }, text: 'H₃O⁺ 太少，OH 难以质子化，失水变得很慢（示意）。' },
      ],
    },
    {
      id: 'amine', label: '胺（Amine）', def: 0,
      options: [
        { label: '伯胺 RNH₂（本例）', text: '得到亚胺（C=N–R）。' },
        { label: '仲胺 R₂NH', text: '亚胺鎓离子的 N 上没有 H，改由 α-C–H 脱质子，得到烯胺（C=C–NR₂）。' },
        { label: 'NH₂OH / NH₂NH₂', text: '分别得到肟和腙（α 效应使它们亲核性较强，产物也较稳定）；腙是 Wolff–Kishner 还原的中间体。', jump: 'wolff-kishner' },
      ],
    },
    {
      id: 'water', label: '除水（Water removal）', def: 0,
      options: [
        { label: '除水（本例）', text: '平衡移向亚胺。' },
        { label: '大量水 / 稀酸', dE: { P: 0.15 }, text: '平衡偏向酮和胺：亚胺水解（逆反应，示意）。' },
      ],
    },
  ],
  caveats: [
    '环己烷骨架画成刚性椅式，只有 C1 的取代基在动；实际 C1 由 sp² 变 sp³ 时环的构象也会相应调整。',
    '溶剂中的质子转移经多个水分子接力；图中用一个 H₃O⁺/H₂O（O1）表示。',
  ],
};
export default rx;
