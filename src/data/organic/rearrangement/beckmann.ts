import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill1, fill2, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
/* tunables (found by clash scans) */
const OW_OUT: Vec3 = [1.5, -2.5, 0.5];
const OO_UP: Vec3 = [0.4, 2.6, 0.6];
const RELAY_H = 3.0;
const RELAY_OUT = 0.8;
const DOH8_F = 0.5;
const H3O_ROLL = 30;
/* ---------- cyclohexanone oxime ring (xz plane, C1 at +x, C2 at −z, C6 at +z) ---------- */
const ring6: Pos = {};
for (let k = 1; k <= 6; k++) {
  const th = -(k - 1) * 60 * D2R;
  ring6['C' + k] = [1.446 * Math.cos(th), k === 1 ? 0 : k % 2 ? 0.22 : -0.22, 1.446 * Math.sin(th)];
}
/* ---------- caprolactam ring: C1, N, C2 … C6 on a puckered heptagon ---------- */
const R7 = 1.53 / (2 * Math.sin(Math.PI / 7));
const ang7: Record<string, [number, number]> = { C1: [25.7, 0], N: [-25.7, 0], C2: [-77.1, 0.3], C3: [-128.6, -0.3], C4: [180, 0.35], C5: [128.6, -0.3], C6: [77.1, 0.3] };
const ring7: Pos = {};
for (const id in ang7) {
  const th = ang7[id][0] * D2R;
  ring7[id] = [0.3 + R7 * Math.cos(th), ang7[id][1], R7 * Math.sin(th)];
}
const N6 = vfrom(ring6.C1, fill1(ring6.C1, ring6.C2, ring6.C6), 1.28);
/* oxime O anti to C2 (C2 is on −z, so O points to +z) */
const dNO = bent(vnorm(vsub(ring6.C1, N6)), [0, 0, 1], 111);
const Oo0 = vfrom(N6, dNO, 1.41);
const dOH = bent(vnorm(vsub(N6, Oo0)), [1, 0, 0], 103);
const Ho0 = vfrom(Oo0, dOH, 0.97);
/* the two oxime O lone pairs (tetrahedral, below / above the plane) */
const lpDown = (() => {
  const t = tet3(vnorm(vsub(Oo0, N6)), dOH, 0);
  const s = t.slice(1).sort((a, b) => a[1] - b[1]);
  return s[0];
})();

/* ---------- ring hydrogens: pair start/end directions per carbon ---------- */
const NB6: Record<string, [string, string]> = { C2: ['C1', 'C3'], C3: ['C2', 'C4'], C4: ['C3', 'C5'], C5: ['C4', 'C6'], C6: ['C5', 'C1'] };
const NB7: Record<string, [string, string]> = { ...NB6, C2: ['N', 'C3'] };
function pairH(p: Pos, nb: Record<string, [string, string]>): Record<string, [Vec3, Vec3]> {
  const o: Record<string, [Vec3, Vec3]> = {};
  for (const c in nb) {
    const [u, v] = fill2(p[c], p[nb[c][0]], p[nb[c][1]]);
    o[c] = u[1] > v[1] ? [u, v] : [v, u];
  }
  return o;
}
const H6 = pairH({ ...ring6, N: N6 }, NB6);
const H7 = pairH(ring7, NB7);
for (const c in H6) {
  const [a0, b0] = H6[c];
  const [a1, b1] = H7[c];
  if (vdot(a0, b1) + vdot(b0, a1) > vdot(a0, a1) + vdot(b0, b1)) H7[c] = [b1, a1];
}
/** ring at progress t (0 oxime, 1 lactam); `bridge` pulls C2 toward the C1–N midpoint (migration TS) */
function ring(t: number, bridge = 0): Pos {
  const p: Pos = {};
  for (const id of ['C1', 'C2', 'C3', 'C4', 'C5', 'C6']) p[id] = vlerp(ring6[id], ring7[id], t);
  p.N = vlerp(N6, ring7.N, t);
  if (bridge) p.C2 = vadd(p.C2, vmul(vsub(vlerp(p.C1, p.N, 0.5), p.C2), bridge));
  for (const c in H6) {
    const d = vnorm(vlerp(H6[c][0], H7[c][0], t));
    const e = vnorm(vlerp(H6[c][1], H7[c][1], t));
    p['H' + c[1] + 'a'] = vfrom(p[c], d, 1.09);
    p['H' + c[1] + 'b'] = vfrom(p[c], e, 1.09);
  }
  return p;
}
/* water / hydronium with its O at O; hydrogens h placed explicitly or by tetrahedral fill */
const wat = (pre: string, O: Vec3, hs: Record<string, Vec3>): Pos => {
  const o: Pos = { [pre]: O };
  for (const k in hs) o[k] = vfrom(O, hs[k], 0.97);
  return o;
};
/** two remaining tetrahedral directions at O given one or two known directions */
const tetOthers = (a: Vec3, b?: Vec3): [Vec3, Vec3] => {
  if (b) {
    const [u, v] = fill2([0, 0, 0], a, b);
    return [u, v];
  }
  const t = tet3(vmul(a, -1), Y, H3O_ROLL);
  return [t[0], t[1]];
};

const P0 = ring(0);
const P7 = ring(1);
const F: Pos[] = [];
/* k0: oxime + H3O⁺ below the O */
const Ow0 = vfrom(Oo0, lpDown, 2.6);
const toOo = vnorm(vsub(Oo0, Ow0));
const [w1d, w2d] = tetOthers(toOo);
F.push({ ...P0, Oo: Oo0, Ho: Ho0, ...wat('Ow', Ow0, { Hw3: toOo, Hw1: w1d, Hw2: w2d }) });
/* k1: TS1 protonation */
F.push({ ...P0, Oo: Oo0, Ho: Ho0, Hw3: vfrom(Oo0, lpDown, 1.25), Ow: vfrom(Oo0, lpDown, 2.45), Hw1: vfrom(vfrom(Oo0, lpDown, 2.45), w1d, 0.97), Hw2: vfrom(vfrom(Oo0, lpDown, 2.45), w2d, 0.97) });
/* k2: O-protonated oxime */
const Ow2 = vfrom(Oo0, lpDown, 2.8);
F.push({ ...P0, Oo: Oo0, Ho: Ho0, Hw3: vfrom(Oo0, lpDown, 0.98), ...wat('Ow', Ow2, { Hw1: w1d, Hw2: w2d }) });
/* k3: TS2 migration + loss of water */
const T2 = ring(0.5, 0.25);
const OoT = vfrom(T2.N, vnorm(vsub(T2.N, T2.C2)), 1.95);
const shiftT = vsub(OoT, Oo0);
const OwT = vadd(Oo0, OW_OUT);
const dHoT = vnorm(vsub(Ho0, Oo0));
const dHw3T = lpDown;
F.push({ ...T2, Oo: OoT, Ho: vadd(Ho0, shiftT), Hw3: vadd(vfrom(Oo0, lpDown, 0.98), shiftT), ...wat('Ow', OwT, { Hw1: w1d, Hw2: w2d }) });
/* k4: nitrilium ion; the released water has moved up, solvent water (Ow) comes in along the C1 exocyclic direction */
const outC1 = fill1(P7.C1, P7.N, P7.C6);
const OoUp = vadd(OoT, OO_UP);
const Ow4 = vfrom(P7.C1, outC1, 2.75);
const toC1 = vmul(outC1, -1);
const [a4, b4] = tetOthers(toC1);
/* k6 geometry first (the water hydrogens keep one orientation from k4 to k7) */
const Ow6 = vfrom(P7.C1, outC1, 1.48);
/* Ow–H: one in the ring plane on the C6 side, one up toward the relay water */
const hIn = bent(vnorm(vsub(P7.C1, Ow6)), vsub(P7.C6, P7.C1), 118);
const [u6, v6] = fill2(Ow6, P7.C1, vfrom(Ow6, hIn, 1));
const hUp = u6[1] > v6[1] ? u6 : v6;
const Hw1_6 = vfrom(Ow6, hUp, 0.98);
const nLp = fill1(P7.N, P7.C1, P7.C2);
/* relay water: above the Ow–N edge, Ho pointing at N's lone pair */
const relayMid = vlerp(vfrom(Ow6, hUp, 0.98), vfrom(P7.N, nLp, 1.0), 0.5);
const relayO = vadd(vfrom(relayMid, vnorm(vsub(relayMid, P7.C1)), RELAY_OUT), [0, RELAY_H * 0.5, 0]);
const relayW = (O: Vec3, toN: number): Pos => {
  const dHo = vnorm(vsub(vfrom(P7.N, nLp, 1.0), O));
  const dHw1 = vnorm(vsub(Hw1_6, O));
  const [x, y] = fill2([0, 0, 0], dHo, dHw1);
  const pick = vdot(x, dHw3T) > vdot(y, dHw3T) ? x : y;
  return { Oo: O, Ho: vfrom(O, dHo, toN), Hw3: vfrom(O, pick, 0.97) };
};
const R0 = relayW(relayO, 0.97);
/* the released water turns gradually from its leaving orientation (k3) to the relay orientation (k6) */
const lpUpWater = (O: Vec3, f: number): Pos => ({
  Ho: vfrom(O, vnorm(vlerp(dHoT, vnorm(vsub(R0.Ho, relayO)), f)), 0.97),
  Hw3: vfrom(O, vnorm(vlerp(dHw3T, vnorm(vsub(R0.Hw3, relayO)), f)), 0.97),
});
F.push({ ...P7, Oo: OoUp, ...lpUpWater(OoUp, 0.5), ...wat('Ow', Ow4, { Hw1: a4, Hw2: b4 }) });
/* k5: TS3 water addition */
const Ow5 = vfrom(P7.C1, outC1, 2.0);
F.push({ ...P7, Oo: OoUp, ...lpUpWater(OoUp, 0.8), ...wat('Ow', Ow5, { Hw1: a4, Hw2: b4 }) });
/* k6: protonated imidic acid C1–OH2⁺ */
F.push({ ...P7, ...relayW(relayO, 0.98), Ow: Ow6, Hw1: Hw1_6, Hw2: vfrom(Ow6, hIn, 0.98) });
/* k7: TS4 water-relayed proton transfer (O–H⁺ → water → N) */
const HoTS = vlerp(relayO, vfrom(P7.N, nLp, 1.0), 0.5);
F.push({ ...P7, ...relayW(relayO, 0.98), Ho: HoTS, Ow: Ow6, Hw1: vlerp(Ow6, relayO, 0.5), Hw2: vfrom(Ow6, hIn, 0.98) });
/* k8: O-protonated amide (C=N⁺H); the remaining O–H turns into the plane, the water moves out to it */
const Ow8 = vfrom(P7.C1, outC1, 1.33);
const dOH8 = vnorm(vlerp(hIn, hUp, DOH8_F));
const HoN = vfrom(P7.N, nLp, 1.02);
const OoB = vfrom(Ow8, dOH8, 2.62);
/* the relay water's two own hydrogens keep the orientation they had in the relay frames */
const prevHw1 = vnorm(vsub(Hw1_6, relayO));
const prevHw3 = vnorm(vsub(relayW(relayO, 0.98).Hw3, relayO));
const relay8 = (O: Vec3, dist: number): Pos => {
  const d = vnorm(vsub(Ow8, O));
  let best: Vec3[] = [];
  let bs = -Infinity;
  for (let r = 0; r < 360; r += 5) {
    const t = tet3(vmul(d, -1), Y, r);
    const sc = vdot(t[0], prevHw1) + vdot(t[1], prevHw3);
    if (sc > bs) [bs, best] = [sc, t];
  }
  return { Oo: O, Hw1: vfrom(O, best[0], 0.97), Hw3: vfrom(O, best[1], 0.97), Hw2: vfrom(O, d, dist) };
};
F.push({ ...P7, Ow: Ow8, Ho: HoN, ...relay8(vfrom(Ow8, dOH8, 3.0), 2.02) });
/* k9: TS5 deprotonation of O–H */
F.push({ ...P7, Ow: vfrom(P7.C1, outC1, 1.28), Ho: HoN, ...relay8(OoB, 1.31) });
/* k10: caprolactam + H3O⁺ */
F.push({ ...P7, Ow: vfrom(P7.C1, outC1, 1.23), Ho: HoN, ...relay8(vfrom(Ow8, dOH8, 3.0), 0.98) });

const rx: Reaction = {
  id: 'beckmann',
  module: 'rearrangement',
  netCharge: 1,
  equation: '环己酮肟 —H₂SO₄（H₃O⁺ 表示）→ ε-己内酰胺',
  view: { target: [1.2, 0.3, 0.2], dir: [0.35, 1, 0.6], dist: 20 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6'].map((id) => ({ id, el: 'C' })), { id: 'N', el: 'N' }, { id: 'Oo', el: 'O' }, { id: 'Ho', el: 'H' },
    ...['H2a', 'H2b', 'H3a', 'H3b', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b'].map((id) => ({ id, el: 'H' })),
    { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' }, { id: 'Hw3', el: 'H' },
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
    { a: 'C1', b: 'N', o: 2 }, { a: 'N', b: 'C2', o: 0 }, { a: 'N', b: 'Oo', o: 1 }, { a: 'Oo', b: 'Ho', o: 1 }, { a: 'N', b: 'Ho', o: 0 },
    ...['2', '3', '4', '5', '6'].flatMap((k) => [{ a: 'C' + k, b: 'H' + k + 'a', o: 1 }, { a: 'C' + k, b: 'H' + k + 'b', o: 1 }]),
    { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'Ow', b: 'Hw3', o: 1 }, { a: 'Oo', b: 'Hw3', o: 0 }, { a: 'C1', b: 'Ow', o: 0 },
    { a: 'Oo', b: 'Hw1', o: 0 }, { a: 'Oo', b: 'Hw2', o: 0 },
  ],
  lps: [
    { id: 'nA', atom: 'N', opp: ['C1', 'Oo'] }, { id: 'nB', atom: 'N', opp: ['C1', 'C2'], on: 0 }, { id: 'nC', atom: 'N', perp: ['C1', 'C2'], on: 0 },
    { id: 'oo1', atom: 'Oo', away: 'N', ang: 70.5, az: 120, ref: 'Ho' }, { id: 'oo2', atom: 'Oo', toward: 'Hw3' }, { id: 'ooN', atom: 'Oo', toward: 'N', on: 0 },
    { id: 'owA', atom: 'Ow', opp: ['Hw1', 'Hw2', 'Hw3'] }, { id: 'owB', atom: 'Ow', toward: 'Hw3', on: 0 }, { id: 'owC', atom: 'Ow', toward: 'Hw1', on: 0 },
  ],
  orbitals: [
    {
      id: 'mig',
      lobes: [{ between: ['C1', 'C2'], w: 0.5, ph: 1 }, { at: 'N', away: 'Oo', len: 0.85, w: 0.52, ph: 1 }, { at: 'Oo', away: 'N', len: 0.55, w: 0.4, ph: -1 }],
      nodes: [{ between: ['N', 'Oo'], f: 0.45, r: 0.6 }],
    },
    {
      id: 'add',
      lobes: [{ at: 'Ow', toward: 'C1', len: 0.85, w: 0.52, ph: 1 }, { at: 'C1', toward: 'Ow', len: 0.95, w: 0.58, ph: 1 }, { at: 'N', par: ['C1', 'Ow'], len: 0.6, w: 0.42, ph: -1 }],
      nodes: [{ between: ['C1', 'N'], f: 0.5, r: 0.55 }],
    },
  ],
  arrows: [
    { id: 'p1', from: { lp: 'oo2' }, to: { atom: 'Hw3' } },
    { id: 'p2', from: { bond: ['Ow', 'Hw3'] }, to: { atom: 'Ow' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'm1', from: { bond: ['C1', 'C2'] }, to: { bond: ['N', 'C2'] }, side: [0, 1, 0], bend: 0.5 },
    { id: 'm2', from: { bond: ['N', 'Oo'] }, to: { atom: 'Oo' }, side: [0, 1, 0], bend: 0.4 },
    { id: 'm3', from: { lp: 'nA' }, to: { bond: ['C1', 'N'] }, side: [0, 1, 0], bend: 0.4 },
    { id: 'a1', from: { lp: 'owB' }, to: { atom: 'C1' } },
    { id: 'a2', from: { bond: ['C1', 'N'] }, to: { atom: 'N' }, side: [0, 1, 0], bend: 0.4 },
    { id: 'r1', from: { lp: 'nB' }, to: { atom: 'Ho' } },
    { id: 'r2', from: { bond: ['Oo', 'Ho'] }, to: { atom: 'Oo' }, side: [0, 1, 0], bend: 0.4 },
    { id: 'r3', from: { lp: 'ooN' }, to: { atom: 'Hw1' } },
    { id: 'r4', from: { bond: ['Ow', 'Hw1'] }, to: { atom: 'Ow' }, side: [1, 0, 0], bend: 0.4 },
    { id: 't1', from: { lp: 'oo2' }, to: { atom: 'Hw2' } },
    { id: 't2', from: { bond: ['Ow', 'Hw2'] }, to: { bond: ['C1', 'Ow'] }, side: [0, 1, 0], bend: 0.4 },
    { id: 't3', from: { bond: ['C1', 'N'] }, to: { atom: 'N' }, side: [0, 1, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '环己酮肟 + H₃O⁺（Reactants）', pos: F[0], q: { Ow: '+' }, arrows: ['p1', 'p2'], ep: 0,
      text: '强酸先使肟的 OH 质子化，把差的离去基团 HO⁻ 变成好的离去基团 H₂O。',
    },
    {
      title: '过渡态 1（TS1‡，质子化）', ts: true, pos: F[1], bonds: { 'Oo-Hw3': 0.5, 'Ow-Hw3': 0.5 }, lp: { oo2: 0.5, owB: 0.5 }, q: { Oo: 'δ+', Ow: 'δ+' }, arrows: ['p1', 'p2'], ep: 0.08,
      text: '快速、可逆的质子转移。',
    },
    {
      title: 'O-质子化的肟', pos: F[2], bonds: { 'Oo-Hw3': 1, 'Ow-Hw3': 0 }, lp: { oo2: 0, owB: 1 }, lpSpec: { owB: { away: 'Hw1', ang: 109.5, az: 180, ref: 'Hw2' } }, q: { Oo: '+' }, arrows: ['m1', 'm2', 'm3'], orbs: ['mig'], ep: 0.16,
      text: '与 N–O 键反式（anti）的环碳 C2 带着电子对迁移到 N 上，同时水离去（协同）。N 的孤对电子形成 C≡N⁺ 的第三根键。',
      orb: 'C1–C2 σ 键与 N–O σ* 反式共平面：C2 从背面进入 N，N–O 键断裂。所以只有与离去基团反式的基团迁移（立体专一）。',
    },
    {
      title: '过渡态 2（TS2‡，迁移与失水协同，决速步）', ts: true, pos: F[3], bonds: { 'C1-C2': 0.5, 'N-C2': 0.5, 'N-Oo': 0.5, 'C1-N': 2.5 }, lp: { nA: 0.5, ooN: 0.5 }, q: { N: 'δ+', Oo: 'δ+' }, arrows: ['m1', 'm2', 'm3'], orbs: ['mig'], ep: 0.32,
      text: '六元环扩成含 N 的七元环。迁移碳的构型保持。',
    },
    {
      title: '腈鎓离子（Nitrilium ion）', pos: F[4], bonds: { 'C1-C2': 0, 'N-C2': 1, 'N-Oo': 0, 'C1-N': 3 }, lp: { nA: 0, ooN: 1 }, lpSpec: { oo1: { tet: ['Ho', 'Hw3'], k: 0 }, ooN: { tet: ['Ho', 'Hw3'], k: 1 } }, q: { N: '+' }, arrows: ['a1', 'a2'], orbs: ['add'], ep: 0.46,
      text: '得到环状腈鎓离子 C≡N⁺（在七元环中被迫弯曲，图中为示意）。水进攻缺电子的 C1。',
      orb: '水的孤对电子（HOMO）与 C≡N⁺ 的 π*（LUMO）在 C1 上的大叶同相重叠。',
    },
    {
      title: '过渡态 3（TS3‡，水加成）', ts: true, pos: F[5], bonds: { 'C1-Ow': 0.5, 'C1-N': 2.5 }, lp: { owB: 0.5, nB: 0.5 }, lpSpec: { owB: { toward: 'C1' }, oo1: { tet: ['Ho', 'Hw3'], k: 0 }, ooN: { tet: ['Ho', 'Hw3'], k: 1 } }, q: { Ow: 'δ+', N: 'δ+' }, arrows: ['a1', 'a2'], orbs: ['add'], ep: 0.56,
      text: '亲核加成。',
    },
    {
      title: '质子化的亚氨酸（Imidic acid, O–H₂⁺）', pos: F[6], bonds: { 'C1-Ow': 1, 'C1-N': 2 }, lp: { owB: 0, nB: 1 }, lpSpec: { ooN: { toward: 'Hw1' }, oo1: { opp: ['Ho', 'Hw3', 'Hw1'] } }, q: { Ow: '+' }, arrows: ['r1', 'r2', 'r3', 'r4'], ep: 0.66,
      text: '刚离去的那分子水作中转：它从 O–H₂⁺ 接过一个质子，同时把自己的一个质子交给 N（图中画成一步协同的接力转移）。',
    },
    {
      title: '过渡态 4（TS4‡，经水接力的质子转移）', ts: true, pos: F[7], bonds: { 'N-Ho': 0.5, 'Oo-Ho': 0.5, 'Oo-Hw1': 0.5, 'Ow-Hw1': 0.5 }, lp: { nB: 0.5, ooN: 0.5, oo2: 0.5, owC: 0.5 }, lpSpec: { ooN: { toward: 'Hw1' }, oo2: { toward: 'Ho' }, oo1: { opp: ['Ho', 'Hw3', 'Hw1'] } }, q: { Ow: 'δ+', N: 'δ+' }, arrows: ['r1', 'r2', 'r3', 'r4'], ep: 0.74,
      text: '质子在 O 与 N 之间经水分子传递。',
    },
    {
      title: 'O-质子化的酰胺（C=N⁺H）', pos: F[8], bonds: { 'N-Ho': 1, 'Oo-Ho': 0, 'Oo-Hw1': 1, 'Ow-Hw1': 0 }, lp: { nB: 0, ooN: 0, oo2: 1, owC: 1 }, lpSpec: { oo1: { tet: ['Hw1', 'Hw3'], k: 0 }, oo2: { toward: 'Hw2' }, owA: { away: 'C1', ang: 60, az: 0, ref: 'C6' }, owC: { away: 'C1', ang: 60, az: 180, ref: 'C6' } }, q: { N: '+' }, arrows: ['t1', 't2', 't3'], ep: 0.83,
      text: '这是酰胺的 O-质子化形式（共振式之一）。水夺去 O–H 质子，得到酰胺。',
    },
    {
      title: '过渡态 5（TS5‡，去质子）', ts: true, pos: F[9], bonds: { 'Ow-Hw2': 0.5, 'Oo-Hw2': 0.5, 'C1-Ow': 1.5, 'C1-N': 1.5 }, lp: { oo2: 0.5, nC: 0.5 }, lpSpec: { oo1: { tet: ['Hw1', 'Hw3'], k: 0 }, oo2: { toward: 'Hw2' }, owA: { away: 'C1', ang: 60, az: 0, ref: 'C6' }, owC: { away: 'C1', ang: 60, az: 180, ref: 'C6' } }, q: { N: 'δ+', Oo: 'δ+' }, arrows: ['t1', 't2', 't3'], ep: 0.9,
      text: '质子转移给水。',
    },
    {
      title: 'ε-己内酰胺 + H₃O⁺（Caprolactam）', pos: F[10], bonds: { 'Ow-Hw2': 0, 'Oo-Hw2': 1, 'C1-Ow': 2, 'C1-N': 1 }, lp: { oo2: 0, nC: 1 }, lpSpec: { oo1: { opp: ['Hw1', 'Hw2', 'Hw3'] }, owA: { away: 'C1', ang: 60, az: 0, ref: 'C6' }, owC: { away: 'C1', ang: 60, az: 180, ref: 'C6' } }, q: { Oo: '+' }, ep: 1,
      text: '得到七元环内酰胺（ε-己内酰胺，尼龙-6 的单体）。H₃O⁺ 再生，酸起催化作用（实际常用浓 H₂SO₄ 或发烟硫酸，用量较大）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.4, type: 'R', label: '肟 + H₃O⁺' },
      { id: 'TS1', x: 0.08, E: 0.48, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.16, E: 0.43, type: 'I', label: 'O-质子化肟' },
      { id: 'TS2', x: 0.32, E: 0.88, type: 'TS', label: 'TS2‡（迁移，决速）' },
      { id: 'I2', x: 0.46, E: 0.62, type: 'I', label: '腈鎓离子' },
      { id: 'TS3', x: 0.56, E: 0.68, type: 'TS', label: 'TS3‡' },
      { id: 'I3', x: 0.66, E: 0.45, type: 'I', label: 'C–OH₂⁺' },
      { id: 'TS4', x: 0.74, E: 0.52, type: 'TS', label: 'TS4‡' },
      { id: 'I4', x: 0.83, E: 0.3, type: 'I', label: 'C=N⁺H' },
      { id: 'TS5', x: 0.9, E: 0.36, type: 'TS', label: 'TS5‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '己内酰胺' },
    ],
  },
  factors: [
    {
      id: 'anti', label: '肟的构型（E / Z）', def: 0,
      options: [
        { label: '对称酮肟（本例）', text: '两个 α-碳等价，只有一种产物。' },
        { label: '不对称酮肟', text: '迁移的总是与 OH 反式的那个基团，产物由肟的 E / Z 构型决定（立体专一）。强酸中肟可能先发生 E / Z 互变，得到混合物。' },
      ],
    },
    {
      id: 'act', label: '活化试剂（Activator）', def: 0,
      options: [
        { label: '浓 H₂SO₄（本例）', text: '把 OH 质子化成好的离去基团。' },
        { label: 'TsCl / PCl₅', dE: { R: 0.05, TS2: -0.12 }, text: '先把 OH 转成磺酸酯或类似的好离去基团，再在较温和条件下重排（能量为示意）。' },
      ],
    },
    {
      id: 'frag', label: '迁移基团（Migrating group）', def: 0,
      options: [
        { label: '普通烷基（本例）', text: '迁移后得到腈鎓离子，再水解成酰胺。' },
        { label: '能生成稳定碳正离子的基团（如叔烷基）', dE: { I2: -0.15 }, text: '可能发生 Beckmann 断裂：C–C 键断开生成腈和碳正离子，而不是重排（示意）。' },
      ],
    },
  ],
  caveats: [
    '七元环与环状腈鎓离子的几何为示意（真实的 C≡N⁺ 是直线形，在七元环中高度弯曲）。',
    '亚氨酸到酰胺的互变画成一个水分子接力的协同质子转移；实际也可能分两步经溶剂完成。',
    '硫酸根等反离子未画出，用 H₃O⁺ 代表酸。',
  ],
};
export default rx;
/* building blocks reused by the Schmidt reaction (same nitrilium → lactam sequence) */
export { F as BECKMANN_POS, ring as beckmannRing, N6 as BECKMANN_N6 };
