import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, fill2, tet3, vadd, vcross, vdot, vfrom, vlen, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Z: Vec3 = [0, 0, 1];
const O0: Vec3 = [0, 0, 0];
/* benzaldehyde in the xy plane: carbonyl C (Cc) at the origin, O along +y, phenyl lower left, H lower right */
const sO: Vec3 = [0, 1, 0];
const sM = vnorm([-0.866, -0.5, 0]);
const sE = vnorm([0.866, -0.5, 0]);
/* stage A: the first MeOH adds from +z; tA bends a trigonal direction toward the tetrahedral position */
const tA = (s: Vec3, m: number) => vnorm(vlerp(s, vsub(vmul(s, 0.943), vmul(Z, 1 / 3)), m));
/* hemiacetal directions; dW = C–OH direction (the water leaves along it, the second MeOH adds along it) */
const dW = tA(sO, 1);
const ePh = tA(sM, 1);
const eH = tA(sE, 1);
/* stage B: the oxocarbenium is planar perpendicular to dW */
const pB = (e: Vec3) => vnorm(vadd(e, vmul(dW, 1 / 3)));
const tB = (e: Vec3, m: number) => {
  const p = pB(e);
  return vnorm(vlerp(p, vsub(vmul(p, 0.943), vmul(dW, 1 / 3)), m));
};

/** phenyl attached to Cc along d, ring plane perpendicular to N */
function phenyl(d: Vec3, N: Vec3): Pos {
  const n = vnorm(vcross(N, d));
  const Ci = vfrom(O0, d, 1.49);
  const Cr = vfrom(Ci, d, 1.39);
  const o: Pos = {};
  for (let k = 0; k < 6; k++) {
    const th = k * 60 * D2R;
    const r = vnorm(vadd(vmul(d, -Math.cos(th)), vmul(n, Math.sin(th))));
    o['Cr' + (k + 1)] = vfrom(Cr, r, 1.39);
    if (k) o['Hr' + (k + 1)] = vfrom(Cr, r, 2.47);
  }
  return o;
}
/** MeOH oxygen Oa / Ob at O bonded (or about to bond) to Cc: methyl in the given plane direction, OH proton in the free slot */
function meoh(O: Vec3, side: Vec3, ids: [string, string, string, string, string, string], lowSide: Vec3): Pos {
  const u = vnorm(vsub(O, O0));
  const cd = vnorm(vadd(vmul(u, 0.5), vmul(side, 0.866)));
  const C = vfrom(O, cd, 1.43);
  const [a, b] = fill2(O, O0, C);
  const hd = vdot(a, lowSide) > vdot(b, lowSide) ? a : b;
  const o: Pos = { [ids[0]]: O, [ids[1]]: C, [ids[5]]: vfrom(O, hd, 0.97) };
  tet3(cd, u, 60).forEach((h, k) => (o[ids[2 + k]] = vfrom(C, h, 1.09)));
  return o;
}
const MA: [string, string, string, string, string, string] = ['Oa', 'Ca', 'Ha1', 'Ha2', 'Ha3', 'Hao'];
const MB: [string, string, string, string, string, string] = ['Ob', 'Cb', 'Hb1', 'Hb2', 'Hb3', 'Hbo'];
const Xm: Vec3 = [-1, 0, 0];
/** stage A frame: m = sp3 character at Cc, dO = C–O length, dA = Cc···Oa distance */
function stageA(m: number, dO: number, dA: number, jm: number): Pos {
  const Oc = vfrom(O0, tA(sO, m), dO);
  const jdir = vnorm(vlerp(vnorm([0.866, 0.5, 0]), vnorm(vadd(vmul(dW, 0.333), vmul(X, 0.943))), jm));
  const Oa = vfrom(O0, Z, dA);
  return { Cc: O0, Oc, Hc: vfrom(O0, tA(sE, m), 1.1), ...phenyl(tA(sM, m), Z), ...meoh(Oa, X, MA, [0, 1, 0.3]), J1: vfrom(Oc, jdir, 0.98) };
}
/** stage B frame: m = sp3 character at Cc in the dW-axis frame */
function stageB(m: number, N: Vec3): Pos {
  const Oa = vfrom(O0, tB(Z, m), m > 0.5 ? 1.42 : 1.29);
  const o: Pos = { Cc: O0, Hc: vfrom(O0, tB(eH, m), 1.1), ...phenyl(tB(ePh, m), N) };
  const ma = meoh(Oa, X, MA, [0, 1, 0.3]);
  delete ma.Hao;
  return { ...o, ...ma };
}
/** hemiacetal OH / OH2+ oxygen Oc along dW */
const OcH = vfrom(O0, dW, 1.42);
const jSp3 = vnorm(vadd(vmul(dW, 0.333), vmul(X, 0.943)));
const J1h = vfrom(OcH, jSp3, 0.98);
const [lpA, lpB] = fill2(OcH, O0, J1h);
const lpOc = lpA[2] < lpB[2] ? lpB : lpA; // free lone pair on the hemiacetal OH, pointing to the front

/* ---------- the shuttle O1 (H3O+ / H2O), its hydrogens J2, J3 kept consistent from frame to frame ---------- */
let prev: Pos | null = null;
function shuttle(O: Vec3, extra: { id: string; dir: Vec3 } | null, lpToward?: Vec3): Pos {
  const axis = extra ? vmul(extra.dir, -1) : lpToward ? vmul(lpToward, -1) : [0, 0, -1] as Vec3;
  const t = tet3(axis, Z, 0);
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
  if (extra) o[extra.id] = vfrom(O, extra.dir, 0.98);
  prev = o;
  return o;
}
/* MeOH(b) parked, then approaching along dW */
const parkB = (d: number, k = 1): Pos => meoh(vadd(vfrom(O0, dW, d), vmul([-3.2, 0.6, -2.0], k)), Xm, MB, [0, 0.2, 1]);
const mbAt = (d: number): Pos => meoh(vfrom(O0, dW, d), Xm, MB, [0, 0.2, 1]);

const F: Pos[] = [];
/* phenyl ring plane normal: Z while benzaldehyde / the stage-A cation is planar, −dW for the oxocarbenium; it turns gradually in the sp3 hemiacetal */
const NB = vmul(dW, -1);
const Nt = (t: number): Vec3 => vnorm(vlerp(Z, NB, t));
const dLP = vnorm([0.866, 0.5, 0]);
/* 0 R: H3O+ next to the carbonyl O */
let a0 = stageA(0, 1.22, 3.3, 0);
const Oc0 = a0.Oc;
F.push({ ...a0, J1: vfrom(Oc0, dLP, 1.62), ...shuttle(vfrom(Oc0, dLP, 2.6), { id: 'J1', dir: vmul(dLP, -1) }), ...parkB(4.6) });
/* 1 TS1 proton transfer */
a0 = stageA(0, 1.25, 3.3, 0);
F.push({ ...a0, J1: vfrom(a0.Oc, dLP, 1.22), ...shuttle(vfrom(a0.Oc, dLP, 2.45), null, vmul(dLP, -1)), ...parkB(4.6) });
/* 2 I1 protonated aldehyde */
const a2 = stageA(0, 1.27, 3.0, 0);
F.push({ ...a2, ...shuttle(vfrom(a2.Oc, dLP, 3.4), null, vmul(dLP, -1)), ...parkB(4.6) });
/* 3 TS2 MeOH adds */
const a3 = stageA(0.45, 1.33, 2.0, 0.45);
F.push({ ...a3, ...shuttle(vfrom(a2.Oc, dLP, 3.4), null, vmul(dLP, -1)), ...parkB(4.6) });
/* 4 I2 protonated hemiacetal (oxonium on Oa) */
const a4 = stageA(1, 1.42, 1.45, 1);
const HaoDir = vnorm(vsub(a4.Hao, a4.Oa));
F.push({ ...a4, ...shuttle(vfrom(a2.Oc, dLP, 3.4), null, vmul(dLP, -1)), ...parkB(4.6) });
/* 5 shuttle travels round (front, high) */
F.push({ ...a4, ...shuttle([1.0, 3.6, 2.6], null, vmul(HaoDir, -1)), ...parkB(4.6) });
/* 6 shuttle next to Hao */
F.push({ ...a4, ...shuttle(vfrom(a4.Oa, HaoDir, 2.62), null, vmul(HaoDir, -1)), ...parkB(4.6) });
/* 7 TS3 */
F.push({ ...a4, Hao: vfrom(a4.Oa, HaoDir, 1.24), ...shuttle(vfrom(a4.Oa, HaoDir, 2.45), null, vmul(HaoDir, -1)), ...parkB(4.6) });
/* 8 I3 hemiacetal + H3O+ */
const O1i3 = vfrom(a4.Oa, HaoDir, 3.6);
F.push({ ...a4, ...phenyl(ePh, Nt(0.25)), ...shuttle(O1i3, { id: 'Hao', dir: vmul(HaoDir, -1) }), ...parkB(4.6) });
/* 9 shuttle goes round to the OH lone pair */
const O1near = vfrom(OcH, lpOc, 2.6);
const WP9 = vadd(vlerp(O1i3, O1near, 0.5), [0, 0.8, 1.2]);
F.push({ ...a4, ...phenyl(ePh, Nt(0.5)), ...shuttle(WP9, { id: 'Hao', dir: vnorm(vsub(O1near, WP9)) }), ...parkB(4.6) });
F.push({ ...a4, ...phenyl(ePh, Nt(0.75)), ...shuttle(O1near, { id: 'Hao', dir: vmul(lpOc, -1) }), ...parkB(4.6) });
/* 11 TS4: proton to OH */
F.push({ ...a4, ...phenyl(ePh, Nt(1)), ...shuttle(vfrom(OcH, lpOc, 2.45), null, vmul(lpOc, -1)), Hao: vfrom(OcH, lpOc, 1.22), ...parkB(4.6) });
/* 12 I4: OH2+ ; phenyl may rotate freely in the sp3 hemiacetal stage */
const b1 = stageB(1, NB);
const OcI4 = OcH;
const water = (Oc: Vec3): Pos => ({ Oc, J1: vadd(Oc, vsub(J1h, OcH)), Hao: vadd(Oc, vmul(lpOc, 0.98)) });
const O1i4 = vfrom(OcH, lpOc, 3.5);
const O1far = vadd(O1i4, [0.6, 1.2, 1.6]);
F.push({ ...b1, ...water(OcI4), ...shuttle(O1i4, null, vmul(lpOc, -1)), ...parkB(4.6) });
/* 13 TS5: water leaves (rate-determining), OMe lone pair pushes in */
const b2 = stageB(0.5, NB);
F.push({ ...b2, ...water(vfrom(O0, dW, 2.1)), ...shuttle(O1far, null, vmul(lpOc, -1)), ...parkB(4.6) });
/* 14 I5: oxocarbenium + water */
const b3 = stageB(0, NB);
F.push({ ...b3, ...water(vfrom(O0, dW, 3.1)), ...shuttle(O1far, null, vmul(lpOc, -1)), ...parkB(4.6) });
/* 15 water drifts aside, MeOH(b) comes in along dW */
const wAside = vadd(vfrom(O0, dW, 3.4), [3.0, 0.8, 0.8]);
F.push({ ...b3, ...water(wAside), ...shuttle(O1far, null, vmul(lpOc, -1)), ...mbAt(3.0) });
/* 16 TS6 */
const b4 = stageB(0.5, NB);
F.push({ ...b4, ...water(wAside), ...shuttle(O1far, null, vmul(lpOc, -1)), ...mbAt(2.0) });
/* 17 I6 protonated acetal */
const b5 = stageB(1, NB);
const mb5 = mbAt(1.45);
const HboDir = vnorm(vsub(mb5.Hbo, mb5.Ob));
F.push({ ...b5, ...water(wAside), ...shuttle(O1far, null, vmul(lpOc, -1)), ...mb5 });
/* 18 shuttle (the water O1) moves next to Hbo */
F.push({ ...b5, ...water(wAside), ...shuttle(vfrom(mb5.Ob, HboDir, 2.62), null, vmul(HboDir, -1)), ...mb5 });
/* 19 TS7 */
F.push({ ...b5, ...water(wAside), ...shuttle(vfrom(mb5.Ob, HboDir, 2.45), null, vmul(HboDir, -1)), ...mb5, Hbo: vfrom(mb5.Ob, HboDir, 1.24) });
/* 20 P */
F.push({ ...b5, ...water(wAside), ...shuttle(vfrom(mb5.Ob, HboDir, 3.6), { id: 'Hbo', dir: vmul(HboDir, -1) }), ...mb5, Hbo: vfrom(mb5.Ob, HboDir, 2.62) });
void vlen;

const OA = { oaB: { tet: ['Cc', 'Ca'] as [string, string], k: 0 as const }, oaH: { tet: ['Cc', 'Ca'] as [string, string], k: 1 as const } };
const OB = { obB: { tet: ['Cc', 'Cb'] as [string, string], k: 0 as const }, obH: { tet: ['Cc', 'Cb'] as [string, string], k: 1 as const } };
const W1 = { o1a: { tet: ['J2', 'J3'] as [string, string], k: 0 as const }, o1b: { tet: ['J2', 'J3'] as [string, string], k: 1 as const } };

const rx: Reaction = {
  id: 'acetal',
  module: 'addition',
  netCharge: 1,
  equation: 'PhCHO + 2 CH₃OH ⇌（H₃O⁺ 催化）PhCH(OCH₃)₂ + H₂O',
  view: { target: [-0.6, 0.8, 0.8], dir: [0.4, -0.5, 1], dist: 22 },
  atoms: [
    { id: 'Cc', el: 'C' }, { id: 'Oc', el: 'O' }, { id: 'Hc', el: 'H' },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ id: 'Cr' + k, el: 'C' })), ...[2, 3, 4, 5, 6].map((k) => ({ id: 'Hr' + k, el: 'H' })),
    ...MA.map((id) => ({ id, el: id[0] === 'O' ? 'O' : id[0] === 'C' ? 'C' : 'H' })),
    ...MB.map((id) => ({ id, el: id[0] === 'O' ? 'O' : id[0] === 'C' ? 'C' : 'H' })),
    { id: 'O1', el: 'O' }, { id: 'J1', el: 'H' }, { id: 'J2', el: 'H' }, { id: 'J3', el: 'H' },
  ],
  bonds: [
    { a: 'Cc', b: 'Oc', o: 2 }, { a: 'Cc', b: 'Hc', o: 1 }, { a: 'Cc', b: 'Cr1', o: 1 },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ a: 'Cr' + k, b: 'Cr' + ((k % 6) + 1), o: k % 2 ? 2 : 1, ref: '@ring' })),
    ...[2, 3, 4, 5, 6].map((k) => ({ a: 'Cr' + k, b: 'Hr' + k, o: 1 })),
    { a: 'Oa', b: 'Ca', o: 1 }, { a: 'Ca', b: 'Ha1', o: 1 }, { a: 'Ca', b: 'Ha2', o: 1 }, { a: 'Ca', b: 'Ha3', o: 1 }, { a: 'Oa', b: 'Hao', o: 1 },
    { a: 'Ob', b: 'Cb', o: 1 }, { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, { a: 'Cb', b: 'Hb3', o: 1 }, { a: 'Ob', b: 'Hbo', o: 1 },
    { a: 'O1', b: 'J1', o: 1 }, { a: 'O1', b: 'J2', o: 1 }, { a: 'O1', b: 'J3', o: 1 },
    { a: 'Oc', b: 'J1', o: 0 }, { a: 'Cc', b: 'Oa', o: 0 }, { a: 'O1', b: 'Hao', o: 0 }, { a: 'Oc', b: 'Hao', o: 0 }, { a: 'Cc', b: 'Ob', o: 0 }, { a: 'O1', b: 'Hbo', o: 0 },
  ],
  centers: { ring: ['Cr1', 'Cr2', 'Cr3', 'Cr4', 'Cr5', 'Cr6'] },
  lps: [
    { id: 'oc1', atom: 'Oc', away: 'Cc', ang: 60, az: 180, ref: 'Hc' },
    { id: 'oc2', atom: 'Oc', away: 'Cc', ang: 60, az: 0, ref: 'Hc' },
    { id: 'oc3', atom: 'Oc', away: 'Cc', ang: 90, az: 90, ref: 'Hc', on: 0 },
    { id: 'oaN', atom: 'Oa', toward: 'Cc' }, { id: 'oaB', atom: 'Oa', opp: ['Ca', 'Hao', 'Cc'] }, { id: 'oaH', atom: 'Oa', toward: 'Hao', on: 0 },
    { id: 'obN', atom: 'Ob', toward: 'Cc' }, { id: 'obB', atom: 'Ob', opp: ['Cb', 'Hbo', 'Cc'] }, { id: 'obH', atom: 'Ob', toward: 'Hbo', on: 0 },
    { id: 'o1a', atom: 'O1', opp: ['J1', 'J2', 'J3'] }, { id: 'o1b', atom: 'O1', toward: 'J1', on: 0 },
  ],
  orbitals: [
    {
      id: 'pistar',
      lobes: [
        { at: 'Cc', dir: [0, 0, 1], len: 1.2, w: 0.72, ph: 1 }, { at: 'Cc', dir: [0, 0, -1], len: 1.2, w: 0.72, ph: -1 },
        { at: 'Oc', dir: [0, 0, 1], len: 0.55, w: 0.42, ph: -1 }, { at: 'Oc', dir: [0, 0, -1], len: 0.55, w: 0.42, ph: 1 },
        { at: 'Oa', toward: 'Cc', len: 1.0, w: 0.56, ph: 1 },
      ],
      nodes: [{ between: ['Cc', 'Oc'], f: 0.55, r: 0.6 }],
    },
    {
      id: 'oxo',
      lobes: [
        { at: 'Cc', dir: dW, len: 1.15, w: 0.7, ph: 1 }, { at: 'Cc', dir: vmul(dW, -1), len: 1.15, w: 0.7, ph: -1 },
        { at: 'Oa', dir: dW, len: 0.65, w: 0.45, ph: -1 }, { at: 'Oa', dir: vmul(dW, -1), len: 0.65, w: 0.45, ph: 1 },
        { at: 'Ob', toward: 'Cc', len: 1.0, w: 0.56, ph: 1 },
      ],
      nodes: [{ between: ['Cc', 'Oa'], f: 0.5, r: 0.6 }],
    },
    {
      id: 'leave',
      lobes: [{ at: 'Oa', toward: 'Cc', len: 0.85, w: 0.5, ph: 1 }, { at: 'Cc', away: 'Oc', len: 0.9, w: 0.55, ph: 1 }, { at: 'Cc', toward: 'Oc', len: 0.45, w: 0.32, ph: -1 }, { at: 'Oc', toward: 'Cc', len: 0.5, w: 0.35, ph: 1 }],
      nodes: [{ between: ['Cc', 'Oc'], f: 0.5, r: 0.55 }],
    },
  ],
  arrows: [
    { id: 'p1', from: { lp: 'oc1' }, to: { atom: 'J1' } },
    { id: 'p2', from: { bond: ['O1', 'J1'] }, to: { atom: 'O1' }, bend: 0.4 },
    { id: 'n1', from: { lp: 'oaN' }, to: { atom: 'Cc' }, side: [1, 0, 0] },
    { id: 'n2', from: { bond: ['Cc', 'Oc'] }, to: { atom: 'Oc' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'd1', from: { lp: 'o1b' }, to: { atom: 'Hao' } },
    { id: 'd2', from: { bond: ['Oa', 'Hao'] }, to: { atom: 'Oa' }, bend: 0.4 },
    { id: 'p3', from: { lp: 'oc3' }, to: { atom: 'Hao' } },
    { id: 'p4', from: { bond: ['O1', 'Hao'] }, to: { atom: 'O1' }, bend: 0.4 },
    { id: 'l1', from: { lp: 'oaH' }, to: { bond: ['Cc', 'Oa'] }, side: [1, 0, 0], bend: 0.4 },
    { id: 'l2', from: { bond: ['Cc', 'Oc'] }, to: { atom: 'Oc' }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'n3', from: { lp: 'obN' }, to: { atom: 'Cc' }, side: [-1, 0, 0] },
    { id: 'n4', from: { bond: ['Cc', 'Oa'] }, to: { atom: 'Oa' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'd3', from: { lp: 'o1b' }, to: { atom: 'Hbo' } },
    { id: 'd4', from: { bond: ['Ob', 'Hbo'] }, to: { atom: 'Ob' }, bend: 0.4 },
  ],
  keyframes: [
    {
      title: '羰基质子化（Protonation）', pos: F[0], q: { O1: '+' }, arrows: ['p1', 'p2'], ep: 0,
      text: '甲醇是弱亲核试剂，需要酸活化羰基。H₃O⁺（来自 TsOH 或 HCl 等）把质子交给苯甲醛的羰基氧。',
    },
    {
      title: '过渡态 1（TS1‡）', ts: true, pos: F[1], bonds: { 'Oc-J1': 0.5, 'O1-J1': 0.5 }, lp: { oc1: 0.5, o1b: 0.5 }, q: { Oc: 'δ+', O1: 'δ+' }, arrows: ['p1', 'p2'], ep: 0.05,
      text: '质子转移，很快。',
    },
    {
      title: '质子化的醛（Protonated aldehyde）', pos: F[2], bonds: { 'Oc-J1': 1, 'O1-J1': 0 }, lp: { oc1: 0, o1b: 1 }, lpSpec: W1, q: { Oc: '+' }, arrows: ['n1', 'n2'], orbs: ['pistar'], ep: 0.1,
      text: '质子化后羰基碳的正电性大大增强（C=O⁺H ↔ ⁺C–OH）。甲醇的氧进攻羰基碳。',
      orb: '质子化使 C=O 的 π*（LUMO）能量降低，甲醇氧的孤对电子（HOMO）与它在碳上的大叶同相重叠。',
    },
    {
      title: '过渡态 2（TS2‡，加成）', ts: true, pos: F[3], bonds: { 'Cc-Oa': 0.5, 'Cc-Oc': 1.5 }, lp: { oaN: 0.5, oc3: 0.5 }, lpSpec: W1, q: { Oa: 'δ+', Oc: 'δ+' }, arrows: ['n1', 'n2'], orbs: ['pistar'], ep: 0.17,
      text: 'C–O 键形成，羰基碳变为四面体。',
    },
    {
      title: '质子化的半缩醛', pos: F[4], bonds: { 'Cc-Oa': 1, 'Cc-Oc': 1 }, lp: { oaN: 0, oc3: 1 }, lpSpec: { ...W1, oc1: { tet: ['Cc', 'J1'], k: 0 }, oc2: { tet: ['Cc', 'J1'], k: 0 }, oc3: { tet: ['Cc', 'J1'], k: 1 } }, q: { Oa: '+' }, ep: 0.24,
      text: '新连上的 CH₃O(H)⁺ 带正电，需要失去质子。',
    },
    {
      title: '水分子绕到 O–H 旁', pos: F[5], lpSpec: { ...W1, oc2: { tet: ['Cc', 'J1'], k: 0 }, oc3: { tet: ['Cc', 'J1'], k: 1 } }, q: { Oa: '+' }, ep: 0.27,
      text: '溶液中质子经多个溶剂分子接力传递；图中用同一个水分子（O1）表示。',
    },
    {
      title: '水接近 O–H', pos: F[6], lpSpec: { ...W1, o1b: { toward: 'Hao' }, oc2: { tet: ['Cc', 'J1'], k: 0 }, oc3: { tet: ['Cc', 'J1'], k: 1 } }, q: { Oa: '+' }, arrows: ['d1', 'd2'], ep: 0.29,
      text: '水夺取 O 上的质子。',
    },
    {
      title: '过渡态 3（TS3‡）', ts: true, pos: F[7], bonds: { 'Oa-Hao': 0.5, 'O1-Hao': 0.5 }, lp: { o1b: 0.5, oaH: 0.5 }, lpSpec: { ...W1, o1b: { toward: 'Hao' }, oc2: { tet: ['Cc', 'J1'], k: 0 }, oc3: { tet: ['Cc', 'J1'], k: 1 } }, q: { Oa: 'δ+', O1: 'δ+' }, arrows: ['d1', 'd2'], ep: 0.31,
      text: '质子转移。',
    },
    {
      title: '半缩醛（Hemiacetal）', pos: F[8], bonds: { 'Oa-Hao': 0, 'O1-Hao': 1 }, lp: { o1b: 0, oaH: 1 }, lpSpec: { ...OA, o1a: { opp: ['J2', 'J3', 'Hao'] }, oc2: { tet: ['Cc', 'J1'], k: 0 }, oc3: { tet: ['Cc', 'J1'], k: 1 } }, q: { O1: '+' }, ep: 0.36,
      text: '得到半缩醛和 H₃O⁺。半缩醛一般不稳定，在酸中还会继续反应：OH 被质子化后以水的形式离去。',
    },
    {
      title: 'H₃O⁺ 绕到 OH 旁', pos: F[9], lpSpec: { ...OA, o1a: { opp: ['J2', 'J3', 'Hao'] }, oc2: { tet: ['Cc', 'J1'], k: 0 }, oc3: { tet: ['Cc', 'J1'], k: 1 } }, q: { O1: '+' }, ep: 0.4,
      text: 'H₃O⁺ 移到半缩醛 OH 的孤对电子旁。',
    },
    {
      title: 'H₃O⁺ 接近 OH', pos: F[10], lpSpec: { ...OA, o1a: { opp: ['J2', 'J3', 'Hao'] }, oc2: { tet: ['Cc', 'J1'], k: 0 }, oc3: { toward: 'Hao' } }, q: { O1: '+' }, arrows: ['p3', 'p4'], ep: 0.43,
      text: 'OH 的孤对电子夺取 H₃O⁺ 的质子，使 OH 变成好的离去基团 OH₂⁺。',
    },
    {
      title: '过渡态 4（TS4‡）', ts: true, pos: F[11], bonds: { 'Oc-Hao': 0.5, 'O1-Hao': 0.5 }, lp: { oc3: 0.5, o1b: 0.5 }, lpSpec: { ...OA, ...W1, oc2: { tet: ['Cc', 'J1'], k: 0 }, oc3: { toward: 'Hao' } }, q: { Oc: 'δ+', O1: 'δ+' }, arrows: ['p3', 'p4'], ep: 0.47,
      text: '质子转移。',
    },
    {
      title: '质子化的半缩醛 OH（–OH₂⁺）', pos: F[12], bonds: { 'Oc-Hao': 1, 'O1-Hao': 0 }, lp: { oc3: 0, o1b: 1 }, lpSpec: { ...OA, ...W1, oc2: { opp: ['Cc', 'J1', 'Hao'] } }, q: { Oc: '+' }, arrows: ['l1', 'l2'], orbs: ['leave'], ep: 0.52,
      text: 'OCH₃ 的孤对电子推入，把水挤出。',
      orb: 'OCH₃ 氧的孤对电子与 σ*(C–OH₂⁺) 同相重叠（C 与 O 之间有节面），C–O 键断裂。',
    },
    {
      title: '过渡态 5（TS5‡，失水，决速步）', ts: true, pos: F[13], bonds: { 'Cc-Oc': 0.5, 'Cc-Oa': 1.5 }, lp: { oaH: 0.5, oc1: 0.5 }, lpSpec: { ...OA, ...W1, oc2: { opp: ['Cc', 'J1', 'Hao'] }, oc1: { toward: 'Cc' } }, q: { Oa: 'δ+', Oc: 'δ+' }, arrows: ['l1', 'l2'], orbs: ['leave'], ep: 0.6,
      text: '失水生成氧鎓离子，这一步通常是决速步（存在争议：随底物和条件而变）。',
    },
    {
      title: '氧鎓离子（Oxocarbenium）+ H₂O', pos: F[14], bonds: { 'Cc-Oc': 0, 'Cc-Oa': 2 }, lp: { oaH: 0, oc1: 1 }, lpSpec: { ...W1, oc1: { tet: ['J1', 'Hao'], k: 0 }, oc2: { tet: ['J1', 'Hao'], k: 1 } }, q: { Oa: '+' }, orbs: ['oxo'], ep: 0.68,
      text: '得到共振稳定的氧鎓离子（C=O⁺CH₃ ↔ ⁺C–OCH₃），它是平面的，苯环的共轭也帮助稳定正电荷。',
      orb: '氧鎓离子的 LUMO（C=O⁺ 的 π*）在碳上系数大，第二分子甲醇从这里进攻。',
    },
    {
      title: '水离开、第二分子甲醇接近', pos: F[15], lpSpec: { ...W1, oc1: { tet: ['J1', 'Hao'], k: 0 }, oc2: { tet: ['J1', 'Hao'], k: 1 } }, q: { Oa: '+' }, arrows: ['n3', 'n4'], orbs: ['oxo'], ep: 0.73,
      text: '离去的水被大量甲醇取代；除水（分子筛、Dean–Stark）可防止逆反应。',
    },
    {
      title: '过渡态 6（TS6‡，加成）', ts: true, pos: F[16], bonds: { 'Cc-Ob': 0.5, 'Cc-Oa': 1.5 }, lp: { obN: 0.5, oaH: 0.5 }, lpSpec: { ...W1, oc1: { tet: ['J1', 'Hao'], k: 0 }, oc2: { tet: ['J1', 'Hao'], k: 1 } }, q: { Ob: 'δ+', Oa: 'δ+' }, arrows: ['n3', 'n4'], orbs: ['oxo'], ep: 0.79,
      text: '甲醇的孤对电子进攻氧鎓离子的碳。',
    },
    {
      title: '质子化的缩醛', pos: F[17], bonds: { 'Cc-Ob': 1, 'Cc-Oa': 1 }, lp: { obN: 0, oaH: 1 }, lpSpec: { ...OA, ...W1, oc1: { tet: ['J1', 'Hao'], k: 0 }, oc2: { tet: ['J1', 'Hao'], k: 1 } }, q: { Ob: '+' }, ep: 0.84,
      text: '最后一步去质子化。',
    },
    {
      title: '水接近 O–H', pos: F[18], lpSpec: { ...OA, o1b: { toward: 'Hbo' }, o1a: { opp: ['J2', 'J3', 'Hbo'] }, oc1: { tet: ['J1', 'Hao'], k: 0 }, oc2: { tet: ['J1', 'Hao'], k: 1 } }, q: { Ob: '+' }, arrows: ['d3', 'd4'], ep: 0.88,
      text: '水夺取 O 上的质子。',
    },
    {
      title: '过渡态 7（TS7‡）', ts: true, pos: F[19], bonds: { 'Ob-Hbo': 0.5, 'O1-Hbo': 0.5 }, lp: { o1b: 0.5, obH: 0.5 }, lpSpec: { ...OA, o1b: { toward: 'Hbo' }, o1a: { opp: ['J2', 'J3', 'Hbo'] }, oc1: { tet: ['J1', 'Hao'], k: 0 }, oc2: { tet: ['J1', 'Hao'], k: 1 } }, q: { Ob: 'δ+', O1: 'δ+' }, arrows: ['d3', 'd4'], ep: 0.94,
      text: '质子转移。',
    },
    {
      title: '缩醛 + H₃O⁺（Acetal）', pos: F[20], bonds: { 'Ob-Hbo': 0, 'O1-Hbo': 1 }, lp: { o1b: 0, obH: 1 }, lpSpec: { ...OA, ...OB, o1a: { opp: ['J2', 'J3', 'Hbo'] }, oc1: { tet: ['J1', 'Hao'], k: 0 }, oc2: { tet: ['J1', 'Hao'], k: 1 } }, q: { O1: '+' }, ep: 1,
      text: '得到苯甲醛二甲缩醛，H₃O⁺ 再生。每一步都可逆：除水推动缩醛生成；缩醛在稀酸水溶液中按相反顺序水解回醛（因此缩醛可作羰基保护基，在碱中稳定）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.4, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.05, E: 0.48, type: 'TS', label: '‡' },
      { id: 'I1', x: 0.1, E: 0.45, type: 'I', label: 'C=OH⁺' },
      { id: 'TS2', x: 0.17, E: 0.66, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.24, E: 0.55, type: 'I', label: '' },
      { id: 'TS3', x: 0.31, E: 0.6, type: 'TS', label: '‡' },
      { id: 'I3', x: 0.36, E: 0.38, type: 'I', label: '半缩醛' },
      { id: 'TS4', x: 0.47, E: 0.47, type: 'TS', label: '‡' },
      { id: 'I4', x: 0.52, E: 0.45, type: 'I', label: '' },
      { id: 'TS5', x: 0.6, E: 0.8, type: 'TS', label: 'TS5‡（决速）' },
      { id: 'I5', x: 0.68, E: 0.62, type: 'I', label: '氧鎓离子' },
      { id: 'TS6', x: 0.79, E: 0.68, type: 'TS', label: 'TS6‡' },
      { id: 'I6', x: 0.84, E: 0.5, type: 'I', label: '' },
      { id: 'TS7', x: 0.94, E: 0.55, type: 'TS', label: '‡' },
      { id: 'P', x: 1, E: 0.36, type: 'P', label: '缩醛' },
    ],
  },
  factors: [
    {
      id: 'water', label: '除水（Water removal）', def: 0,
      options: [
        { label: '除水（本例）', text: '不断除去生成的水，平衡移向缩醛。' },
        { label: '不除水 / 加入大量水', dE: { P: 0.15, I6: 0.08 }, text: '平衡偏向醛和醇（缩醛水解，逆反应）；缩醛在稀酸水溶液中水解即沿本图倒放（示意）。' },
      ],
    },
    {
      id: 'cat', label: '催化剂（Catalyst）', def: 0,
      options: [
        { label: '酸催化（本例）', text: '酸使羰基和 OH 都能被活化。' },
        { label: '碱 / 无酸', dE: { TS5: 0.35 }, text: '碱可以催化半缩醛生成，但 OH⁻ 不是离去基团、不能生成氧鎓离子，所以缩醛只能在酸催化下生成（示意：TS5 大幅升高）。' },
      ],
    },
    {
      id: 'diol', label: '醇（Alcohol）', def: 0,
      options: [
        { label: '2 CH₃OH（本例）', text: '分子间反应，熵不利。' },
        { label: '乙二醇（生成环状缩醛）', dE: { TS6: -0.06, P: -0.1 }, text: '第二步变成分子内成环，熵上有利，环状缩醛（1,3-二氧戊环）更易生成，是常用的羰基保护方法（示意）。' },
      ],
    },
  ],
  caveats: [
    '酸性介质中的质子转移经多个溶剂分子接力；图中用一个 H₃O⁺/H₂O（O1）绕分子移动来表示。',
    '半缩醛中间体的苯环可以自由旋转，图中在这一阶段让苯环转到与之后的氧鎓离子共轭的方向。',
  ],
};
export default rx;
