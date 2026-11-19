import type { LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, fill1, fill2, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { RING } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
/*
 * Starts from acetophenone hydrazone (formed in situ from PhCOMe + N2H4, see imine formation). Ring in the xz plane,
 * C7 (former C=O carbon) on +x, methyl C8, N1=C7, N2H2 (Hn1, Hn2). One hydroxide / water (Ow, Hw) shuttles the
 * protons: HO− removes Hn1 → water puts Hn1 on C7 (top face) → HO− removes Hn2 → N2 leaves → water puts Hn2 on
 * C7 (bottom face) → ethylbenzene + HO−.
 */
const ring: Pos = {};
for (let k = 1; k <= 6; k++) ring['C' + k] = RING.Cp(k);
for (let k = 2; k <= 6; k++) ring['H' + k] = vfrom(RING.Cp(k), RING.rh(k), 1.08);
const C7: Vec3 = vfrom(ring.C1, [1, 0, 0], 1.49);
const last: Record<string, Vec3[]> = {};
const methyl = (C: Vec3, from: Vec3): Pos => {
  const d = vnorm(vsub(C, from));
  let best = tet3(d, Y, 0);
  if (last.m) {
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const t = tet3(d, Y, r);
      const sc = t.reduce((s, x, i) => s + vdot(x, last.m[i]), 0);
      if (sc > bs) [bs, best] = [sc, t];
    }
  }
  last.m = best;
  return { Hm1: vfrom(C, best[0], 1.09), Hm2: vfrom(C, best[1], 1.09), Hm3: vfrom(C, best[2], 1.09) };
};
const dC8 = vnorm([0.5, 0, -0.866]);
const dN1 = vnorm([0.5, 0, 0.866]);
/* sp2 C7 (hydrazone / anion / carbanion): C1, C8, X in the ring plane; sp3 C7: extra H on top (+y) or bottom */
function core(sp3: number, x: 'N' | 'H'): Pos {
  const pyr = (d: Vec3) => vnorm(vadd(d, vmul(Y, -0.34 * sp3)));
  const C8 = vfrom(C7, pyr(dC8), 1.51);
  const p: Pos = { C7, C8, ...methyl(C8, C7) };
  if (x === 'N') p.N1 = vfrom(C7, pyr(dN1), sp3 ? 1.47 : 1.3);
  return p;
}
/* water / hydroxide: O at `O`, Hw pointing along `hw`; second H (shuttled one) set separately */
const F: Pos[] = [];
/* hydrazone: N1=C7, N2 anti to the ring side; N2–Hn1 points away (+x), N2–Hn2 toward +z */
const hyd = core(0, 'N');
hyd.N2 = vfrom(hyd.N1, bent(vnorm(vsub(C7, hyd.N1)), [1, 0, 0], 117), 1.38);
/* NH2 hydrogens in the molecular (xz) plane at ±120° from N2→N1 */
const rotY = (v: Vec3, deg: number): Vec3 => {
  const a = (deg * Math.PI) / 180;
  return [v[0] * Math.cos(a) + v[2] * Math.sin(a), v[1], -v[0] * Math.sin(a) + v[2] * Math.cos(a)];
};
const nH = (N2: Vec3, N1: Vec3) => {
  const back = vnorm(vsub(N1, N2));
  const a = rotY(back, 120);
  const b = rotY(back, -120);
  return a[0] > b[0] ? [a, b] : [b, a]; /* Hn1 the one pointing further out (+x) */
};
const [dHn1, dHn2] = nH(hyd.N2, hyd.N1);
const OWnear1 = vfrom(hyd.N2, dHn1, 2.75);
F[0] = { ...ring, ...hyd, Hn1: vfrom(hyd.N2, dHn1, 1.01), Hn2: vfrom(hyd.N2, dHn2, 1.01), Ow: vfrom(hyd.N2, dHn1, 3.3), Hw: vfrom(vfrom(hyd.N2, dHn1, 3.3), [0.3, 0.9, 0.3], 0.97) };
/* k2: hydrazone anion + water (Hn1 now on Ow) */
const OW2 = vadd(OWnear1, [0, 1.3, 0]);
F[2] = { ...F[0], Ow: OW2, Hn1: vfrom(OW2, vsub(F[0].N2, OW2), 0.98), Hw: vfrom(OW2, [0.3, 0.9, 0.3], 0.97) };
F[1] = { ...F[0], Ow: vlerp(F[0].Ow, OWnear1, 0.6), Hn1: vfrom(hyd.N2, dHn1, 1.35), Hw: vfrom(vlerp(F[0].Ow, OWnear1, 0.6), [0.3, 0.9, 0.3], 0.97) };
/* k4: diazene Ph–C7H(Me)–N1=N2–H2 (Hn1 on C7, top face) + HO− above */
const dz = core(1, 'N');
dz.N2 = vfrom(dz.N1, bent(vnorm(vsub(C7, dz.N1)), [1, 0, 0], 112), 1.25);
const dTop = fill1(C7, ring.C1, dz.C8, dz.N1);
const OWtop = vfrom(C7, dTop, 3.2);
F[4] = { ...ring, ...dz, Hn1: vfrom(C7, dTop, 1.1), Hn2: vfrom(dz.N2, bent(vnorm(vsub(dz.N1, dz.N2)), [-0.3, 0, 1], 108), 1.03), Ow: OWtop, Hw: vfrom(OWtop, [0.4, 0.8, 0.4], 0.97) };
/* k3: TS — water above C7 handing Hn1 down */
const OWtopTS = vfrom(C7, dTop, 2.6);
F[3] = { ...lerpAll(F[2], F[4], 0.5), Ow: OWtopTS, Hn1: vfrom(C7, dTop, 1.45), Hw: vfrom(OWtopTS, [0.4, 0.8, 0.4], 0.97) };
/* k6: diazenyl anion + water near N2 (Hn2 on Ow) */
const dHn2b = vnorm(vsub(F[4].Hn2, dz.N2));
const OWn2 = vfrom(dz.N2, dHn2b, 2.75);
F[6] = { ...F[4], Ow: OWn2, Hn2: vfrom(OWn2, vmul(dHn2b, -1), 0.98), Hw: vfrom(OWn2, [0.3, 0.9, 0.2], 0.97) };
F[5] = { ...F[4], Ow: vfrom(dz.N2, dHn2b, 2.55), Hn2: vfrom(dz.N2, dHn2b, 1.3), Hw: vfrom(vfrom(dz.N2, dHn2b, 2.55), [0.3, 0.9, 0.2], 0.97) };
/* k8: benzylic carbanion (planar, Hn1 in the plane where N1 was) + N2 leaving + water moving under C7 */
const ca = core(0, 'H');
const dOut = vnorm(vadd(dN1, vmul(Y, 0.9)));
const N1away = vfrom(C7, dOut, 3.4);
const OWbot = vfrom(C7, [0, -1, 0], 3.0);
F[8] = { ...ring, ...ca, Hn1: vfrom(C7, dN1, 1.09), N1: N1away, N2: vfrom(N1away, dOut, 1.1), Ow: OWbot, Hn2: vfrom(OWbot, [0, 1, 0], 0.98), Hw: vfrom(OWbot, [0.5, -0.4, 0.75], 0.97) };
F[7] = { ...lerpAll(F[6], F[8], 0.5), N1: vfrom(C7, vlerp(vnorm(vsub(dz.N1, C7)), dOut, 0.5), 2.0) };
F[7].N2 = vfrom(F[7].N1, vlerp(vnorm(vsub(dz.N2, dz.N1)), dOut, 0.5), 1.15);
F[7].Hn1 = vfrom(C7, vlerp(dTop, dN1, 0.5), 1.1);
{
  /* the water dips below the ring plane on its way under C7 */
  const Ow = vadd(vlerp(OWn2, OWbot, 0.5), [0, -1.4, 0]);
  F[7].Ow = Ow;
  F[7].Hn2 = vfrom(Ow, vsub(C7, Ow), 0.98);
  F[7].Hw = vfrom(Ow, [0.5, -0.6, 0.6], 0.97);
}
/* k10: ethylbenzene (C7 sp3: Hn1 top-front, Hn2 bottom) + HO− */
const eb = core(0, 'H');
{
  const [up, dn] = (() => {
    const [a, b] = fill2(C7, ring.C1, eb.C8);
    return a[1] > b[1] ? [a, b] : [b, a];
  })();
  F[10] = { ...ring, ...eb, Hn1: vfrom(C7, up, 1.09), Hn2: vfrom(C7, dn, 1.09), N1: vfrom(C7, dOut, 4.4), N2: vfrom(vfrom(C7, dOut, 4.4), dOut, 1.1), Ow: vfrom(C7, dn, 3.2), Hw: vfrom(vfrom(C7, dn, 3.2), [0.5, -0.4, 0.75], 0.97) };
  F[9] = { ...lerpAll(F[8], F[10], 0.5), Hn2: vfrom(C7, dn, 1.45), Ow: vfrom(C7, dn, 2.55) };
  F[9].Hw = vfrom(F[9].Ow, [0.5, -0.4, 0.75], 0.97);
}
function lerpAll(A: Pos, B: Pos, t: number): Pos {
  return Object.fromEntries(Object.keys(A).map((k) => [k, vlerp(A[k], B[k], t)]));
}
/* keep the methyl hydrogens consistent in interpolated frames */
for (const k of [1, 3, 5, 7, 9]) Object.assign(F[k], methyl(F[k].C8, C7));

const OH3: Record<string, LpMode> = { ow1: { away: 'Hw', ang: 70.5, az: 0 }, ow2: { away: 'Hw', ang: 70.5, az: 120 }, ow3: { away: 'Hw', ang: 70.5, az: 240 } };
const rx: Reaction = {
  id: 'wolff-kishner',
  module: 'reduction',
  netCharge: -1,
  equation: '苯乙酮 + N₂H₄ →（腙）→（KOH，二甘醇，约 200 °C，黄鸣龙改良）乙苯 + N₂（图中从腙开始）',
  view: { target: [2.4, 0.3, 0.6], dir: [0.2, 0.55, 0.81], dist: 17 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'C8'].map((id) => ({ id, el: 'C' })), ...['H2', 'H3', 'H4', 'H5', 'H6', 'Hm1', 'Hm2', 'Hm3'].map((id) => ({ id, el: 'H' })),
    { id: 'N1', el: 'N' }, { id: 'N2', el: 'N' }, { id: 'Hn1', el: 'H' }, { id: 'Hn2', el: 'H' }, { id: 'Ow', el: 'O' }, { id: 'Hw', el: 'H' },
  ],
  bonds: [
    ...RING.ringBonds([2, 1, 2, 1, 2, 1]), ...[2, 3, 4, 5, 6].map((k) => ({ a: 'C' + k, b: 'H' + k, o: 1 })),
    { a: 'C1', b: 'C7', o: 1 }, { a: 'C7', b: 'C8', o: 1 }, ...['Hm1', 'Hm2', 'Hm3'].map((h) => ({ a: 'C8', b: h, o: 1 })),
    { a: 'C7', b: 'N1', o: 2, ref: 'C1' }, { a: 'N1', b: 'N2', o: 1 }, { a: 'N2', b: 'Hn1', o: 1 }, { a: 'N2', b: 'Hn2', o: 1 }, { a: 'Ow', b: 'Hw', o: 1 },
    { a: 'Ow', b: 'Hn1', o: 0 }, { a: 'C7', b: 'Hn1', o: 0 }, { a: 'Ow', b: 'Hn2', o: 0 }, { a: 'C7', b: 'Hn2', o: 0 },
  ],
  centers: { ring: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'] },
  lps: [
    { id: 'n1', atom: 'N1', opp: ['C7', 'N2'] },
    { id: 'n2a', atom: 'N2', opp: ['N1', 'Hn1', 'Hn2'] }, { id: 'n2b', atom: 'N2', toward: 'Hn1', on: 0 },
    { id: 'c7', atom: 'C7', dir: [0, -1, 0], on: 0 },
    { id: 'ow1', atom: 'Ow', away: 'Hw', ang: 70.5, az: 0 }, { id: 'ow2', atom: 'Ow', away: 'Hw', ang: 70.5, az: 120 }, { id: 'ow3', atom: 'Ow', away: 'Hw', ang: 70.5, az: 240 },
  ],
  orbitals: [
    {
      /* benzylic carbanion: the lone pair sits in a p orbital conjugated with the ring π system */
      id: 'carb',
      lobes: [
        { at: 'C7', dir: [0, 1, 0], len: 1.0, w: 0.58, ph: 1 }, { at: 'C7', dir: [0, -1, 0], len: 1.0, w: 0.58, ph: -1 },
        { at: 'C2', dir: [0, 1, 0], len: 0.6, w: 0.4, ph: -1 }, { at: 'C2', dir: [0, -1, 0], len: 0.6, w: 0.4, ph: 1 },
        { at: 'C6', dir: [0, 1, 0], len: 0.6, w: 0.4, ph: -1 }, { at: 'C6', dir: [0, -1, 0], len: 0.6, w: 0.4, ph: 1 },
        { at: 'C4', dir: [0, 1, 0], len: 0.6, w: 0.4, ph: 1 }, { at: 'C4', dir: [0, -1, 0], len: 0.6, w: 0.4, ph: -1 },
      ],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'ow1' }, to: { atom: 'Hn1' }, side: [0, 1, 0] },
    { id: 'a2', from: { bond: ['N2', 'Hn1'] }, to: { atom: 'N2' }, side: [0, 1, 0], bend: 0.45 },
    { id: 'b1', from: { lp: 'n2b' }, to: { bond: ['N1', 'N2'] }, side: [0, 1, 0] },
    { id: 'b2', from: { bond: ['C7', 'N1'] }, to: { bond: ['C7', 'Hn1'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'b3', from: { bond: ['Ow', 'Hn1'] }, to: { atom: 'Ow' }, side: [1, 0, 0], bend: 0.45 },
    { id: 'c1', from: { lp: 'ow1' }, to: { atom: 'Hn2' }, side: [0, 1, 0] },
    { id: 'c2', from: { bond: ['N2', 'Hn2'] }, to: { atom: 'N2' }, side: [0, 1, 0], bend: 0.45 },
    { id: 'd1', from: { lp: 'n2b' }, to: { bond: ['N1', 'N2'] }, side: [0, 1, 0] },
    { id: 'd2', from: { bond: ['C7', 'N1'] }, to: { atom: 'C7' }, side: [0, 0, 1], bend: 0.45 },
    { id: 'e1', from: { lp: 'c7' }, to: { atom: 'Hn2' }, side: [1, 0, 0] },
    { id: 'e2', from: { bond: ['Ow', 'Hn2'] }, to: { atom: 'Ow' }, side: [1, 0, 0], bend: 0.45 },
  ],
  keyframes: [
    { title: '苯乙酮腙 + HO⁻', pos: F[0], lpSpec: OH3, q: { Ow: '−' }, arrows: ['a1', 'a2'], ep: 0, text: '酮先与肼缩合成腙（与亚胺生成相同，见相关反应）。强碱、高温（二甘醇中约 200 °C）下，HO⁻ 夺取 N–H 质子。' },
    { title: '过渡态 1（TS1‡，N–H 去质子）', ts: true, pos: F[1], bonds: { 'N2-Hn1': 0.5, 'Ow-Hn1': 0.5 }, lp: { ow1: 0.5, n2b: 0.5 }, lpSpec: OH3, q: { Ow: 'δ−', N2: 'δ−' }, arrows: ['a1', 'a2'], ep: 0.08, text: '质子转移给 HO⁻。' },
    { title: '腙负离子 + H₂O', pos: F[2], bonds: { 'N2-Hn1': 0, 'Ow-Hn1': 1 }, lp: { ow1: 0, n2b: 1 }, lpSpec: { ow2: { tet: ['Hw', 'Hn1'], k: 0 }, ow3: { tet: ['Hw', 'Hn1'], k: 1 } }, q: { N2: '−' }, arrows: ['b1', 'b2', 'b3'], ep: 0.18, text: '负电荷离域在 N2 和 C7 上（氮杂烯醇负离子）。水在碳上把它质子化。' },
    { title: '过渡态 2（TS2‡，碳上质子化）', ts: true, pos: F[3], bonds: { 'C7-Hn1': 0.5, 'Ow-Hn1': 0.5, 'C7-N1': 1.5, 'N1-N2': 1.5 }, lp: { n2b: 0.5, ow1: 0.5 }, lpSpec: { ow2: { tet: ['Hw', 'Hn1'], k: 0 }, ow3: { tet: ['Hw', 'Hn1'], k: 1 } }, q: { N2: 'δ−', Ow: 'δ−' }, arrows: ['b1', 'b2', 'b3'], ep: 0.3, text: 'C–H 键形成，N=N 双键形成。' },
    { title: '二氮烯（Diazene）+ HO⁻', pos: F[4], bonds: { 'C7-Hn1': 1, 'Ow-Hn1': 0, 'C7-N1': 1, 'N1-N2': 2 }, lp: { n2b: 0, ow1: 1 }, lpSpec: OH3, q: { Ow: '−' }, arrows: ['c1', 'c2'], ep: 0.42, text: '烷基二氮烯 R–N=N–H 不稳定，N–H 再次被 HO⁻ 夺走。' },
    { title: '过渡态 3（TS3‡，N–H 去质子）', ts: true, pos: F[5], bonds: { 'N2-Hn2': 0.5, 'Ow-Hn2': 0.5 }, lp: { ow1: 0.5, n2b: 0.5 }, lpSpec: OH3, q: { Ow: 'δ−', N2: 'δ−' }, arrows: ['c1', 'c2'], ep: 0.52, text: '第二次去质子。' },
    { title: '二氮烯负离子 + H₂O', pos: F[6], bonds: { 'N2-Hn2': 0, 'Ow-Hn2': 1 }, lp: { ow1: 0, n2b: 1 }, lpSpec: { ow2: { tet: ['Hw', 'Hn2'], k: 0 }, ow3: { tet: ['Hw', 'Hn2'], k: 1 } }, q: { N2: '−' }, arrows: ['d1', 'd2'], ep: 0.62, text: 'R–N=N⁻ 放出 N₂：生成极稳定的 N₂ 是整个反应的驱动力。' },
    {
      title: '过渡态 4（TS4‡，失去 N₂，决速）', ts: true, pos: F[7], bonds: { 'C7-N1': 0.5, 'N1-N2': 2.5 }, lp: { n2b: 0.5, c7: 0.5 }, lpSpec: { ow2: { tet: ['Hw', 'Hn2'], k: 0 }, ow3: { tet: ['Hw', 'Hn2'], k: 1 } }, q: { N2: 'δ−', C7: 'δ−' }, arrows: ['d1', 'd2'], orbs: ['carb'], ep: 0.74,
      text: 'C–N 键断裂，N≡N 形成，碳上留下一对电子（决速步的判断待核实）。',
      orb: '离去后碳负离子的孤对电子位于与苯环共轭的 p 轨道中（苄基负离子，定性示意）：苯基使这一步更容易，所以芳基酮反应较快。',
    },
    { title: '苄基碳负离子 + N₂', pos: F[8], bonds: { 'C7-N1': 0, 'N1-N2': 3 }, lp: { n2b: 0, c7: 1 }, lpSpec: { ow2: { tet: ['Hw', 'Hn2'], k: 0 }, ow3: { tet: ['Hw', 'Hn2'], k: 1 } }, q: { C7: '−' }, arrows: ['e1', 'e2'], orbs: ['carb'], ep: 0.84, text: '碳负离子立即被水质子化。' },
    { title: '过渡态 5（TS5‡，质子化）', ts: true, pos: F[9], bonds: { 'C7-Hn2': 0.5, 'Ow-Hn2': 0.5 }, lp: { c7: 0.5, ow1: 0.5 }, lpSpec: { ow2: { tet: ['Hw', 'Hn2'], k: 0 }, ow3: { tet: ['Hw', 'Hn2'], k: 1 } }, q: { C7: 'δ−', Ow: 'δ−' }, arrows: ['e1', 'e2'], ep: 0.92, text: '第二个 C–H 键形成。' },
    { title: '乙苯 + N₂ + HO⁻', pos: F[10], bonds: { 'C7-Hn2': 1, 'Ow-Hn2': 0 }, lp: { c7: 0, ow1: 1 }, lpSpec: OH3, q: { Ow: '−' }, ep: 1, text: 'C=O 变成 CH₂：Wolff–Kishner 还原。HO⁻ 再生；在强碱中进行，适合对酸敏感的底物（与 Clemmensen 互补）。' },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.55, type: 'R', label: '腙 + HO⁻' },
      { id: 'TS1', x: 0.08, E: 0.62, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.18, E: 0.58, type: 'I', label: '腙负离子' },
      { id: 'TS2', x: 0.3, E: 0.72, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.42, E: 0.5, type: 'I', label: '二氮烯' },
      { id: 'TS3', x: 0.52, E: 0.58, type: 'TS', label: 'TS3‡' },
      { id: 'I3', x: 0.62, E: 0.55, type: 'I', label: '二氮烯负离子' },
      { id: 'TS4', x: 0.74, E: 0.78, type: 'TS', label: 'TS4‡（失 N₂，决速，待核实）' },
      { id: 'I4', x: 0.84, E: 0.4, type: 'I', label: '碳负离子' },
      { id: 'TS5', x: 0.92, E: 0.45, type: 'TS', label: 'TS5‡' },
      { id: 'P', x: 1, E: 0.05, type: 'P', label: '烷烃 + N₂' },
    ],
  },
  factors: [
    {
      id: 'cond', label: '条件（Conditions）', def: 0,
      options: [
        { label: 'KOH / 二甘醇 约 200 °C（黄鸣龙改良，本例）', text: '一锅法：先在较低温度生成腙，再蒸出水升温到约 200 °C 完成还原；比原始的封管方法方便得多。' },
        { label: 't-BuOK / DMSO，室温', dE: { TS4: -0.15 }, text: '更强的碱使去质子化更容易，可在室温进行（示意）。' },
      ],
    },
    {
      id: 'cmp', label: '对照：Clemmensen（Comparison）', def: 0,
      options: [
        { label: 'Wolff–Kishner（强碱）', text: '适合对酸敏感、但耐碱的底物。' },
        { label: 'Clemmensen（强酸、Zn(Hg)）', text: '适合对碱敏感、但耐酸的底物；机理不同且仍有争议。', jump: 'clemmensen' },
        { label: '腙的生成', text: '酮与肼缩合的机理与亚胺生成相同。', jump: 'imine' },
      ],
    },
  ],
  caveats: [
    '从腙开始画；溶剂二甘醇只画出一个水 / 氢氧根分子作为质子穿梭体。',
    '各质子转移步骤画成直接转移；离去的 N₂ 画在远处。',
  ],
};
export default rx;
