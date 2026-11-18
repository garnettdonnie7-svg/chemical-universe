import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { fill1, fill2, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { RING } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/* tunables */
const RELAY_DN = 1.9;
/*
 * Allyl phenyl ether. Benzene ring in the xz plane (normal +y), C1 at +x carries O; the allyl chain O–Ca–Cb=Cc curls
 * up over the ring so that Cc sits above the ortho carbon C2. [3,3]: O–Ca breaks, Cc–C2 forms → 6-allylcyclohexa-2,4-
 * dienone, which tautomerises (water relay below the ring) to 2-allylphenol.
 */
const { Cp, rh } = RING;
const ringC: Pos = {};
for (let k = 1; k <= 6; k++) ringC['C' + k] = Cp(k);
const ringH = (skip: number[]): Pos => {
  const o: Pos = {};
  for (let k = 2; k <= 6; k++) if (!skip.includes(k)) o['H' + k] = vfrom(Cp(k), rh(k), 1.08);
  return o;
};
const O0 = vfrom(Cp(1), rh(1), 1.37);
/* allyl positions: reactant / product (dienone) */
const AR: Pos = { Ca: [3.05, 1.35, 0.45], Cb: [2.3, 2.45, 0.95], Cc: [1.1, 2.7, 1.5] };
const [u2a, u2b] = fill2(Cp(2), Cp(1), Cp(3));
const up2 = u2a[1] > u2b[1] ? u2a : u2b;
const dn2 = u2a[1] > u2b[1] ? u2b : u2a;
const CcP = vfrom(Cp(2), up2, 1.54);
const CbP = vfrom(CcP, vnorm([1, 0.55, -0.15]), 1.5);
const CaP = vfrom(CbP, vnorm([0.5, 0.7, 0.5]), 1.34);
const AP: Pos = { Ca: CaP, Cb: CbP, Cc: CcP };
/* phenol: allyl CH2 in the ring plane at C2, chain turned up */
const dC2 = rh(2);
const CcF = vfrom(Cp(2), dC2, 1.51);
const CbF = vfrom(CcF, vnorm([0.55, 0.8, 0.2]), 1.5);
const CaF = vfrom(CbF, vnorm([0.5, 0.5, 0.7]), 1.34);
const AF: Pos = { Ca: CaF, Cb: CbF, Cc: CcF };
/* hydrogens on the allyl chain (Ca: 2, Cb: 1, Cc: 2), matched frame to frame */
const prev: Record<string, Vec3> = {};
function allylH(p: Pos, caSp3: number, ccSp3: number, nbCa: Vec3 | null, nbCc: Vec3): Pos {
  const o: Pos = {};
  const put = (C: string, ids: string[], dirs: Vec3[]) => {
    let pairs = dirs;
    if (ids.length === 2 && prev[ids[0]]) {
      const s1 = vdot(dirs[0], prev[ids[0]]) + vdot(dirs[1], prev[ids[1]]);
      const s2 = vdot(dirs[1], prev[ids[0]]) + vdot(dirs[0], prev[ids[1]]);
      if (s2 > s1) pairs = [dirs[1], dirs[0]];
    }
    ids.forEach((id, i) => {
      prev[id] = pairs[i];
      o[id] = vfrom(p[C], pairs[i], 1.09);
    });
  };
  /* sp3 CH2: tetrahedral fill; sp2 CH2: two H in the alkene plane (Ca, Cb, Cc), 120° from the C=C bond */
  const ch2 = (C: string, nb1: Vec3, nb2: Vec3 | null, sp3: number): Vec3[] => {
    if (nb2 && sp3 > 0.5) return fill2(p[C], nb1, nb2);
    const back = vnorm(vsub(nb1, p[C]));
    const other = C === 'Cc' ? p.Ca : p.Cc;
    const w = vsub(other, p.Cb);
    const perp = vnorm(vsub(w, vmul(back, vdot(w, back))));
    return [vnorm(vadd(vmul(back, -0.5), vmul(perp, 0.866))), vnorm(vadd(vmul(back, -0.5), vmul(perp, -0.866)))];
  };
  put('Ca', ['Ha1', 'Ha2'], ch2('Ca', p.Cb, nbCa, caSp3));
  put('Cc', ['Hc1', 'Hc2'], ch2('Cc', p.Cb, nbCc, ccSp3));
  o.Hb = vfrom(p.Cb, fill1(p.Cb, p.Ca, p.Cc), 1.08);
  return o;
}
const base = (A: Pos, O: Vec3): Pos => ({ ...ringC, ...A, O });
const F: Pos[] = [];
const R: Pos = base(AR, O0);
F.push({ ...R, ...ringH([]), ...allylH(R, 1, 0, O0, Cp(2)) });
/* TS1 chair-like [3,3] */
const T: Pos = base({ Ca: vlerp(AR.Ca, AP.Ca, 0.45), Cb: vlerp(AR.Cb, AP.Cb, 0.45), Cc: vlerp(AR.Cc, AP.Cc, 0.45) }, vfrom(Cp(1), rh(1), 1.3));
const H2T = vfrom(Cp(2), vnorm(vlerp(rh(2), dn2, 0.5)), 1.09);
F.push({ ...T, ...ringH([2]), H2: H2T, ...allylH(T, 0.6, 0.6, T.O, Cp(2)) });
/* dienone */
const D: Pos = base(AP, vfrom(Cp(1), rh(1), 1.23));
const H2D = vfrom(Cp(2), dn2, 1.1);
/* water below the C2–H … O edge */
const oLp = vfrom(D.O, vnorm([0.3, -1, 0.2]), 1.0);
const Wmid = vlerp(H2D, oLp, 0.5);
const OwD = vadd(Wmid, [0.25, -RELAY_DN * 0.5, 0.35]);
const water = (Ow: Vec3, h1: Vec3, h2: Vec3): Pos => ({ Ow, Hw1: h1, Hw2: h2 });
const dToO = vnorm(vsub(oLp, OwD));
const dToH = vnorm(vsub(H2D, OwD));
const [x1, x2] = fill2(OwD, vfrom(OwD, dToO, 1), vfrom(OwD, dToH, 1));
const dHw2 = x1[1] < x2[1] ? x1 : x2;
const WP = vadd(OwD, [0.6, -1.2, 0.8]);
F[0] = { ...F[0], ...water(WP, vfrom(WP, dToO, 0.97), vfrom(WP, dHw2, 0.97)) };
F[1] = { ...F[1], ...water(WP, vfrom(WP, dToO, 0.97), vfrom(WP, dHw2, 0.97)) };
F.push({ ...D, ...ringH([2]), H2: H2D, ...allylH(D, 0, 1, null, Cp(2)), ...water(OwD, vfrom(OwD, dToO, 0.97), vfrom(OwD, dHw2, 0.97)) });
/* TS2 water relay: Ow takes H2, gives Hw1 to O */
F.push({ ...D, ...ringH([2]), H2: vlerp(H2D, OwD, 0.5), ...allylH(D, 0, 1, null, Cp(2)), ...water(OwD, vlerp(OwD, oLp, 0.5), vfrom(OwD, dHw2, 0.97)) });
/* phenol */
const Ph: Pos = base(AF, vfrom(Cp(1), rh(1), 1.36));
const HwO = vfrom(Ph.O, vnorm(vsub(OwD, Ph.O)), 0.97);
F.push({ ...Ph, ...ringH([2]), ...allylH(Ph, 0, 1, null, Cp(2)), H2: vfrom(OwD, dToH, 0.97), Ow: OwD, Hw1: HwO, Hw2: vfrom(OwD, dHw2, 0.97) });
F[4].Ow = vadd(OwD, [0.3, -1.2, 0.6]);
F[4].H2 = vfrom(F[4].Ow, dToH, 0.97);
F[4].Hw2 = vfrom(F[4].Ow, dHw2, 0.97);

const rx: Reaction = {
  id: 'claisen',
  module: 'pericyclic',
  netCharge: 0,
  equation: '烯丙基苯基醚 —△（约 200 °C）→ 6-烯丙基-2,4-环己二烯酮 → 2-烯丙基苯酚',
  view: { target: [1.4, 1.0, 0.6], dir: [0.4, 0.35, 1], dist: 17 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Ca', 'Cb', 'Cc'].map((id) => ({ id, el: 'C' })), { id: 'O', el: 'O' },
    ...['H2', 'H3', 'H4', 'H5', 'H6', 'Ha1', 'Ha2', 'Hb', 'Hc1', 'Hc2'].map((id) => ({ id, el: 'H' })),
    { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' },
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2, ref: 'C4' }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 2, ref: 'C1' }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 2, ref: 'C2' }, { a: 'C6', b: 'C1', o: 1 },
    ...[2, 3, 4, 5, 6].map((k) => ({ a: 'C' + k, b: 'H' + k, o: 1 })),
    { a: 'C1', b: 'O', o: 1 }, { a: 'O', b: 'Ca', o: 1 }, { a: 'Ca', b: 'Cb', o: 1 }, { a: 'Cb', b: 'Cc', o: 2 }, { a: 'C2', b: 'Cc', o: 0 },
    { a: 'Ca', b: 'Ha1', o: 1 }, { a: 'Ca', b: 'Ha2', o: 1 }, { a: 'Cb', b: 'Hb', o: 1 }, { a: 'Cc', b: 'Hc1', o: 1 }, { a: 'Cc', b: 'Hc2', o: 1 },
    { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'Ow', b: 'H2', o: 0 }, { a: 'O', b: 'Hw1', o: 0 },
  ],
  centers: { ring: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'] },
  lps: [
    { id: 'oa', atom: 'O', tet: ['C1', 'Ca'], k: 0 }, { id: 'ob', atom: 'O', tet: ['C1', 'Ca'], k: 1 }, { id: 'oN', atom: 'O', toward: 'Hw1', on: 0 },
    { id: 'owA', atom: 'Ow', toward: 'H2' }, { id: 'owB', atom: 'Ow', opp: ['Hw1', 'Hw2', 'H2'] }, { id: 'owC', atom: 'Ow', toward: 'Hw1', on: 0 },
  ],
  orbitals: [
    {
      id: 'allyl',
      lobes: [
        { at: 'Cc', toward: 'C2', len: 0.9, w: 0.55, ph: 1 }, { at: 'Cc', away: 'C2', len: 0.7, w: 0.45, ph: -1 },
        { at: 'C2', toward: 'Cc', len: 0.9, w: 0.55, ph: 1 }, { at: 'C2', away: 'Cc', len: 0.7, w: 0.45, ph: -1 },
        { at: 'Ca', toward: 'O', len: 0.8, w: 0.5, ph: -1 }, { at: 'Ca', away: 'O', len: 0.7, w: 0.45, ph: 1 },
        { at: 'O', toward: 'Ca', len: 0.7, w: 0.45, ph: -1 }, { at: 'O', away: 'Ca', len: 0.6, w: 0.4, ph: 1 },
      ],
    },
  ],
  arrows: [
    { id: 'c1', from: { bond: ['O', 'Ca'] }, to: { bond: ['C1', 'O'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'c2', from: { bond: ['Cb', 'Cc'] }, to: { bond: ['Ca', 'Cb'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'c3', from: { bond: ['C1', 'C2'] }, to: { bond: ['C2', 'Cc'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 't1', from: { lp: 'owA' }, to: { atom: 'H2' } },
    { id: 't2', from: { bond: ['C2', 'H2'] }, to: { bond: ['C1', 'C2'] }, side: [0, -1, 0], bend: 0.4 },
    { id: 't3', from: { bond: ['C1', 'O'] }, to: { atom: 'O' }, side: [1, 0, 0], bend: 0.4 },
    { id: 't4', from: { lp: 'oN' }, to: { atom: 'Hw1' } },
    { id: 't5', from: { bond: ['Ow', 'Hw1'] }, to: { atom: 'Ow' }, side: [1, 0, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '烯丙基苯基醚（Reactant）', pos: F[0], arrows: ['c1', 'c2', 'c3'], orbs: ['allyl'], ep: 0,
      text: '加热时发生 [3,3]-σ 迁移：烯丙基的末端碳 Cc 与芳环邻位碳 C2 成键，O–C 键断裂。六个原子 C2=C1–O–Ca–Cb=Cc 以类似椅式的排列成环状过渡态。',
      orb: '可看作烯丙基片段与芳氧基片段的两端同时同相重叠：Cc–C2 成键、O–Ca 断键，[σ2s+π2s+π2s] 热允许（与 Cope 重排相同）。',
    },
    {
      title: '过渡态 1（[3,3]‡，决速步）', ts: true, pos: F[1], bonds: { 'O-Ca': 0.5, 'C2-Cc': 0.5, 'C1-O': 1.5, 'Ca-Cb': 1.5, 'Cb-Cc': 1.5, 'C1-C2': 1.5 }, arrows: ['c1', 'c2', 'c3'], orbs: ['allyl'], ep: 0.32,
      text: '协同的六电子周环过渡态；烯丙基两端交换位置（¹⁴C 标记的 Cc 最后连在环上）。',
    },
    {
      title: '6-烯丙基-2,4-环己二烯酮', pos: F[2], bonds: { 'O-Ca': 0, 'C2-Cc': 1, 'C1-O': 2, 'Ca-Cb': 2, 'Cb-Cc': 1, 'C1-C2': 1 }, arrows: ['t1', 't2', 't3', 't4', 't5'], ep: 0.55,
      text: '芳香性暂时被破坏，得到非芳香的二烯酮。它迅速互变异构为酚，恢复芳香性（这是整个反应的主要推动力）。图中用一个水分子接力完成质子转移。',
    },
    {
      title: '过渡态 2（TS2‡，互变异构）', ts: true, pos: F[3], bonds: { 'C2-H2': 0.5, 'Ow-H2': 0.5, 'Ow-Hw1': 0.5, 'O-Hw1': 0.5, 'C1-C2': 1.5, 'C1-O': 1.5 }, lp: { owA: 0.5, owC: 0.5, oN: 0.5 }, arrows: ['t1', 't2', 't3', 't4', 't5'], ep: 0.68,
      text: 'C2 上的 H 经水转移到 O 上。',
    },
    {
      title: '2-烯丙基苯酚（Product）', pos: F[4], bonds: { 'C2-H2': 0, 'Ow-H2': 1, 'Ow-Hw1': 0, 'O-Hw1': 1, 'C1-C2': 2, 'C1-O': 1 }, lp: { owA: 0, owC: 1, oN: 0 }, lpSpec: { oa: { tet: ['C1', 'Hw1'], k: 0 }, ob: { tet: ['C1', 'Hw1'], k: 1 }, owB: { tet: ['H2', 'Hw2'], k: 0 }, owC: { tet: ['H2', 'Hw2'], k: 1 } }, ep: 1,
      text: '得到 2-烯丙基苯酚，芳香性恢复。两个邻位都被占据时，烯丙基会再经一次 Cope 重排迁移到对位。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.42, type: 'R', label: '烯丙基苯基醚' },
      { id: 'TS1', x: 0.32, E: 0.88, type: 'TS', label: 'TS1‡（[3,3]，决速）' },
      { id: 'I1', x: 0.55, E: 0.55, type: 'I', label: '二烯酮' },
      { id: 'TS2', x: 0.68, E: 0.62, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '2-烯丙基苯酚' },
    ],
  },
  factors: [
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '烯丙基芳基醚（本例）', text: '芳香 Claisen：互变异构恢复芳香性，推动反应。' },
        { label: '烯丙基乙烯基醚（脂肪族）', dE: { I1: -0.35, TS2: -0.35 }, text: '直接得到 γ,δ-不饱和羰基化合物（C=O 生成是推动力），无需互变（示意）。' },
        { label: '两个邻位都被占据', text: '先得到的二烯酮不能互变，再经一次 Cope 重排把烯丙基转到对位，然后互变为对烯丙基苯酚（对位 Claisen）。' },
      ],
    },
    {
      id: 'var', label: '变体（Variants）', def: 0,
      options: [
        { label: '热 Claisen（本例）', text: '约 200 °C。' },
        { label: 'Ireland–Claisen', dE: { TS1: -0.2 }, text: '烯丙基酯的烯醇硅醚在室温附近即可重排，得到 γ,δ-不饱和羧酸（示意）。' },
        { label: 'Cope 重排', text: '全碳的 [3,3]-σ 迁移。', jump: 'cope' },
      ],
    },
  ],
  caveats: ['互变异构画成经一个水分子的协同接力（实际可经溶剂或微量酸碱催化）。', '烯丙基链的构象与过渡态几何为示意。'],
};
export default rx;
