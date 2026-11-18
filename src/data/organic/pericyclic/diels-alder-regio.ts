import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, fill1, fill2, merge, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
/*
 * (E)-1-Methoxy-1,3-butadiene (s-cis, horizontal at height h; C1 carries OMe, x > 0) above acrolein (horizontal at height y;
 * Cb = α-carbon with CHO under C1, Ca = β-CH2 under C4). Endo: CHO points toward +z, under the diene C2–C3.
 * "Ortho" product: C1–Cb and C4–Ca bonds → 2-methoxycyclohex-3-ene-1-carbaldehyde (cis, endo).
 */
const inPlane = (C: Vec3, nb: Vec3, h: number) => {
  const back = vnorm(vsub(nb, C));
  const a = bent(back, X, 120);
  const b = bent(back, [-1, 0, 0], 120);
  return { plusX: a[0] > b[0] ? a : b, minusX: a[0] > b[0] ? b : a, h };
};
function diene(h: number): Pos {
  const p: Pos = { C2: [0.73, h, 0], C3: [-0.73, h, 0], C1: [1.47, h, -1.12], C4: [-1.47, h, -1.12] };
  const s1 = inPlane(p.C1, p.C2, h);
  const s4 = inPlane(p.C4, p.C3, h);
  p.O = vfrom(p.C1, s1.plusX, 1.36); /* OMe outside (E) */
  p.H1 = vfrom(p.C1, s1.minusX, 1.08);
  p.H4a = vfrom(p.C4, s4.plusX, 1.08); /* inside */
  p.H4b = vfrom(p.C4, s4.minusX, 1.08);
  p.H2 = vfrom(p.C2, fill1(p.C2, p.C1, p.C3), 1.08);
  p.H3 = vfrom(p.C3, fill1(p.C3, p.C4, p.C2), 1.08);
  return p;
}
function dienophile(y: number): Pos {
  const p: Pos = { Cb: [0.67, y, -1.12], Ca: [-0.67, y, -1.12] };
  p.Cf = vfrom(p.Cb, vnorm([0.5, 0, 0.866]), 1.47);
  p.Hb = vfrom(p.Cb, vnorm([0.5, 0, -0.866]), 1.08);
  p.Ha1 = vfrom(p.Ca, vnorm([-0.5, 0, 0.866]), 1.08);
  p.Ha2 = vfrom(p.Ca, vnorm([-0.5, 0, -0.866]), 1.08);
  return p;
}
/* product: half-chair cyclohexene */
const W = vnorm([0, 1, 0.55]);
const Nn = vnorm([0, -0.48, 0.876]);
const c0: Vec3 = [0, 0, -0.75];
const at = (x: number, w: number, n = 0): Vec3 => vadd(vadd(vadd(c0, vmul(X, x)), vmul(W, w)), vmul(Nn, n));
const PR: Pos = { C2: at(0.72, 1.25), C3: at(-0.72, 1.25), C1: at(1.45, 0), C4: at(-1.45, 0), Cb: at(0.72, -1.25, 0.3), Ca: at(-0.72, -1.25, -0.3) };
const pick = (C: Vec3, a: Vec3, b: Vec3, ref: Vec3) => {
  const [u, v] = fill2(C, a, b);
  return vdot(u, ref) > vdot(v, ref) ? [u, v] : [v, u];
};
/* substituent directions in the product, matched to where each group came from */
const D0 = merge(diene(2.0), dienophile(-1.0));
const dir = (p: Pos, a: string, b: string) => vnorm(vsub(p[b], p[a]));
const [dO, dH1] = pick(PR.C1, PR.C2, PR.Cb, dir(D0, 'C1', 'O'));
const [dCf, dHb] = pick(PR.Cb, PR.Ca, PR.C1, dir(D0, 'Cb', 'Cf'));
const [dH4a, dH4b] = pick(PR.C4, PR.C3, PR.Ca, dir(D0, 'C4', 'H4a'));
const [dHa1, dHa2] = pick(PR.Ca, PR.C4, PR.Cb, dir(D0, 'Ca', 'Ha1'));
const PROD: Pos = {
  ...PR, O: vfrom(PR.C1, dO, 1.42), H1: vfrom(PR.C1, dH1, 1.09), Cf: vfrom(PR.Cb, dCf, 1.5), Hb: vfrom(PR.Cb, dHb, 1.09),
  H4a: vfrom(PR.C4, dH4a, 1.09), H4b: vfrom(PR.C4, dH4b, 1.09), Ha1: vfrom(PR.Ca, dHa1, 1.09), Ha2: vfrom(PR.Ca, dHa2, 1.09),
  H2: vfrom(PR.C2, fill1(PR.C2, PR.C1, PR.C3), 1.08), H3: vfrom(PR.C3, fill1(PR.C3, PR.C4, PR.C2), 1.08),
};
/* OMe methyl and CHO hydrogen / oxygen, built on top of any frame (keeps their orientation continuous) */
const lastM: Vec3[] = [];
function decorate(p: Pos): Pos {
  const back = vnorm(vsub(p.C1, p.O));
  const dMe = bent(back, vnorm(vadd(X, vmul(Z, -0.6))), 117);
  const Cme = vfrom(p.O, dMe, 1.42);
  let t = tet3(dMe, Y, 0);
  if (lastM.length) {
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const c = tet3(dMe, Y, r);
      const sc = c.reduce((s, x, i) => s + vdot(x, lastM[i]), 0);
      if (sc > bs) [bs, t] = [sc, c];
    }
  }
  lastM.splice(0, 3, ...t);
  const bf = vnorm(vsub(p.Cb, p.Cf));
  const dOf = bent(bf, vnorm([1, 0, 0.2]), 124);
  const dHf = bent(bf, vnorm([-1, 0, -0.2]), 117);
  return { ...p, Cme, Hm1: vfrom(Cme, t[0], 1.09), Hm2: vfrom(Cme, t[1], 1.09), Hm3: vfrom(Cme, t[2], 1.09), Of: vfrom(p.Cf, dOf, 1.21), Hf: vfrom(p.Cf, dHf, 1.1) };
}
const lerpPos = (A: Pos, B: Pos, t: number): Pos => {
  const o: Pos = {};
  for (const k in A) o[k] = vlerp(A[k], B[k], t);
  return o;
};
const far = decorate(merge(diene(3.0), dienophile(-2.0)));
const near = decorate(D0);
const ts = decorate(lerpPos(D0, PROD, 0.45));
const prod = decorate(PROD);

const HOMOup: [string, 1 | -1, number][] = [['C1', -1, 0.75], ['C2', -1, 0.7], ['C3', 1, 0.6], ['C4', 1, 1.0]];
const LUMOup: [string, 1 | -1, number][] = [['Ca', -1, 1.0], ['Cb', 1, 0.55], ['Cf', 1, 0.8], ['Of', -1, 0.6]];
const lobes = (L: [string, 1 | -1, number][]) => L.flatMap(([a, ph, s]) => pz(a, ph, 0.55 + 0.45 * s, 0.4 + 0.25 * s));

const rx: Reaction = {
  id: 'diels-alder-regio',
  module: 'pericyclic',
  netCharge: 0,
  equation: '(E)-1-甲氧基-1,3-丁二烯 + 丙烯醛 → 顺-2-甲氧基-3-环己烯-1-甲醛（“邻位”、内型）',
  view: { target: [0, 0.6, -0.5], dir: [0.5, 0.45, 1], dist: 17 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'Ca', 'Cb', 'Cf', 'Cme'].map((id) => ({ id, el: 'C' })), { id: 'O', el: 'O' }, { id: 'Of', el: 'O' },
    ...['H1', 'H2', 'H3', 'H4a', 'H4b', 'Ha1', 'Ha2', 'Hb', 'Hf', 'Hm1', 'Hm2', 'Hm3'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2, ref: 'C3' }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 2, ref: 'C2' },
    { a: 'C1', b: 'O', o: 1 }, { a: 'O', b: 'Cme', o: 1 }, { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C3', b: 'H3', o: 1 }, { a: 'C4', b: 'H4a', o: 1 }, { a: 'C4', b: 'H4b', o: 1 },
    { a: 'Cme', b: 'Hm1', o: 1 }, { a: 'Cme', b: 'Hm2', o: 1 }, { a: 'Cme', b: 'Hm3', o: 1 },
    { a: 'Ca', b: 'Cb', o: 2 }, { a: 'Cb', b: 'Cf', o: 1 }, { a: 'Cf', b: 'Of', o: 2 }, { a: 'Cf', b: 'Hf', o: 1 }, { a: 'Cb', b: 'Hb', o: 1 }, { a: 'Ca', b: 'Ha1', o: 1 }, { a: 'Ca', b: 'Ha2', o: 1 },
    { a: 'C1', b: 'Cb', o: 0 }, { a: 'C4', b: 'Ca', o: 0 },
  ],
  lps: [
    { id: 'o1', atom: 'O', tet: ['C1', 'Cme'], k: 0 }, { id: 'o2', atom: 'O', tet: ['C1', 'Cme'], k: 1 },
    { id: 'of1', atom: 'Of', away: 'Cf', ang: 60, az: 0, ref: 'Cb' }, { id: 'of2', atom: 'Of', away: 'Cf', ang: 60, az: 180, ref: 'Cb' },
  ],
  orbitals: [{ id: 'fmo', lobes: [...lobes(HOMOup), ...lobes(LUMOup)], nodes: [{ between: ['C2', 'C3'], f: 0.5, r: 0.7 }, { between: ['Ca', 'Cb'], f: 0.5, r: 0.6 }] }],
  arrows: [
    { id: 'd1', from: { bond: ['C1', 'C2'], off: [0, 0.3, 0] }, to: { bond: ['C2', 'C3'], off: [0, 0.3, 0] }, side: [0, 1, 0.4], bend: 0.45 },
    { id: 'd2', from: { bond: ['C3', 'C4'] }, to: { bond: ['C4', 'Ca'] }, side: [-1, 0, 0], bend: 0.5 },
    { id: 'd3', from: { bond: ['Ca', 'Cb'] }, to: { bond: ['C1', 'Cb'] }, side: [1, 0, 0], bend: 0.5 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: far, ep: 0,
      text: '1-甲氧基丁二烯是富电子双烯（OMe 给电子），丙烯醛是缺电子亲双烯体（CHO 吸电子）。两者都不对称，可能生成“邻位”（1,2-）或“间位”（1,3-）两种区域异构体。',
    },
    {
      title: '前线轨道系数（FMO coefficients）', pos: near, arrows: ['d1', 'd2', 'd3'], orbs: ['fmo'], ep: 0.3,
      text: '区域选择性由轨道系数决定：系数大的两端相互成键（“大–大、小–小”）。',
      orb: '给电子基使双烯 HOMO 在远端 C4 上系数最大；吸电子基使丙烯醛 LUMO 在 β-碳（Ca）上系数最大。C4–Ca 大叶同相重叠先成键，于是 OMe 与 CHO 处于相邻碳上（“邻位”产物）。系数大小为定性示意。',
    },
    {
      title: '过渡态（非同步协同‡）', ts: true, pos: ts, bonds: { 'C1-Cb': 0.4, 'C4-Ca': 0.6, 'C1-C2': 1.5, 'C2-C3': 1.5, 'C3-C4': 1.5, 'Ca-Cb': 1.5 }, arrows: ['d1', 'd2', 'd3'], orbs: ['fmo'], ep: 0.5,
      text: '两根新键同时形成，但 C4–Ca 键比 C1–Cb 键形成得更早一些（非同步，asynchronous），仍是一步协同反应。内型取向：CHO 位于双烯下方。',
    },
    {
      title: '“邻位”内型产物（ortho, endo）', pos: prod, bonds: { 'C1-Cb': 1, 'C4-Ca': 1, 'C1-C2': 1, 'C2-C3': 2, 'C3-C4': 1, 'Ca-Cb': 1 }, ep: 1,
      text: '主要产物为 2-甲氧基-3-环己烯-1-甲醛，OMe 与 CHO 相邻且互为顺式（内型取向 + E-双烯）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.42, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.5, E: 0.76, type: 'TS', label: 'TS‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '“邻位”产物' },
    ],
  },
  factors: [
    {
      id: 'regio', label: '区域选择性（Regiochemistry）', def: 0,
      options: [
        { label: '“邻位”（1,2-，本例）', text: '大–大系数匹配，主要产物。' },
        { label: '“间位”（1,3-）', dE: { TS1: 0.08 }, text: '若 C1–Ca、C4–Cb 成键，是小–大、大–小系数匹配，重叠较差，为次要产物（示意）。' },
        { label: '2-取代双烯 → “对位”', text: '给电子基在 C2 上时，HOMO 系数在 C1 上最大，主要得到 1,4-（“对位”）产物。合称“邻、对位规则”。' },
      ],
    },
    {
      id: 'stereo', label: '内型 / 外型（Endo / exo）', def: 0,
      options: [
        { label: '内型（本例）', text: 'CHO 朝向双烯一侧，有次级轨道作用：得到顺式产物。', jump: 'diels-alder' },
        { label: '外型', dE: { TS1: 0.04 }, text: 'CHO 远离双烯：得到反式产物（次要，示意）。' },
      ],
    },
    {
      id: 'cat', label: 'Lewis 酸催化', def: 0,
      options: [
        { label: '无催化（本例）', text: '加热即可反应。' },
        { label: 'Lewis 酸（BF₃ 等）', dE: { TS1: -0.12 }, text: '与 C=O 配位使 LUMO 降低、β-碳系数更大：反应加快，区域选择性和内型选择性都提高。' },
      ],
    },
  ],
  caveats: ['轨道系数大小为定性示意（待核实）。产物环画成近似半椅式，键角为示意。'],
};
export default rx;
