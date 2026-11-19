import type { LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { tet3, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
/*
 * One proposed (disputed) organozinc / zinc-carbenoid pathway, drawn on a 3-atom Zn patch (Zn1, Zn2 along z under
 * C7, Zn3 behind). Electron bookkeeping: 2 Zn × 2 e− + 4 HCl → PhCH2CH3 + H2O + 2 Zn2+ + 4 Cl−.
 * (1) HCl a protonates C=O; (2) Zn1 gives an electron pair → C7–Zn1 (α-hydroxyalkylzinc); (3) HCl b protonates OH,
 * water leaves → zinc carbenoid cation; (4) Zn2 gives a pair → gem-dizinc C7; (5)/(6) HCl c / HCl d cleave C–Zn1
 * and C–Zn2 (protonolysis) → ethylbenzene.
 */
const Y: Vec3 = [0, 1, 0];
const ZN: Pos = { Zn1: [0, 0, 1.33], Zn2: [0, 0, -1.33], Zn3: [2.3, 0, 0] };
const N = (x: number, y: number, z: number): Vec3 => vnorm([x, y, z]);
const last: Record<string, Vec3[]> = {};
function methylH(C: Vec3, from: Vec3): Pos {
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
}
/* phenyl attached to C7 along dPh, ring plane containing dPh and `inPlane` */
function phenyl(C7: Vec3, dPh: Vec3, inPlane: Vec3): Pos {
  const u = vnorm(dPh);
  const n = vnorm(vcross(u, inPlane));
  const w = vnorm(vcross(n, u));
  const C1 = vfrom(C7, u, 1.49);
  const cen = vfrom(C1, u, 1.39);
  const p: Pos = { C1 };
  for (let k = 2; k <= 6; k++) {
    const a = ((k - 1) * 60 * Math.PI) / 180;
    const d = vnorm(vadd(vmul(u, -Math.cos(a)), vmul(w, Math.sin(a))));
    p['C' + k] = vfrom(cen, d, 1.39);
    p['H' + k] = vfrom(cen, d, 2.47);
  }
  return p;
}
/* organic part for a given C7 position and substituent directions */
function org(C7: Vec3, dPh: Vec3, dMe: Vec3, plane: Vec3): Pos {
  const C8 = vfrom(C7, dMe, 1.51);
  return { C7, C8, ...methylH(C8, C7), ...phenyl(C7, dPh, plane) };
}
/* HCl molecules: H pointing at `target` from distance d (H at h from target if h given) */
const hcl = (id: string, target: Vec3, dir: Vec3, dCl: number, hAt: number | null): Pos => {
  const Cl = vfrom(target, dir, dCl);
  return { ['Cl' + id]: Cl, ['H' + id]: hAt === null ? vfrom(Cl, vmul(dir, -1), 1.27) : vfrom(target, dir, hAt) };
};
const F: Pos[] = [];
/* ketone flat above the Zn patch */
const K = { C7: [0, 3.2, 0] as Vec3, dPh: N(-1, 0, 0), dO: N(0.5, 0, 0.866), dMe: N(0.5, 0, -0.866) };
const ketO = vfrom(K.C7, K.dO, 1.22);
const upO = N(0.3, 1, 0.2);
const HCLpark = {
  ...hcl('c', [0.3, 1.2, 1.0], N(0.6, -0.05, 0.8), 3.6, null), ...hcl('d', [0.3, 1.2, -1.0], N(0.9, -0.05, -0.45), 3.6, null),
};
F[0] = { ...ZN, ...org(K.C7, K.dPh, K.dMe, [0, 0, 1]), O: ketO, ...hcl('a', ketO, upO, 3.3, null), ...hcl('b', ketO, N(0.9, 0.3, 0.3), 3.6, null), ...HCLpark };
/* k2: protonated ketone (O–Ha), Cl a− nearby */
F[2] = { ...F[0], ...hcl('a', ketO, upO, 3.05, 0.98) };
F[1] = { ...F[0], ...hcl('a', ketO, upO, 2.5, 1.3) };
/* k4: α-hydroxyalkylzinc: C7 bonded to Zn1 (below), substituents tilted up */
const B7: Vec3 = [0, 2.0, 0.85];
const up = (d: Vec3) => vnorm(vadd(d, vmul(Y, 0.36)));
const BO = vfrom(B7, up(K.dO), 1.42);
F[4] = { ...ZN, ...org(B7, up(K.dPh), up(K.dMe), [0, 0, 1]), O: BO, Ha: vfrom(BO, upO, 0.97), Cla: vfrom(BO, upO, 3.05), ...hcl('b', BO, N(0.9, 0.3, 0.3), 3.3, null), ...HCLpark };
F[3] = lerp(F[2], F[4], 0.5);
/* k6: zinc carbenoid cation C7(+)–Zn1, planar; water (O, Ha, Hb) leaving upward */
const C6p: Vec3 = [0, 2.05, 0.85];
const W: Vec3 = vfrom(C6p, N(0, 1, 0.9), 3.1);
F[6] = {
  ...ZN, ...org(C6p, N(-0.866, 0.5, 0), N(0.866, 0.5, 0), [0, 0, 1]), O: W, Ha: vfrom(W, N(-0.3, 0.6, 0.75), 0.97), Hb: vfrom(W, N(0.8, 0.5, -0.3), 0.97),
  Cla: vfrom(W, N(-0.3, 0.6, 0.75), 3.0), Clb: vfrom(W, N(0.8, 0.5, -0.3), 3.0), ...HCLpark,
};
F[5] = lerp(F[4], F[6], 0.5);
F[5].O = vfrom(F[5].C7, N(0.1, 1, 0.8), 2.0);
F[5].Hb = vfrom(F[5].O, N(0.75, 0.2, 0.6), 1.2);
F[5].Ha = vfrom(F[5].O, N(-0.6, 0.5, 0.6), 0.97);
/* k8: gem-dizinc C7 (Zn1 and Zn2 below, Ph and Me up) */
const D7: Vec3 = [0, 1.55, 0];
F[8] = { ...F[6], ...org(D7, N(-0.82, 0.58, 0), N(0.82, 0.58, 0), [0, 0, 1]) };
F[7] = lerp(F[6], F[8], 0.5);
/* k10: C7–Hc (where Zn1 was), C7–Zn2 */
const E7: Vec3 = [0, 1.9, -0.6];
const dHc = N(0, -0.3, 0.95);
F[10] = { ...F[8], ...org(E7, N(-0.82, 0.58, 0.1), N(0.82, 0.58, 0.1), [0, 0, 1]), ...hcl('c', vfrom(E7, dHc, 1.09), N(0.4, 0.2, 0.9), 3.0, null) };
F[10].Hc = vfrom(E7, dHc, 1.09);
F[9] = lerp(F[8], F[10], 0.5);
F[9].Hc = vlerp(F[9].Clc, vfrom(F[9].C7, dHc, 1.0), 0.55);
/* k12: ethylbenzene lifted off; Hd where Zn2 was */
const P7: Vec3 = [0, 3.0, 0];
F[12] = { ...F[10], ...org(P7, N(-0.82, 0.58, 0), N(0.82, 0.58, 0), [0, 0, 1]) };
F[12].Hc = vfrom(P7, N(0, -0.42, 0.9), 1.09);
F[12].Hd = vfrom(P7, N(0, -0.42, -0.9), 1.09);
F[12].Clc = vfrom(F[12].Hc, N(0.6, 0.3, 0.75), 3.2);
F[12].Cld = vfrom(F[12].Hd, N(0.6, 0.3, -0.75), 3.2);
F[11] = lerp(F[10], F[12], 0.5);
F[11].Hd = vfrom(F[11].C7, N(0, -0.42, -0.9), 1.5);
function lerp(A: Pos, B: Pos, t: number): Pos {
  return Object.fromEntries(Object.keys(A).map((k) => [k, vlerp(A[k], B[k] ?? A[k], t)]));
}
/* water keeps drifting away (+x, up) once formed */
for (const k of [8, 10, 12]) for (const a of ['O', 'Ha', 'Hb', 'Cla', 'Clb']) F[k][a] = vadd(F[6][a], vmul([0, 0.9, 1.4], k === 8 ? 0.6 : 1));
for (const k of [7, 9, 11]) for (const a of ['O', 'Ha', 'Hb', 'Cla', 'Clb']) F[k][a] = vlerp(F[k - 1][a], F[k + 1][a], 0.5);
for (const k of [1, 3, 5, 7, 9, 11]) Object.assign(F[k], methylH(F[k].C8, F[k].C7));

const CL = (id: string, H: boolean): Record<string, LpMode> =>
  Object.fromEntries([0, 1, 2, 3].slice(0, H ? 3 : 4).map((i) => ['cl' + id + i, H ? { away: 'H' + id, ang: 70.5, az: i * 120 } : { dir: [[1, 0, 0], [0, 1, 0], [0, 0, 1], [-0.6, -0.6, -0.5]][i] as Vec3 }]));
const lpCl = (id: string) => [0, 1, 2, 3].map((i) => ({ id: 'cl' + id + i, atom: 'Cl' + id, away: 'H' + id, ang: 70.5, az: i * 120, on: i < 3 ? 1 : 0 }));
const rx: Reaction = {
  id: 'clemmensen',
  module: 'reduction',
  netCharge: 0,
  equation: '苯乙酮 + Zn(Hg) + 浓 HCl → 乙苯 + H₂O + ZnCl₂（图中为一种被提出的有机锌 / 锌卡宾路径，存在争议）',
  view: { target: [-1.0, 1.8, 0], dir: [0.35, 0.35, 0.87], dist: 19 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'C8'].map((id) => ({ id, el: 'C' })), ...['H2', 'H3', 'H4', 'H5', 'H6', 'Hm1', 'Hm2', 'Hm3'].map((id) => ({ id, el: 'H' })),
    { id: 'O', el: 'O' }, { id: 'Zn1', el: 'Zn' }, { id: 'Zn2', el: 'Zn' }, { id: 'Zn3', el: 'Zn' },
    ...['a', 'b', 'c', 'd'].flatMap((k) => [{ id: 'H' + k, el: 'H' }, { id: 'Cl' + k, el: 'Cl' }]),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2, ref: '@ring' }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 2, ref: '@ring' }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 2, ref: '@ring' }, { a: 'C6', b: 'C1', o: 1 },
    ...[2, 3, 4, 5, 6].map((k) => ({ a: 'C' + k, b: 'H' + k, o: 1 })),
    { a: 'C1', b: 'C7', o: 1 }, { a: 'C7', b: 'C8', o: 1 }, ...['Hm1', 'Hm2', 'Hm3'].map((h) => ({ a: 'C8', b: h, o: 1 })),
    { a: 'C7', b: 'O', o: 2, ref: 'C1' }, { a: 'Zn1', b: 'Zn2', o: 1 }, { a: 'Zn1', b: 'Zn3', o: 1 }, { a: 'Zn2', b: 'Zn3', o: 1 },
    ...['a', 'b', 'c', 'd'].map((k) => ({ a: 'H' + k, b: 'Cl' + k, o: 1 })),
    { a: 'O', b: 'Ha', o: 0 }, { a: 'O', b: 'Hb', o: 0 }, { a: 'C7', b: 'Zn1', o: 0 }, { a: 'C7', b: 'Zn2', o: 0 }, { a: 'C7', b: 'Hc', o: 0 }, { a: 'C7', b: 'Hd', o: 0 },
  ],
  centers: { ring: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'] },
  lps: [
    { id: 'o1', atom: 'O', away: 'C7', ang: 60, az: 90, ref: 'C1' }, { id: 'o2', atom: 'O', away: 'C7', ang: 60, az: 270, ref: 'C1' }, { id: 'o3', atom: 'O', toward: 'Ha', on: 0 },
    { id: 'zn1', atom: 'Zn1', toward: 'C7' }, { id: 'zn2', atom: 'Zn2', toward: 'C7' },
    ...lpCl('a'), ...lpCl('b'), ...lpCl('c'), ...lpCl('d'),
  ],
  orbitals: [
    {
      /* electron pair from the zinc surface into the protonated carbonyl π* */
      id: 'et',
      lobes: [
        { at: 'C7', toward: 'Zn1', len: 1.0, w: 0.58, ph: 1 }, { at: 'C7', away: 'Zn1', len: 0.8, w: 0.5, ph: -1 },
        { at: 'O', par: ['C7', 'Zn1'], len: 0.6, w: 0.4, ph: -1 }, { at: 'O', par: ['Zn1', 'C7'], len: 0.6, w: 0.4, ph: 1 },
        { at: 'Zn1', toward: 'C7', len: 0.9, w: 0.55, ph: 1 },
      ],
      nodes: [{ between: ['C7', 'O'], f: 0.45, r: 0.42 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'o1' }, to: { atom: 'Ha' }, side: [0, 0, 1] },
    { id: 'a2', from: { bond: ['Ha', 'Cla'] }, to: { atom: 'Cla' }, side: [1, 0, 0], bend: 0.45 },
    { id: 'b1', from: { lp: 'zn1' }, to: { bond: ['C7', 'Zn1'] }, side: [1, 0, 0] },
    { id: 'b2', from: { bond: ['C7', 'O'] }, to: { atom: 'O' }, side: [1, 0, 0], bend: 0.45 },
    { id: 'c1', from: { lp: 'o2' }, to: { atom: 'Hb' }, side: [1, 0, 0] },
    { id: 'c2', from: { bond: ['Hb', 'Clb'] }, to: { atom: 'Clb' }, side: [1, 0, 0], bend: 0.45 },
    { id: 'c3', from: { bond: ['C7', 'O'] }, to: { atom: 'O' }, side: [-1, 0, 0], bend: 0.45 },
    { id: 'd1', from: { lp: 'zn2' }, to: { bond: ['C7', 'Zn2'] }, side: [1, 0, 0] },
    { id: 'e1', from: { bond: ['C7', 'Zn1'] }, to: { bond: ['C7', 'Hc'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'e2', from: { bond: ['Hc', 'Clc'] }, to: { atom: 'Clc' }, side: [1, 0, 0], bend: 0.45 },
    { id: 'f1', from: { bond: ['C7', 'Zn2'] }, to: { bond: ['C7', 'Hd'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'f2', from: { bond: ['Hd', 'Cld'] }, to: { atom: 'Cld' }, side: [1, 0, 0], bend: 0.45 },
  ],
  keyframes: [
    { title: '苯乙酮 + Zn(Hg) + 浓 HCl', pos: F[0], arrows: ['a1', 'a2'], ep: 0, text: '存在争议：Clemmensen 还原的机理至今不清楚。这里画的是常被引用的一种有机锌 / 锌卡宾路径；醇不是中间体（醇在此条件下不被还原为烷烃）。第一步：羰基 O 被质子化。' },
    { title: '过渡态 1（TS1‡，质子化）', ts: true, pos: F[1], bonds: { 'O-Ha': 0.5, 'Ha-Cla': 0.5 }, lp: { o1: 0.5, cla3: 0.5 }, q: { O: 'δ+', Cla: 'δ−' }, arrows: ['a1', 'a2'], ep: 0.06, text: '质子转移。' },
    {
      title: '质子化的酮 + Cl⁻', pos: F[2], bonds: { 'O-Ha': 1, 'Ha-Cla': 0 }, lp: { o1: 0, cla3: 1 }, lpSpec: CL('a', false), q: { O: '+', Cla: '−' }, arrows: ['b1', 'b2'], orbs: ['et'], ep: 0.14,
      text: '锌表面把一对电子交给质子化的羰基，形成 C–Zn 键。',
      orb: '锌表面的电子进入质子化羰基的 π*（LUMO，碳上的瓣大，定性示意）；质子化降低 π*，使电子转移更容易。',
    },
    { title: '过渡态 2（TS2‡，电子转移 / C–Zn 成键）', ts: true, pos: F[3], bonds: { 'C7-Zn1': 0.5, 'C7-O': 1.5 }, lp: { zn1: 0.5, o1: 0.5 }, lpSpec: CL('a', false), q: { O: 'δ+', Zn1: 'δ+', Cla: '−' }, arrows: ['b1', 'b2'], orbs: ['et'], ep: 0.22, text: 'C7 由 sp² 变为 sp³。' },
    { title: 'α-羟烷基锌', pos: F[4], bonds: { 'C7-Zn1': 1, 'C7-O': 1 }, lp: { zn1: 0, o1: 1 }, lpSpec: { ...CL('a', false), o1: { tet: ['C7', 'Ha'], k: 0 }, o2: { tet: ['C7', 'Ha'], k: 1 } }, q: { Zn1: '+', Cla: '−' }, arrows: ['c1', 'c2', 'c3'], ep: 0.32, text: 'OH 再被质子化，以水的形式离去。' },
    { title: '过渡态 3（TS3‡，失水）', ts: true, pos: F[5], bonds: { 'O-Hb': 0.5, 'Hb-Clb': 0.5, 'C7-O': 0.5 }, lp: { o2: 0.5, clb3: 0.5 }, lpSpec: { ...CL('a', false), o1: { tet: ['C7', 'Ha'], k: 0 }, o2: { tet: ['C7', 'Ha'], k: 1 } }, q: { Zn1: '+', Cla: '−', C7: 'δ+' }, arrows: ['c1', 'c2', 'c3'], ep: 0.42, text: 'C–O 键断裂。' },
    {
      title: '锌卡宾（正离子）', pos: F[6], bonds: { 'O-Hb': 1, 'Hb-Clb': 0, 'C7-O': 0 }, lp: { o2: 0, clb3: 1, o3: 1 }, lpSpec: { ...CL('a', false), ...CL('b', false), o1: { tet: ['Ha', 'Hb'], k: 0 }, o3: { tet: ['Ha', 'Hb'], k: 1 } }, q: { Zn1: '+', C7: '+', Cla: '−', Clb: '−' }, exceptions: { C7: 'carbocation' }, arrows: ['d1'], ep: 0.52,
      text: '缺电子的碳由 Zn 的 d 电子稳定（“锌卡宾”，R₂C=Zn⁺ ↔ R₂C⁺–Zn），图中画成碳正离子形式。',
    },
    { title: '过渡态 4（TS4‡，第二次电子转移）', ts: true, pos: F[7], bonds: { 'C7-Zn2': 0.5 }, lp: { zn2: 0.5 }, lpSpec: { ...CL('a', false), ...CL('b', false), o1: { tet: ['Ha', 'Hb'], k: 0 }, o3: { tet: ['Ha', 'Hb'], k: 1 } }, q: { Zn1: '+', Zn2: 'δ+', C7: 'δ+', Cla: '−', Clb: '−' }, arrows: ['d1'], ep: 0.6, text: '另一个 Zn 原子再给出一对电子。' },
    { title: '偕二锌中间体', pos: F[8], bonds: { 'C7-Zn2': 1 }, lp: { zn2: 0 }, lpSpec: { ...CL('a', false), ...CL('b', false), o1: { tet: ['Ha', 'Hb'], k: 0 }, o3: { tet: ['Ha', 'Hb'], k: 1 } }, q: { Zn1: '+', Zn2: '+', Cla: '−', Clb: '−' }, arrows: ['e1', 'e2'], ep: 0.68, text: '两根 C–Zn 键依次被 HCl 质子解（protonolysis）。' },
    { title: '过渡态 5（TS5‡，第一次质子解）', ts: true, pos: F[9], bonds: { 'C7-Zn1': 0.5, 'C7-Hc': 0.5, 'Hc-Clc': 0.5 }, lp: { clc3: 0.5 }, lpSpec: { ...CL('a', false), ...CL('b', false), o1: { tet: ['Ha', 'Hb'], k: 0 }, o3: { tet: ['Ha', 'Hb'], k: 1 } }, q: { Zn1: '+', Zn2: '+', Cla: '−', Clb: '−', Clc: 'δ−' }, arrows: ['e1', 'e2'], ep: 0.76, text: 'C–Zn 键的电子对转给新的 C–H 键。' },
    { title: '烷基锌', pos: F[10], bonds: { 'C7-Zn1': 0, 'C7-Hc': 1, 'Hc-Clc': 0 }, lp: { clc3: 1 }, lpSpec: { ...CL('a', false), ...CL('b', false), ...CL('c', false), o1: { tet: ['Ha', 'Hb'], k: 0 }, o3: { tet: ['Ha', 'Hb'], k: 1 } }, q: { Zn1: '2+', Zn2: '+', Cla: '−', Clb: '−', Clc: '−' }, arrows: ['f1', 'f2'], ep: 0.84, text: 'Zn1 成为 Zn²⁺（ZnCl₂）。' },
    { title: '过渡态 6（TS6‡，第二次质子解）', ts: true, pos: F[11], bonds: { 'C7-Zn2': 0.5, 'C7-Hd': 0.5, 'Hd-Cld': 0.5 }, lp: { cld3: 0.5 }, lpSpec: { ...CL('a', false), ...CL('b', false), ...CL('c', false), o1: { tet: ['Ha', 'Hb'], k: 0 }, o3: { tet: ['Ha', 'Hb'], k: 1 } }, q: { Zn1: '2+', Zn2: '+', Cla: '−', Clb: '−', Clc: '−', Cld: 'δ−' }, arrows: ['f1', 'f2'], ep: 0.92, text: '第二个 C–H 键形成。' },
    {
      title: '乙苯 + H₂O + 2 ZnCl₂', pos: F[12], bonds: { 'C7-Zn2': 0, 'C7-Hd': 1, 'Hd-Cld': 0 }, lp: { cld3: 1 }, lpSpec: { ...CL('a', false), ...CL('b', false), ...CL('c', false), ...CL('d', false), o1: { tet: ['Ha', 'Hb'], k: 0 }, o3: { tet: ['Ha', 'Hb'], k: 1 } }, q: { Zn1: '2+', Zn2: '2+', Cla: '−', Clb: '−', Clc: '−', Cld: '−' }, ep: 1,
      text: 'C=O → CH₂。Clemmensen 适合对酸稳定、对碱敏感的底物（与 Wolff–Kishner 互补），对芳基烷基酮效果最好。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.6, type: 'R', label: '酮 + Zn + HCl' },
      { id: 'TS1', x: 0.06, E: 0.64, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.14, E: 0.58, type: 'I', label: '质子化酮' },
      { id: 'TS2', x: 0.22, E: 0.78, type: 'TS', label: 'TS2‡（决速，待核实）' },
      { id: 'I2', x: 0.32, E: 0.5, type: 'I', label: 'α-羟烷基锌' },
      { id: 'TS3', x: 0.42, E: 0.66, type: 'TS', label: 'TS3‡' },
      { id: 'I3', x: 0.52, E: 0.55, type: 'I', label: '锌卡宾' },
      { id: 'TS4', x: 0.6, E: 0.62, type: 'TS', label: 'TS4‡' },
      { id: 'I4', x: 0.68, E: 0.4, type: 'I', label: '偕二锌' },
      { id: 'TS5', x: 0.76, E: 0.5, type: 'TS', label: 'TS5‡' },
      { id: 'I5', x: 0.84, E: 0.3, type: 'I', label: '烷基锌' },
      { id: 'TS6', x: 0.92, E: 0.38, type: 'TS', label: 'TS6‡' },
      { id: 'P', x: 1, E: 0.08, type: 'P', label: '烷烃' },
    ],
  },
  factors: [
    {
      id: 'mech', label: '机理观点（存在争议）', def: 0,
      options: [
        { label: '有机锌 / 锌卡宾路径（本例）', text: '在锌表面上进行的电子转移与质子化交替，经有机锌中间体；细节仍不确定。' },
        { label: '自由基（单电子）路径', text: '另一种观点：逐个单电子转移，经羰基自由基负离子与锌表面结合的物种。' },
        { label: '醇是否为中间体？', text: '不是：相应的醇在 Clemmensen 条件下不会被还原为烷烃，说明反应不经过游离的醇。' },
      ],
    },
    {
      id: 'cmp', label: '对照（Comparison）', def: 0,
      options: [
        { label: 'Clemmensen（强酸）', text: '底物须耐强酸。' },
        { label: 'Wolff–Kishner（强碱）', text: '底物须耐强碱。', jump: 'wolff-kishner' },
        { label: 'Mozingo（硫缩酮 + Raney Ni）', text: '中性条件下 C=O → CH₂ 的另一选择。' },
      ],
    },
  ],
  caveats: [
    '机理存在争议：图中是一种被提出的有机锌路径，Zn 表面画成 3 个 Zn 原子，Hg 未画出；Zn 的电荷只用于记账。',
    'HCl 画成分子形式（浓盐酸中实际为 H₃O⁺ + Cl⁻）。',
  ],
};
export default rx;
