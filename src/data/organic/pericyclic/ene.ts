import type { LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, fill1, fill2, tet3, vadd, vavg, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
/* tunables */
const C2_DIR: Vec3 = [-0.6, 0.55, 0.6];
const C3_DIR: Vec3 = [-0.75, 0.3, -0.6];
/*
 * 1-Butene (ene; stands in for 1-hexene) above maleic anhydride (enophile, horizontal, as in P01, ring toward +z = endo).
 * C1 sits over Ca, the allylic H (H3a on C3) over Cb. Six-membered envelope TS: C1–Ca forms, H3a moves to Cb,
 * the double bond shifts to C2=C3 (E) → (E)-2-butenylsuccinic anhydride.
 */
function anhydride(y: number): Pos {
  const z0 = -0.37;
  const p: Pos = { Ca: [0.67, y, -0.74], Cb: [-0.67, y, -0.74], Cc: [1.15, y, 1.05 + 0 * z0], Cd: [-1.15, y, 1.05], Or: [0, y, 1.82] };
  const c = vavg(p.Ca, p.Cb, p.Cc, p.Cd, p.Or);
  p.Oc = vfrom(p.Cc, vsub(p.Cc, c), 1.2);
  p.Od = vfrom(p.Cd, vsub(p.Cd, c), 1.2);
  p.Ha = vfrom(p.Ca, vsub(p.Ca, c), 1.08);
  p.Hb = vfrom(p.Cb, vsub(p.Cb, c), 1.08);
  return p;
}
const lastM: Vec3[] = [];
function methyl(C: Vec3, d: Vec3): Pos {
  let best = tet3(d, Y, 0);
  if (lastM.length) {
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const t = tet3(d, Y, r);
      const sc = t.reduce((s, x, i) => s + vdot(x, lastM[i]), 0);
      if (sc > bs) [bs, best] = [sc, t];
    }
  }
  lastM.splice(0, 3, ...best);
  return { H4a: vfrom(C, best[0], 1.09), H4b: vfrom(C, best[1], 1.09), H4c: vfrom(C, best[2], 1.09) };
}
/* reactant ene, horizontal at height h: C1 over Ca, C2 toward +z, C3 over the Cb side, H3a pointing down at Cb */
function ene(h: number, A: Pos): Pos {
  const p: Pos = { C1: [0.75, h, -0.75], C2: [0.2, h, 0.45], C3: [-1.25, h, 0.55] };
  const tgt = vadd(A.Cb, [0, 0.2, 0]);
  const dH = vnorm(vsub(tgt, p.C3));
  p.H3a = vfrom(p.C3, dH, 1.09);
  const t = tet3(vmul(vnorm(vsub(p.C2, p.C3)), -1), dH, 0);
  /* remaining two tetrahedral positions at C3 (besides C2 and H3a) */
  const [u, v] = fill2(p.C3, p.C2, p.H3a);
  void t;
  const up = u[1] > v[1] ? u : v;
  const other = up === u ? v : u;
  p.C4 = vfrom(p.C3, up, 1.52);
  p.H3b = vfrom(p.C3, other, 1.09);
  /* =CH2 hydrogens in the plane of C1, C2, C3; C2–H in plane */
  const back = vnorm(vsub(p.C2, p.C1));
  const w = vsub(p.C3, p.C2);
  const perp = vnorm(vsub(w, vmul(back, vdot(w, back))));
  p.H1a = vfrom(p.C1, vadd(vmul(back, -0.5), vmul(perp, 0.866)), 1.08);
  p.H1b = vfrom(p.C1, vadd(vmul(back, -0.5), vmul(perp, -0.866)), 1.08);
  p.H2 = vfrom(p.C2, fill1(p.C2, p.C1, p.C3), 1.08);
  return { ...p, ...methyl(p.C4, vnorm(vsub(p.C4, p.C3))) };
}
const A0 = anhydride(-2.0);
const A1 = anhydride(-1.0);
const far = { ...A0, ...ene(3.0, A0) };
const near = { ...A1, ...ene(2.0, A1) };
/* product */
const AP = anhydride(-0.8);
const [ca1, ca2] = fill2(AP.Ca, AP.Cb, AP.Cc);
const upA = ca1[1] > ca2[1] ? ca1 : ca2;
const dnA = ca1[1] > ca2[1] ? ca2 : ca1;
const [cb1, cb2] = fill2(AP.Cb, AP.Ca, AP.Cd);
const upB = cb1[1] > cb2[1] ? cb1 : cb2;
const dnB = cb1[1] > cb2[1] ? cb2 : cb1;
const C1P = vfrom(AP.Ca, upA, 1.54);
const C2P = vfrom(C1P, vnorm(C2_DIR), 1.5);
const C3P = vfrom(C2P, vnorm(C3_DIR), 1.34);
const dC4 = bent(vnorm(vsub(C2P, C3P)), vnorm(vsub(C2P, C1P)), 124);
const C4P = vfrom(C3P, dC4, 1.5);
const [h1a, h1b] = fill2(C1P, AP.Ca, C2P);
const ord = (pair: Vec3[], ref: Vec3[]) => (vdot(pair[0], ref[0]) + vdot(pair[1], ref[1]) >= vdot(pair[1], ref[0]) + vdot(pair[0], ref[1]) ? pair : [pair[1], pair[0]]);
const [H1aP, H1bP] = ord([h1a, h1b], [vnorm(vsub(near.H1a, near.C1)), vnorm(vsub(near.H1b, near.C1))]);
const prodBase: Pos = {
  ...AP, Ha: vfrom(AP.Ca, dnA, 1.09), Hb: vfrom(AP.Cb, dnB, 1.09), H3a: vfrom(AP.Cb, upB, 1.09),
  C1: C1P, C2: C2P, C3: C3P, C4: C4P, H1a: vfrom(C1P, H1aP, 1.09), H1b: vfrom(C1P, H1bP, 1.09),
  H2: vfrom(C2P, fill1(C2P, C1P, C3P), 1.08), H3b: vfrom(C3P, fill1(C3P, C2P, C4P), 1.08),
};
const lerpPos = (A: Pos, B: Pos, t: number): Pos => {
  const o: Pos = {};
  for (const k in A) o[k] = B[k] ? vlerp(A[k], B[k], t) : A[k];
  return o;
};
const tsBase = lerpPos(near, prodBase, 0.45);
tsBase.H3a = vlerp(tsBase.C3, tsBase.Cb, 0.5);
const ts = { ...tsBase, ...methyl(tsBase.C4, vnorm(vsub(tsBase.C4, tsBase.C3))) };
const prod = { ...prodBase, ...methyl(C4P, dC4) };

const lpC = (O: string, C: string): LpDef[] => [
  { id: O + '1', atom: O, away: C, ang: 60, az: 0, ref: 'Or' },
  { id: O + '2', atom: O, away: C, ang: 60, az: 180, ref: 'Or' },
];
const rx: Reaction = {
  id: 'ene',
  module: 'pericyclic',
  netCharge: 0,
  equation: '1-丁烯 + 马来酸酐 —△→ (E)-2-丁烯基丁二酸酐（目录中的 1-己烯用 1-丁烯代替）',
  view: { target: [0, 0.6, 0], dir: [0.55, 0.35, 1], dist: 16 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'Ca', 'Cb', 'Cc', 'Cd'].map((id) => ({ id, el: 'C' })), ...['Or', 'Oc', 'Od'].map((id) => ({ id, el: 'O' })),
    ...['H1a', 'H1b', 'H2', 'H3a', 'H3b', 'H4a', 'H4b', 'H4c', 'Ha', 'Hb'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 },
    { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 },
    { a: 'C4', b: 'H4a', o: 1 }, { a: 'C4', b: 'H4b', o: 1 }, { a: 'C4', b: 'H4c', o: 1 },
    { a: 'Ca', b: 'Cb', o: 2, ref: 'Or' }, { a: 'Ca', b: 'Cc', o: 1 }, { a: 'Cb', b: 'Cd', o: 1 }, { a: 'Cc', b: 'Or', o: 1 }, { a: 'Cd', b: 'Or', o: 1 },
    { a: 'Cc', b: 'Oc', o: 2 }, { a: 'Cd', b: 'Od', o: 2 }, { a: 'Ca', b: 'Ha', o: 1 }, { a: 'Cb', b: 'Hb', o: 1 },
    { a: 'C1', b: 'Ca', o: 0 }, { a: 'Cb', b: 'H3a', o: 0 },
  ],
  lps: [...lpC('Oc', 'Cc'), ...lpC('Od', 'Cd'), { id: 'or1', atom: 'Or', opp: ['Cc', 'Cd'] }, { id: 'or2', atom: 'Or', perp: ['Cc', 'Cd'] }],
  orbitals: [
    {
      id: 'fmo',
      lobes: [
        ...pz('C1', -1, 1.0, 0.6), ...pz('C2', -1, 0.7, 0.48), { between: ['C3', 'H3a'], w: 0.48, ph: -1 },
        ...pz('Ca', 1, 1.0, 0.6), ...pz('Cb', -1, 1.0, 0.6),
      ],
      nodes: [{ between: ['Ca', 'Cb'], f: 0.5, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'e1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C1', 'Ca'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'e2', from: { bond: ['C3', 'H3a'] }, to: { bond: ['C2', 'C3'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'e3', from: { bond: ['Ca', 'Cb'] }, to: { bond: ['Cb', 'H3a'] }, side: [-1, 0, 0], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '1-丁烯 + 马来酸酐（Reactants）', pos: far, ep: 0,
      text: '烯（ene）组分：含烯丙位 C–H 的烯烃；亲烯体（enophile）：缺电子的 C=C（马来酸酐）。加热时发生烯反应。',
    },
    {
      title: '前线轨道匹配（FMO interaction）', pos: near, arrows: ['e1', 'e2', 'e3'], orbs: ['fmo'], ep: 0.3,
      text: '六个电子（C1=C2 的 π、C3–H 的 σ、亲烯体的 π）在六原子环中同时移动：形成 C1–Ca 键，H 转移到 Cb，双键移到 C2=C3。',
      orb: '烯组分的 HOMO（π 与 C3–H σ 的组合）与马来酸酐的 LUMO（π*）在 C1/Ca、H/Cb 两处同相重叠：类似 Diels–Alder，[σ2s+π2s+π2s] 热允许。',
    },
    {
      title: '过渡态（信封式，协同‡）', ts: true, pos: ts, bonds: { 'C1-Ca': 0.5, 'Cb-H3a': 0.5, 'C3-H3a': 0.5, 'C1-C2': 1.5, 'C2-C3': 1.5, 'Ca-Cb': 1.5 }, arrows: ['e1', 'e2', 'e3'], orbs: ['fmo'], ep: 0.5,
      text: '六原子信封式过渡态，没有中间体。由于要断开 C–H 键，能垒比 Diels–Alder 高，通常需要较高温度（或 Lewis 酸催化）。',
    },
    {
      title: '(E)-2-丁烯基丁二酸酐（Product）', pos: prod, bonds: { 'C1-Ca': 1, 'Cb-H3a': 1, 'C3-H3a': 0, 'C1-C2': 1, 'C2-C3': 2, 'Ca-Cb': 1 }, ep: 1,
      text: '新的双键主要为 E 构型（过渡态中 C3 上的乙基处于假平伏位置，待核实）。烯丙位 H 转移到原亲烯体上。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.42, type: 'R', label: '烯 + 亲烯体' },
      { id: 'TS1', x: 0.5, E: 0.88, type: 'TS', label: 'TS‡' },
      { id: 'P', x: 1, E: 0.18, type: 'P', label: '加成产物' },
    ],
  },
  factors: [
    {
      id: 'cat', label: '条件（Conditions）', def: 0,
      options: [
        { label: '加热（本例）', text: '通常需要 >200 °C（示意）。' },
        { label: 'Lewis 酸（羰基-烯反应）', dE: { TS1: -0.25 }, text: '以醛为亲烯体时（羰基-烯反应），Lewis 酸催化下低温即可进行，可能变为分步、有阳离子性质（示意）。' },
      ],
    },
    {
      id: 'rel', label: '相关反应（Related）', def: 0,
      options: [
        { label: 'Diels–Alder', text: '同为热允许的六电子周环反应；烯反应中 C–H σ 键代替了双烯的第二个 π 键。', jump: 'diels-alder' },
        { label: '单线态氧的烯反应', text: '¹O₂ 作亲烯体，得到烯丙基氢过氧化物（Schenck 烯反应）。' },
      ],
    },
  ],
  caveats: ['目录中的 1-己烯用 1-丁烯代替（只是烷基链长度不同）。马来酸酐的轨道系数与 P01 相同，为定性示意。'],
};
export default rx;
