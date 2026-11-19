import type { LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { fill2, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, addH, relax } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const D2R = Math.PI / 180;
/*
 * Cyclohexanone (chair in the xy plane, z up, C1=O on +x) + Al(OiPr)(OMe)2 (two of the three isopropoxides drawn
 * as OMe). The carbonyl O binds Al; the isopropoxide C–H (Hh) is delivered to C1 from the top (axial) face through a
 * six-membered ring Al–O=C1···H···Ci–Oi; the isopropoxide becomes acetone, the ketone becomes an Al alkoxide.
 * All steps are reversible: the reverse direction is the Oppenauer oxidation.
 */
const RING = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'];
const chair: Pos = {};
RING.forEach((k, i) => {
  const a = i * 60 * D2R;
  chair[k] = [1.45 * Math.cos(a), 1.45 * Math.sin(a), i % 2 ? -0.25 : 0.25];
});
const CC: DistC[] = [['C2', 'C3', 1.53], ['C3', 'C4', 1.53], ['C4', 'C5', 1.53], ['C5', 'C6', 1.53], ['C1', 'C2', 1.51], ['C6', 'C1', 1.51]];
const ALK: DistC[] = [['Oi', 'Ci', 1.42], ['Ci', 'Cma', 1.52], ['Ci', 'Cmb', 1.52]];
/* state bond tables */
const B0: DistC[] = [...CC, ['C1', 'O', 1.22], ['Al', 'Oi', 1.72], ...ALK];
const B1: DistC[] = [...CC, ['C1', 'O', 1.24], ['Al', 'O', 1.95], ['Al', 'Oi', 1.74], ...ALK];
const BT: DistC[] = [...CC.slice(0, 4), ['C1', 'C2', 1.52], ['C6', 'C1', 1.52], ['C1', 'O', 1.32], ['Al', 'O', 1.85], ['Al', 'Oi', 1.85], ['Oi', 'Ci', 1.32], ['Ci', 'Cma', 1.51], ['Ci', 'Cmb', 1.51]];
const B2: DistC[] = [...CC.slice(0, 4), ['C1', 'C2', 1.53], ['C6', 'C1', 1.53], ['C1', 'O', 1.42], ['Al', 'O', 1.74], ['Al', 'Oi', 1.95], ['Oi', 'Ci', 1.24], ['Ci', 'Cma', 1.5], ['Ci', 'Cmb', 1.5]];
const BP: DistC[] = [...CC.slice(0, 4), ['C1', 'C2', 1.53], ['C6', 'C1', 1.53], ['C1', 'O', 1.42], ['Al', 'O', 1.72], ['Oi', 'Ci', 1.22], ['Ci', 'Cma', 1.5], ['Ci', 'Cmb', 1.5]];
const AL = ['Al'];
/* guess for the Al complex, above the carbonyl O (top face) */
const O0 = vfrom(chair.C1, [1, 0, 0], 1.22);
const guess = (alDist: number): Pos => {
  const Al = vfrom(O0, [0.6, 0, 0.8], alDist);
  const Oi = vfrom(Al, [-0.85, 0, 0.35], 1.75);
  const Ci = vfrom(Oi, [-0.5, 0.1, -0.35], 1.42);
  return {
    ...chair, O: O0, Al, Oi, Ci, Cma: vfrom(Ci, [-0.6, 0.75, 0.3], 1.52), Cmb: vfrom(Ci, [-0.6, -0.75, 0.3], 1.52)
  };
};
const RO = { noAngle: AL, iters: 1500, rep: 2.5, ang: { O: 130 } as Record<string, number> };
const S0 = relax(guess(3.6), B0, { ...RO, ang: {} });
const KEEP: DistC[] = [['Ci', 'C3', 3.9], ['Ci', 'C5', 3.9], ['Cma', 'C1', 3.9], ['Cmb', 'C1', 3.9]];
const I1 = relax(guess(1.95), B1, { ...RO, extra: [['Ci', 'C1', 3.0], ['Oi', 'O', 2.75], ...KEEP] });
const TS = relax(I1, BT, { ...RO, extra: [['Ci', 'C1', 2.65], ['Oi', 'O', 2.6], ...KEEP], ang: { O: 120, Oi: 120 } });
const I2g: Pos = { ...TS };
const awayCi = vnorm(vsub(TS.C1, TS.Ci));
for (const k of ['C2', 'C6', 'O']) I2g[k] = vadd(TS[k], vmul(awayCi, 0.3));
for (const k of ['Oi', 'Ci', 'Cma', 'Cmb']) I2g[k] = vadd(TS[k], vmul(awayCi, -0.4));
const I2 = relax(I2g, B2, { ...RO, extra: [['Ci', 'C1', 3.0], ['Oi', 'O', 2.75], ...KEEP], ang: { Oi: 130 } });
const PG: Pos = { ...I2 };
const out = vnorm(vsub(I2.Oi, I2.Al));
for (const k of ['Oi', 'Ci', 'Cma', 'Cmb']) PG[k] = vadd(I2[k], vmul(vnorm(vadd(out, [0, 0, 0.6])), 1.8));
const P = relax(PG, BP, { ...RO, ang: {} });

/* the two OMe ligands on the free tetrahedral (or trigonal, for 3-coordinate Al) slots of Al */
function ome(p: Pos, coord3: boolean): Pos {
  const o: Pos = { ...p };
  const ligs = coord3 ? [p.Oi] : [p.O, p.Oi];
  let dirs: Vec3[];
  if (coord3) {
    const u = vnorm(vsub(p.Al, p.Oi));
    const t = tet3(u, [0, 0, 1], 0).map((d) => vnorm(vsub(d, vmul(u, vdot(d, u)))));
    dirs = [vnorm(vadd(vmul(u, 0.5), vmul(t[0], 0.866))), vnorm(vadd(vmul(u, 0.5), vmul(t[1], 0.866)))];
  } else dirs = fill2(p.Al, ligs[0], ligs[1]);
  dirs.forEach((d, i) => {
    const Om = vfrom(p.Al, d, 1.72);
    o['Om' + (i + 1)] = Om;
    o['Cx' + (i + 1)] = vfrom(Om, vadd(d, vmul(vnorm(vsub(p.Al, vlerp(ligs[0], ligs[ligs.length - 1], 0.5))), 0.6)), 1.42);
  });
  return o;
}

/* hydrogens */
const memo: Record<string, Vec3> = {};
const pairs = (b: DistC[]) => [...b.map(([a, c]) => [a, c] as [string, string]), ['Om1', 'Cx1'], ['Om2', 'Cx2'], ['Al', 'Om1'], ['Al', 'Om2']] as [string, string][];
const HS: Record<string, string[]> = {
  C2: ['H2a', 'H2b'], C3: ['H3a', 'H3b'], C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'], C6: ['H6a', 'H6b'],
  Cma: ['Ha1', 'Ha2', 'Ha3'], Cmb: ['Hb1', 'Hb2', 'Hb3'], Cx1: ['Hx1', 'Hx2', 'Hx3'], Cx2: ['Hx4', 'Hx5', 'Hx6'],
};
const toC1 = (p: Pos) => vnorm(vsub(p.C1, p.Ci));
const F: Pos[] = [];
memo.Hh = toC1(I1);
F[0] = addH(ome(S0, true), pairs(B0), { ...HS, Ci: ['Hh'] }, memo);
F[2] = addH(ome(I1, false), pairs(B1), { ...HS, Ci: ['Hh'] }, memo);
F[3] = addH(ome(TS, false), pairs(BT), HS, memo);
F[3].Hh = vlerp(TS.Ci, TS.C1, 0.5);
F[4] = addH(ome(I2, false), pairs(B2), { ...HS, C1: ['Hh'] }, memo);
F[6] = addH(ome(P, true), pairs(BP), { ...HS, C1: ['Hh'] }, memo);
F[1] = Object.fromEntries(Object.keys(F[0]).map((k) => [k, vlerp(F[0][k], F[2][k], 0.5)]));
F[5] = Object.fromEntries(Object.keys(F[4]).map((k) => [k, vlerp(F[4][k], F[6][k], 0.5)]));

const LP_I1: Record<string, LpMode> = { o1: { tet: ['C1', 'Al'], k: 0 }, oi1: { tet: ['Al', 'Ci'], k: 0 }, oi2: { tet: ['Al', 'Ci'], k: 1 } };
const LP_I2: Record<string, LpMode> = { o1: { tet: ['C1', 'Al'], k: 0 }, o2: { tet: ['C1', 'Al'], k: 1 }, oi1: { opp: ['Al', 'Ci'] }, oi2: { tet: ['Al', 'Ci'], k: 1 } };
const LP_P: Record<string, LpMode> = { o1: { tet: ['C1', 'Al'], k: 0 }, o2: { tet: ['C1', 'Al'], k: 1 }, oi1: { away: 'Ci', ang: 60, az: 90, ref: 'Cma' }, oi2: { away: 'Ci', ang: 60, az: 270, ref: 'Cma' } };
const OM: Record<string, LpMode> = { om11: { tet: ['Al', 'Cx1'], k: 0 }, om12: { tet: ['Al', 'Cx1'], k: 1 }, om21: { tet: ['Al', 'Cx2'], k: 0 }, om22: { tet: ['Al', 'Cx2'], k: 1 } };
const CH2 = ['2', '3', '4', '5', '6'];
const rx: Reaction = {
  id: 'mpv-oppenauer',
  module: 'reduction',
  netCharge: 0,
  equation: '环己酮 + Al(Oi-Pr)₃（i-PrOH 中）⇌ 环己醇铝 + 丙酮（MPV 还原；逆反应为 Oppenauer 氧化。图中两个 Oi-Pr 画成 OMe）',
  view: { target: [1.0, 0, 1.4], dir: [0.15, -0.95, 0.35], dist: 17 },
  atoms: [
    ...RING.map((id) => ({ id, el: 'C' })), { id: 'O', el: 'O' }, ...CH2.flatMap((k) => [{ id: 'H' + k + 'a', el: 'H' }, { id: 'H' + k + 'b', el: 'H' }]),
    { id: 'Al', el: 'Al' }, { id: 'Oi', el: 'O' }, { id: 'Ci', el: 'C' }, { id: 'Hh', el: 'H' }, { id: 'Cma', el: 'C' }, { id: 'Cmb', el: 'C' },
    ...['Ha1', 'Ha2', 'Ha3', 'Hb1', 'Hb2', 'Hb3'].map((id) => ({ id, el: 'H' })),
    { id: 'Om1', el: 'O' }, { id: 'Cx1', el: 'C' }, { id: 'Om2', el: 'O' }, { id: 'Cx2', el: 'C' }, ...['Hx1', 'Hx2', 'Hx3', 'Hx4', 'Hx5', 'Hx6'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
    { a: 'C1', b: 'O', o: 2, ref: 'C2' }, ...CH2.flatMap((k) => [{ a: 'C' + k, b: 'H' + k + 'a', o: 1 }, { a: 'C' + k, b: 'H' + k + 'b', o: 1 }]),
    { a: 'Al', b: 'Oi', o: 1 }, { a: 'Oi', b: 'Ci', o: 1 }, { a: 'Ci', b: 'Hh', o: 1 }, { a: 'Ci', b: 'Cma', o: 1 }, { a: 'Ci', b: 'Cmb', o: 1 },
    ...['Ha1', 'Ha2', 'Ha3'].map((h) => ({ a: 'Cma', b: h, o: 1 })), ...['Hb1', 'Hb2', 'Hb3'].map((h) => ({ a: 'Cmb', b: h, o: 1 })),
    { a: 'Al', b: 'Om1', o: 1 }, { a: 'Om1', b: 'Cx1', o: 1 }, { a: 'Al', b: 'Om2', o: 1 }, { a: 'Om2', b: 'Cx2', o: 1 },
    ...['Hx1', 'Hx2', 'Hx3'].map((h) => ({ a: 'Cx1', b: h, o: 1 })), ...['Hx4', 'Hx5', 'Hx6'].map((h) => ({ a: 'Cx2', b: h, o: 1 })),
    { a: 'Al', b: 'O', o: 0 }, { a: 'C1', b: 'Hh', o: 0 },
  ],
  lps: [
    { id: 'o1', atom: 'O', away: 'C1', ang: 60, az: 90, ref: 'C2' }, { id: 'o2', atom: 'O', away: 'C1', ang: 60, az: 270, ref: 'C2' },
    { id: 'oi1', atom: 'Oi', tet: ['Al', 'Ci'], k: 0 }, { id: 'oi2', atom: 'Oi', tet: ['Al', 'Ci'], k: 1 },
    { id: 'om11', atom: 'Om1', tet: ['Al', 'Cx1'], k: 0 }, { id: 'om12', atom: 'Om1', tet: ['Al', 'Cx1'], k: 1 },
    { id: 'om21', atom: 'Om2', tet: ['Al', 'Cx2'], k: 0 }, { id: 'om22', atom: 'Om2', tet: ['Al', 'Cx2'], k: 1 },
  ],
  orbitals: [
    {
      /* six-membered cyclic TS: the Ci–H σ electrons flow into the Al-activated C=O π* */
      id: 'six',
      lobes: [
        { between: ['Ci', 'Hh'], w: 0.42, ph: 1 }, { at: 'C1', toward: 'Hh', len: 0.95, w: 0.55, ph: 1 }, { at: 'C1', away: 'Hh', len: 0.75, w: 0.46, ph: -1 },
        { at: 'O', par: ['C1', 'Hh'], len: 0.6, w: 0.4, ph: -1 }, { at: 'O', par: ['Hh', 'C1'], len: 0.6, w: 0.4, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'O'], f: 0.45, r: 0.42 }],
    },
  ],
  arrows: [
    { id: 'c1', from: { lp: 'o2' }, to: { bond: ['O', 'Al'] }, side: [0, 0, 1] },
    { id: 'h1', from: { bond: ['Ci', 'Hh'] }, to: { bond: ['C1', 'Hh'] }, side: [0, -1, 0], bend: 0.45 },
    { id: 'h2', from: { bond: ['C1', 'O'] }, to: { atom: 'O' }, side: [0, -1, 0], bend: 0.45 },
    { id: 'h3', from: { lp: 'oi2' }, to: { bond: ['Oi', 'Ci'] }, side: [0, -1, 0] },
    { id: 'd1', from: { bond: ['Al', 'Oi'] }, to: { atom: 'Oi' }, side: [0, 0, 1], bend: 0.45 },
  ],
  keyframes: [
    { title: '环己酮 + Al(Oi-Pr)₃', pos: F[0], lpSpec: OM, exceptions: { Al: 'electron-deficient' }, arrows: ['c1'], ep: 0, text: '异丙醇铝是 Lewis 酸：Al 先与酮的羰基 O 配位。负氢来源是异丙氧基中与 O 相连碳上的 H。' },
    { title: '过渡态 1（TS1‡，配位）', ts: true, pos: F[1], bonds: { 'Al-O': 0.5, 'C1-O': 1.75 }, lp: { o2: 0.5 }, lpSpec: OM, q: { O: 'δ+', Al: 'δ−' }, arrows: ['c1'], ep: 0.12, text: '羰基 O 的孤对电子进入 Al 的空轨道。' },
    {
      title: '酮–铝配合物', pos: F[2], bonds: { 'Al-O': 1, 'C1-O': 2 }, lp: { o2: 0 }, lpSpec: { ...LP_I1, ...OM }, q: { O: '+', Al: '−' }, arrows: ['h1', 'h2', 'h3'], orbs: ['six'], ep: 0.26,
      text: '酮与异丙氧基在同一个 Al 上，构成六元环的前体：Ci–H 正对羰基碳。',
      orb: 'Al 配位降低了 C=O π*（LUMO）；Ci–H σ 的电子经六元环（椅式）转移到 π* 在 C1 上的大瓣（定性示意），与 Cannizzaro、Hydride 1,5-迁移同属“负氢转移”。',
    },
    {
      title: '过渡态 2（TS2‡，六元环负氢转移，决速）', ts: true, pos: F[3], bonds: { 'Ci-Hh': 0.5, 'C1-Hh': 0.5, 'C1-O': 1.5, 'Oi-Ci': 1.5, 'Al-O': 1, 'Al-Oi': 1 }, lp: { o2: 0.5, oi2: 0.5 }, lpSpec: { ...LP_I1, ...OM }, q: { O: 'δ+', Oi: 'δ+', Al: '−' }, arrows: ['h1', 'h2', 'h3'], orbs: ['six'], ep: 0.48,
      text: '负氢沿六元环从异丙氧基转移到酮：Al–O–C1···H···Ci–O（存在类似的椅式过渡态）。',
    },
    {
      title: '环己醇铝 + 配位的丙酮', pos: F[4], bonds: { 'Ci-Hh': 0, 'C1-Hh': 1, 'C1-O': 1, 'Oi-Ci': 2 }, lp: { o2: 1, oi2: 0 }, lpSpec: { ...LP_I2, ...OM }, q: { Oi: '+', Al: '−' }, arrows: ['d1'], ep: 0.66,
      text: '酮变成了醇盐（仍连在 Al 上），异丙氧基变成了丙酮。',
    },
    { title: '过渡态 3（TS3‡，丙酮离去）', ts: true, pos: F[5], bonds: { 'Al-Oi': 0.5, 'Oi-Ci': 2 }, lp: { oi2: 0.5 }, lpSpec: { ...LP_I2, ...OM }, q: { Oi: 'δ+', Al: 'δ−' }, arrows: ['d1'], ep: 0.8, text: '丙酮离开。' },
    {
      title: '环己醇铝 + 丙酮', pos: F[6], bonds: { 'Al-Oi': 0, 'Oi-Ci': 2 }, lp: { oi2: 1 }, lpSpec: { ...LP_P, ...OM }, exceptions: { Al: 'electron-deficient' }, ep: 1,
      text: '每一步都可逆，平衡靠大量异丙醇和蒸出丙酮推动；与异丙醇交换得到环己醇并再生 Al(Oi-Pr)₃。用大量丙酮反向推动，就是 Oppenauer 氧化。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '酮 + Al(Oi-Pr)₃' },
      { id: 'TS1', x: 0.12, E: 0.55, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.26, E: 0.38, type: 'I', label: '酮–铝配合物' },
      { id: 'TS2', x: 0.48, E: 0.75, type: 'TS', label: 'TS2‡（六元环，决速）' },
      { id: 'I2', x: 0.66, E: 0.36, type: 'I', label: '醇铝 + 丙酮配合物' },
      { id: 'TS3', x: 0.8, E: 0.48, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.42, type: 'P', label: '醇铝 + 丙酮' },
    ],
  },
  cycle: {
    title: '催化循环（Catalytic cycle）',
    nodes: [
      { id: 'a', label: 'Al(Oi-Pr)₃', ox: 'Al(III)', ep: 0 },
      { id: 'b', label: '酮–铝配合物', ox: 'Al(III)', ep: 0.26 },
      { id: 'c', label: '醇铝 + 丙酮', ox: 'Al(III)', ep: 0.66 },
    ],
    steps: ['酮配位', '六元环负氢转移', '放出丙酮；i-PrOH 交换出产物醇'],
  },
  factors: [
    {
      id: 'dir', label: '反应方向（Direction）', def: 0,
      options: [
        { label: 'MPV 还原（本例）', text: '大量 i-PrOH、蒸出丙酮：酮 → 醇。' },
        { label: 'Oppenauer 氧化', dE: { P: -0.2, R: 0.1 }, text: '大量丙酮（或环己酮）作氢受体：仲醇 → 酮；同一个六元环过渡态反向进行（示意）。' },
      ],
    },
    {
      id: 'chemo', label: '化学选择性（Chemoselectivity）', def: 0,
      options: [
        { label: '酮、醛（本例）', text: '条件温和、高度化学选择：C=C、酯、硝基等不受影响。' },
        { label: 'α,β-不饱和酮', text: '只还原 C=O，得到烯丙醇。' },
        { label: '对照：NaBH₄', text: '同样还原酮，但是不可逆的负氢转移。', jump: 'nabh4' },
      ],
    },
  ],
  caveats: [
    '两个异丙氧基画成甲氧基；Al(Oi-Pr)₃ 实际以多聚体形式存在，图中画成单体。',
    '六元环过渡态的构象为示意。',
  ],
};
export default rx;
