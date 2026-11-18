import type { LpMode, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, coneDir, fill2, tet3, vadd, vcross, vdot, vfrom, vlen, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const det = (a: Vec3, b: Vec3, c: Vec3) => vdot(a, vcross(b, c));
const CHI = -45;
/* Rodrigues rotation of v about axis ax */
function rot(v: Vec3, ax: Vec3, deg: number): Vec3 {
  const k = vnorm(ax);
  const a = (deg * Math.PI) / 180;
  return vadd(vadd(vmul(v, Math.cos(a)), vmul(vcross(k, v), Math.sin(a))), vmul(k, vdot(k, v) * (1 - Math.cos(a))));
}
/* methyl hydrogens, roll matched to the previous frame of the same key (no H swapping between frames) */
const lastM: Record<string, Vec3[]> = {};
function methyl(key: string, C: Vec3, d: Vec3, hint: Vec3 = Y): Pos {
  let best = tet3(d, hint, 0);
  const prev = lastM[key];
  if (prev) {
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const t = tet3(d, hint, r);
      const sc = t.reduce((s, x, i) => s + vdot(x, prev[i]), 0);
      if (sc > bs) [bs, best] = [sc, t];
    }
  }
  lastM[key] = best;
  return { [key]: C, [key + 'a']: vfrom(C, best[0], 1.09), [key + 'b']: vfrom(C, best[1], 1.09), [key + 'c']: vfrom(C, best[2], 1.09) };
}

/*
 * Simplified monomeric "loaded" catalyst Ti(tartrate)(allyl-O)(OOMe):
 * (E)-crotyl alkoxide C2=C3 on the x axis (C2 left), molecular plane xz, the peroxide O (Opa) above the C=C
 * (+y face), O–O axis along +y (spiro approach, as for peracids). Ti sits behind (-z), bonded to Opa, to the
 * allylic O (tether through C1, which hangs off C2 toward the back) and to the (R,R)-tartrate diolate.
 * With (E)-crotyl alcohol drawn this way, O delivery to the +y face gives the (2S,3S) epoxide.
 */
const sp2 = { c1: vnorm([-0.5, 0, -0.866]), h2: vnorm([-0.5, 0, 0.866]), c4: vnorm([0.5, 0, 0.866]), h3: vnorm([0.5, 0, -0.866]) };
function alkene(L: number, s: number): Pos {
  const C2: Vec3 = [-L / 2, 0, 0];
  const C3: Vec3 = [L / 2, 0, 0];
  const OP: Vec3 = [0, 1.23, 0];
  const pick = (pair: Vec3[], ref: Vec3) => (vdot(pair[0], ref) >= vdot(pair[1], ref) ? [pair[0], pair[1]] : [pair[1], pair[0]]);
  const [c1P, h2P] = pick(fill2(C2, C3, OP), sp2.c1);
  const [c4P, h3P] = pick(fill2(C3, C2, OP), sp2.c4);
  const d = (a: Vec3, b: Vec3) => vnorm(vlerp(a, b, s));
  const dc4 = d(sp2.c4, c4P);
  return {
    C2, C3, C1: vfrom(C2, d(sp2.c1, c1P), 1.5), H2: vfrom(C2, d(sp2.h2, h2P), 1.08 + 0.01 * s), H3: vfrom(C3, d(sp2.h3, h3P), 1.08 + 0.01 * s),
    ...methyl('C4', vfrom(C3, dc4, 1.5), dc4),
  };
}
/* allylic O on the tetrahedral slot of C1 that lies closest to 1.82 A from Ti (plus the CH2 hydrogens) */
function allylO(A: Pos, Ti: Vec3): { p: Pos; err: number } {
  let Oal: Vec3 = A.C1;
  let err = Infinity;
  for (let az = 0; az < 360; az += 3) {
    const o = vfrom(A.C1, coneDir(vnorm(vsub(A.C2, A.C1)), Y, 109.5, az), 1.42);
    const c = Math.abs(vlen(vsub(Ti, o)) - 1.82);
    if (c < err) [err, Oal] = [c, o];
  }
  const [h1a, h1b] = fill2(A.C1, A.C2, Oal);
  return { p: { Oal, H1a: vfrom(A.C1, h1a, 1.09), H1b: vfrom(A.C1, h1b, 1.09) }, err };
}

/* (R,R)-tartrate diolate chelating Ti (dimethyl ester; DET drawn with methyl esters) */
const D1 = vnorm([-0.85, 0.1, 0.5]);
const D2 = vnorm([-0.55, 0.5, -0.65]);
function tartrate(Ti: Vec3): Pos {
  const To1 = vfrom(Ti, D1, 1.85);
  const To2 = vfrom(Ti, D2, 1.85);
  const M = vlerp(To1, To2, 0.5);
  const u = vnorm(vsub(M, Ti));
  const e = vnorm(vsub(To2, To1));
  const n = vnorm(vcross(e, u));
  const half = vlen(vsub(To2, To1)) / 2;
  const h = Math.sqrt(1.43 ** 2 - (half - 0.73) ** 2);
  const Ct1 = vadd(vadd(vadd(M, vmul(u, h)), vmul(e, -0.73)), vmul(n, 0.25));
  const Ct2 = vadd(vadd(vadd(M, vmul(u, h)), vmul(e, 0.73)), vmul(n, -0.25));
  const p: Pos = { To1, To2, Ct1, Ct2 };
  ([['1', To1, Ct1, Ct2], ['2', To2, Ct2, Ct1]] as [string, Vec3, Vec3, Vec3][]).forEach(([k, O, C, Cx]) => {
    const [a, b] = fill2(C, O, Cx);
    /* CIP at the tartrate carbon: O > CO2Me > CH(O) > H; R <=> det(v1, v2, v3) < 0 */
    const dE = det(vsub(O, C), a, vsub(Cx, C)) < 0 ? a : b;
    const dH = dE === a ? b : a;
    const Ce = vfrom(C, dE, 1.52);
    const back = vnorm(vsub(C, Ce));
    const side = vnorm(vsub(vsub(O, C), vmul(dE, vdot(vsub(O, C), dE)))); /* carbonyl O roughly syn to the C–O */
    const dOc = bent(back, side, 124);
    const dOo = bent(back, vmul(side, -1), 111);
    const Oo = vfrom(Ce, dOo, 1.34);
    const dMe = bent(vnorm(vsub(Ce, Oo)), dOc, 116); /* Z ester: O–Me syn to C=O */
    Object.assign(p, { ['Ht' + k]: vfrom(C, dH, 1.09), ['Ce' + k]: Ce, ['Oc' + k]: vfrom(Ce, dOc, 1.21), ['Oo' + k]: Oo, ...methyl('Cm' + k, vfrom(Oo, dMe, 1.44), dMe, dOc) });
  });
  return p;
}

/* methyl hydroperoxide-derived ligand: Opa (transferred O), Opb–CH3 */
function peroxide(Opa: Vec3, Opb: Vec3, Ti: Vec3, prod: boolean): Pos {
  const back = vnorm(vsub(prod ? Ti : Opa, Opb));
  const dC = bent(back, vadd(vsub(Opb, prod ? Opa : Ti), [0, 0, 0.6]), prod ? 125 : 108);
  return { Opa, Opb, ...methyl('Cp', vfrom(Opb, dC, 1.43), dC, [1, 0, 0]) };
}

const F: Pos[] = [];
/* TS: O–O stretched, both C–O forming. Ti placed by a grid search: about 2.0 A from Opa, 1.95 A from Opb and
   1.82 A from a tetrahedral slot of C1 (the allylic O), with the tartrate pointing away from the alkene. */
const OpaT: Vec3 = [0, 1.9, 0];
const OpbT: Vec3 = [0, 3.65, 0];
const AT = alkene(1.41, 0.45);
let TiT: Vec3 = [-1.5, 2.9, -0.9];
{
  let bc = Infinity;
  for (let x = -3; x <= 0.01; x += 0.1)
    for (let y = 1.5; y <= 4; y += 0.1)
      for (let z = -2.5; z <= 1; z += 0.1) {
        const T: Vec3 = [x, y, z];
        const c = (vlen(vsub(T, OpaT)) - 2.0) ** 2 + (vlen(vsub(T, OpbT)) - 1.95) ** 2 + allylO(AT, T).err ** 2 + Math.max(0, 3.1 - vlen(vsub(T, AT.C2))) ** 2;
        if (c < bc) [bc, TiT] = [c, T];
      }
}
const OalT = allylO(AT, TiT).p.Oal;
const CX = ['Ti', 'To1', 'To2', 'Ct1', 'Ct2', 'Ht1', 'Ht2', ...['1', '2'].flatMap((k) => ['Ce' + k, 'Oc' + k, 'Oo' + k, 'Cm' + k, 'Cm' + k + 'a', 'Cm' + k + 'b', 'Cm' + k + 'c']), 'Opa', 'Opb', 'Cp', 'Cpa', 'Cpb', 'Cpc'];
/* place the Ti complex (built at the TS position) on the allylic O of alkene A, rotated by chi about C1–O */
function frame(A: Pos, cx: Pos, chi: number): Pos {
  const O = allylO(A, TiT).p;
  const ax = vsub(O.Oal, A.C1);
  const out: Pos = { ...A, ...O };
  for (const k of CX) out[k] = vadd(O.Oal, rot(vsub(cx[k], OalT), ax, chi));
  return out;
}
const dOO = vnorm(vsub(OpbT, OpaT));
F.push(frame(alkene(1.34, 0), { Ti: TiT, ...tartrate(TiT), ...peroxide(OpaT, vfrom(OpaT, dOO, 1.47), TiT, false) }, CHI));
F.push(frame(alkene(1.35, 0.1), { Ti: TiT, ...tartrate(TiT), ...peroxide(OpaT, vfrom(OpaT, dOO, 1.5), TiT, false) }, CHI / 2));
F.push(frame(AT, { Ti: TiT, ...tartrate(TiT), ...peroxide(OpaT, OpbT, TiT, false) }, 0));
/* product: Ti(tartrate)(epoxy-alkoxide)(OMe); the epoxide O stays with the carbons */
{
  const AP = alkene(1.47, 1);
  const OpbP = vfrom(TiT, vsub(OpbT, TiT), 1.8);
  const P = frame(AP, { Ti: TiT, ...tartrate(TiT), ...peroxide(OpaT, OpbP, TiT, true) }, 0);
  P.Opa = [0, 1.23, 0];
  F.push(P);
}

const tiNote = (t: string): NoteDef[] => [{ id: 'ox', at: 'Ti', off: [1.6, 1.7, 0.6], text: t }];
const LP_P: Record<string, LpMode> = {
  opa1: { tet: ['C2', 'C3'], k: 0 }, opa2: { tet: ['C2', 'C3'], k: 1 }, opb1: { tet: ['Ti', 'Cp'], k: 0 }, opb2: { tet: ['Ti', 'Cp'], k: 1 },
};

const rx: Reaction = {
  id: 'sharpless-epoxidation',
  module: 'oxidation',
  netCharge: 0,
  equation: '(E)-巴豆醇 + t-BuOOH →（Ti(OiPr)₄ / L-(+)-DET 催化）(2S,3S)-3-甲基环氧乙烷甲醇 + t-BuOH（图中：单体简化模型，MeOO 代替 t-BuOO，巴豆醇代替香叶醇）',
  view: { target: [-1.5, 2.1, -0.8], dir: [-0.35, 0.3, 0.9], dist: 17 },
  atoms: [
    { id: 'Ti', el: 'Ti' },
    ...['To1', 'To2', 'Oc1', 'Oo1', 'Oc2', 'Oo2', 'Oal', 'Opa', 'Opb'].map((id) => ({ id, el: 'O' })),
    ...['Ct1', 'Ct2', 'Ce1', 'Ce2', 'Cm1', 'Cm2', 'C1', 'C2', 'C3', 'C4', 'Cp'].map((id) => ({ id, el: 'C' })),
    ...['Ht1', 'Ht2', 'Cm1a', 'Cm1b', 'Cm1c', 'Cm2a', 'Cm2b', 'Cm2c', 'H1a', 'H1b', 'H2', 'H3', 'C4a', 'C4b', 'C4c', 'Cpa', 'Cpb', 'Cpc'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    { a: 'Ti', b: 'To1', o: 1 }, { a: 'Ti', b: 'To2', o: 1 }, { a: 'Ti', b: 'Oal', o: 1 }, { a: 'Ti', b: 'Opa', o: 1 }, { a: 'Ti', b: 'Opb', o: 0 },
    { a: 'To1', b: 'Ct1', o: 1 }, { a: 'To2', b: 'Ct2', o: 1 }, { a: 'Ct1', b: 'Ct2', o: 1 }, { a: 'Ct1', b: 'Ht1', o: 1 }, { a: 'Ct2', b: 'Ht2', o: 1 },
    ...['1', '2'].flatMap((k) => [
      { a: 'Ct' + k, b: 'Ce' + k, o: 1 }, { a: 'Ce' + k, b: 'Oc' + k, o: 2 }, { a: 'Ce' + k, b: 'Oo' + k, o: 1 }, { a: 'Oo' + k, b: 'Cm' + k, o: 1 },
      ...['a', 'b', 'c'].map((s) => ({ a: 'Cm' + k, b: 'Cm' + k + s, o: 1 })),
    ]),
    { a: 'Oal', b: 'C1', o: 1 }, { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C1', b: 'C2', o: 1 },
    { a: 'C2', b: 'C3', o: 2 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C3', b: 'H3', o: 1 }, { a: 'C3', b: 'C4', o: 1 },
    ...['a', 'b', 'c'].map((s) => ({ a: 'C4', b: 'C4' + s, o: 1 })),
    { a: 'Opa', b: 'Opb', o: 1 }, { a: 'Opb', b: 'Cp', o: 1 }, ...['a', 'b', 'c'].map((s) => ({ a: 'Cp', b: 'Cp' + s, o: 1 })),
    { a: 'C2', b: 'Opa', o: 0 }, { a: 'C3', b: 'Opa', o: 0 },
  ],
  lps: [
    { id: 'to1a', atom: 'To1', tet: ['Ti', 'Ct1'], k: 0 }, { id: 'to1b', atom: 'To1', tet: ['Ti', 'Ct1'], k: 1 },
    { id: 'to2a', atom: 'To2', tet: ['Ti', 'Ct2'], k: 0 }, { id: 'to2b', atom: 'To2', tet: ['Ti', 'Ct2'], k: 1 },
    ...['1', '2'].flatMap((k) => [
      { id: 'oc' + k + 'a', atom: 'Oc' + k, away: 'Ce' + k, ang: 60, az: 90, ref: 'Oo' + k }, { id: 'oc' + k + 'b', atom: 'Oc' + k, away: 'Ce' + k, ang: 60, az: 270, ref: 'Oo' + k },
      { id: 'oo' + k + 'a', atom: 'Oo' + k, tet: ['Ce' + k, 'Cm' + k] as [string, string], k: 0 as const }, { id: 'oo' + k + 'b', atom: 'Oo' + k, tet: ['Ce' + k, 'Cm' + k] as [string, string], k: 1 as const },
    ]),
    { id: 'oal1', atom: 'Oal', tet: ['Ti', 'C1'], k: 0 }, { id: 'oal2', atom: 'Oal', tet: ['Ti', 'C1'], k: 1 },
    { id: 'opa1', atom: 'Opa', tet: ['Ti', 'Opb'], k: 0 }, { id: 'opa2', atom: 'Opa', tet: ['Ti', 'Opb'], k: 1 },
    { id: 'opb1', atom: 'Opb', tet: ['Opa', 'Cp'], k: 0 }, { id: 'opb2', atom: 'Opb', tet: ['Opa', 'Cp'], k: 1 },
  ],
  orbitals: [
    {
      /* Opb lone pair into an empty Ti d orbital (two lobes of a d_z2-like orbital, schematic) */
      id: 'ti',
      lobes: [{ at: 'Opb', toward: 'Ti', len: 0.8, w: 0.48, ph: 1 }, { at: 'Ti', toward: 'Opb', len: 0.85, w: 0.5, ph: 1 }, { at: 'Ti', away: 'Opb', len: 0.7, w: 0.42, ph: 1 }],
    },
    {
      /* alkene π (HOMO) into σ*(O–O) (LUMO), large lobe on Opa pointing at the C=C */
      id: 'fmo',
      lobes: [...pz('C2', 1, 0.95, 0.58), ...pz('C3', 1, 0.95, 0.58), { at: 'Opa', away: 'Opb', len: 0.9, w: 0.55, ph: 1 }, { at: 'Opb', away: 'Opa', len: 0.6, w: 0.42, ph: -1 }],
      nodes: [{ between: ['Opa', 'Opb'], f: 0.5, r: 0.5 }],
    },
  ],
  arrows: [
    { id: 'e1', from: { bond: ['C2', 'C3'] }, to: { bond: ['C2', 'Opa'] }, side: [-1, 0, 0.5], bend: 0.45 },
    { id: 'e2', from: { bond: ['Opa', 'Opb'] }, to: { bond: ['Opb', 'Ti'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'e3', from: { bond: ['Ti', 'Opa'] }, to: { bond: ['Opa', 'C3'] }, side: [1, 0, 0], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '负载型钛配合物（Loaded catalyst）', pos: F[0], orbs: ['ti'], notes: tiNote('Ti(IV) · d⁰ · 10 e⁻'), ep: 0,
      text: 'Ti(OiPr)₄ 与酒石酸二乙酯（DET）交换配体后，再结合烯丙醇（以烷氧基形式）和 t-BuOOH（以过氧烷基形式）。烯丙醇的 O 把 C=C 拴在过氧键旁边，所以只有烯丙醇才反应。',
      orb: 'Ti(IV) 是 d⁰ 的路易斯酸：过氧末端 O 的孤对电子进入 Ti 的空 d 轨道（定性示意），O–O 键被极化，σ*(O–O) 能量降低，近端 O 变得更亲电。',
    },
    {
      title: '氧转移（Oxygen transfer）', pos: F[1], arrows: ['e1', 'e2', 'e3'], orbs: ['fmo'], notes: tiNote('Ti(IV) · d⁰ · 10 e⁻'), ep: 0.3,
      text: 'C=C 的 π 电子沿 O–O 轴进攻与 Ti 相连的近端 O（Opa），O–O 键断裂，远端 O 带着甲基（实际为 t-Bu）留在 Ti 上成为烷氧基。',
      orb: '烯烃 HOMO（π）与 O–O σ*（LUMO，在 Opa 一端沿 O–O 轴伸出）同相重叠；Ti 配位使 σ* 更低，这一步比自由的 t-BuOOH 快得多。',
    },
    {
      title: '过渡态（TS‡，螺旋形）', ts: true, pos: F[2], bonds: { 'C2-C3': 1.5, 'C2-Opa': 0.5, 'C3-Opa': 0.5, 'Opa-Opb': 0.5, 'Ti-Opa': 0.5, 'Ti-Opb': 0.5 }, q: { Opa: 'δ−' }, arrows: ['e1', 'e2', 'e3'], orbs: ['fmo'], notes: tiNote('Ti(IV) · d⁰'), ep: 0.5,
      text: '过氧键在过渡态中与 Ti 双齿配位（η²）。两个 C–O 键在 C=C 的同一面形成，烯烃的 E 构型保持。哪一面被进攻由手性酒石酸配体决定。',
    },
    {
      title: '环氧醇配合物（(2S,3S)）', pos: F[3], bonds: { 'C2-C3': 1, 'C2-Opa': 1, 'C3-Opa': 1, 'Opa-Opb': 0, 'Ti-Opa': 0, 'Ti-Opb': 1 }, lpSpec: LP_P, notes: tiNote('Ti(IV) · d⁰ · 8 e⁻'), ep: 1,
      text: '记忆规则：把烯丙醇画在纸面内、CH₂OH 在右下角，L-(+)-DET 从下面（纸面后方）送氧，D-(−)-DET 从上面送氧。本例 (E)-巴豆醇用 L-(+)-DET 得到 (2S,3S)-环氧醇（香叶醇同理得 (2S,3S)-2,3-环氧香叶醇）。产物与新的烯丙醇、TBHP 交换后，催化剂再生。Ti 始终是 +4 价：氧化剂是过氧化物，Ti 只起模板和路易斯酸作用。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '负载型配合物' },
      { id: 'TS1', x: 0.5, E: 0.82, type: 'TS', label: 'TS‡（氧转移，决速）' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '环氧醇配合物' },
    ],
  },
  cycle: {
    title: '催化循环（Catalytic cycle）',
    nodes: [
      { id: 'load', label: 'Ti(tart)(OCH₂R)(OO-t-Bu)', ox: 'Ti(IV)', e: 10, ep: 0 },
      { id: 'prod', label: 'Ti(tart)(环氧醇-O)(O-t-Bu)', ox: 'Ti(IV)', e: 8, ep: 0.6 },
    ],
    steps: ['氧转移（环氧化）', '配体交换（+ 烯丙醇、t-BuOOH；− 环氧醇、t-BuOH）'],
  },
  factors: [
    {
      id: 'tart', label: '酒石酸酯（Tartrate）', def: 0,
      options: [
        { label: 'L-(+)-DET（本例）', text: '从记忆图的下方送氧 → (2S,3S)-环氧醇，ee 通常 > 90%。' },
        { label: 'D-(−)-DET', text: '从上方送氧 → 对映体 (2R,3R)-环氧醇。两种酒石酸酯都容易得到，所以两个对映体都能制备。' },
        { label: '不加酒石酸酯', dE: { TS1: 0.12 }, text: '只有 Ti(OiPr)₄ / TBHP：仍是羟基导向的环氧化，但得到外消旋体，且更慢（配体加速效应，示意）。' },
      ],
    },
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '烯丙醇（本例）', text: 'OH 与 Ti 结合，把 C=C 固定在合适位置：高度化学选择性，分子中其他孤立双键不受影响（如香叶醇只环氧化 2,3-双键）。' },
        { label: '高烯丙醇', dE: { TS1: 0.1 }, text: '拴链长了一个碳，速率和 ee 都明显下降（示意）。' },
        { label: '无羟基的烯烃', dE: { TS1: 0.35 }, text: '不能与 Ti 结合，基本不反应（示意）。非官能化烯烃可用 Jacobsen 或 Shi 环氧化。' },
        { label: '外消旋仲烯丙醇', text: '动力学拆分：一个对映体反应快得多，用约 0.6 当量 TBHP 可回收高 ee 的未反应醇。' },
      ],
    },
    {
      id: 'model', label: '活性物种（Active species）', def: 0,
      options: [
        { label: '单体简化模型（本例）', text: '为了看清氧转移，只画了一个 Ti。' },
        { label: '二聚体 [Ti(tart)(OR)₂]₂', text: '存在争议：Sharpless 提出的主流模型是以酒石酸酯 O 桥连的二聚体，一个 Ti 上同时结合烯丙醇和过氧化物，酯羰基参与配位；活性物种的确切结构仍有讨论。' },
      ],
    },
    {
      id: 'ms', label: '分子筛（Molecular sieves）', def: 0,
      options: [
        { label: '加 3Å/4Å 分子筛', text: '除去水后，Ti 只需 5–10 mol%（催化量）。' },
        { label: '无分子筛', dE: { TS1: 0.08 }, text: '水使钛配合物分解失活，需要化学计量的 Ti（示意）。' },
      ],
    },
  ],
  caveats: [
    '单体简化模型：只画了一个 Ti，用 MeOO 代替 t-BuOO，酒石酸二乙酯画成二甲酯，(E)-巴豆醇代替香叶醇。',
    '价电子数只计 σ 给予（η²-过氧算 3 e⁻）；烷氧基的 π 给予会使实际数目更多。',
    '转移的是与 Ti 相连、不带烷基的近端 O——待核实；酒石酸配体如何决定进攻面在单体模型中无法体现，以记忆规则说明。',
  ],
};
export default rx;
