import type { AtomDef, BondDef, Keyframe, LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, fill2, tet3, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Wittig reaction, salt-free, non-stabilised ylide (Vedejs): PhCHO + Ph3P=CHCH3 (Ph3P drawn as Me3P).
 * Frames: R, TS1 (asynchronous [2+2], C–C ahead of P–O), I1 (cis-oxaphosphetane, P trigonal bipyramidal with the
 * ring O apical), TS2 (syn-cycloreversion), P ((Z)-1-phenylpropene + Me3P=O).
 * The ring P–C1–C2–O lies in the xy plane; the ylide Me (Cm) and the aldehyde Ph sit on the same face (+z) → cis-OPA → Z.
 */
const RING = (pc: number, cc: number, co: number, op: number, angC1: number) => {
  const P: Vec3 = [0, 0, 0];
  const C1: Vec3 = [pc, 0, 0];
  const a = (180 - angC1) * D2R;
  const C2: Vec3 = [pc + cc * Math.cos(a), cc * Math.sin(a), 0];
  /* O: intersection of |O−C2| = co and |O−P| = op, on the left of C2 */
  const d = Math.hypot(C2[0], C2[1]);
  const x = (op * op - co * co + d * d) / (2 * d);
  const h = Math.sqrt(Math.max(op * op - x * x, 0));
  const ex: Vec3 = [C2[0] / d, C2[1] / d, 0];
  const ey: Vec3 = [-ex[1], ex[0], 0];
  const O = vadd(vmul(ex, x), vmul(ey, h));
  return { P, C1, C2, O };
};

/* assign three directions to Mx/My/Mz so that the total motion from `prev` is smallest */
const assign = (P: Vec3, d: Vec3[], prev: Pos, len: number): Pos => {
  const perms = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
  const ids = ['Mx', 'My', 'Mz'];
  let best = perms[0];
  let bs = -1e9;
  for (const q of perms) {
    const sc = ids.reduce((acc, id, i) => acc + vdot(d[q[i]], vnorm(vsub(prev[id], prev.P))), 0);
    if (sc > bs) {
      bs = sc;
      best = q;
    }
  }
  return Object.fromEntries(ids.map((id, i) => [id, vfrom(P, d[best[i]], len)]));
};
function build(): Pos[] {
  const memo: Record<string, Vec3> = {};
  const up: Vec3 = [0, 0, 1];
  /* I1: cis-oxaphosphetane */
  const I = RING(1.84, 1.55, 1.43, 1.8, 88);
  const ax = vnorm(vsub(I.O, I.P));
  const eqDir = (p: Pos, axis: Vec3) => {
    const c = vsub(p.C1, p.P);
    const e1 = vnorm(vsub(c, vmul(axis, vdot(c, axis))));
    const e2 = vcross(axis, e1);
    const r = (t: number) => vadd(vmul(e1, Math.cos(t * D2R)), vmul(e2, Math.sin(t * D2R)));
    return [r(120), r(-120)];
  };
  const opa = (r: ReturnType<typeof RING>, axis: Vec3): Pos => {
    const p: Pos = { ...r };
    p.Mx = vfrom(p.P, vmul(axis, -1), 1.86);
    const [a, b] = eqDir(p, axis);
    p.My = vfrom(p.P, a, 1.82);
    p.Mz = vfrom(p.P, b, 1.82);
    let [s1, s2] = fill2(p.C1, p.P, p.C2);
    if (s1[2] < s2[2]) [s1, s2] = [s2, s1];
    p.Cm = vfrom(p.C1, s1, 1.52);
    p.H1 = vfrom(p.C1, s2, 1.09);
    let [t1, t2] = fill2(p.C2, p.C1, p.O);
    if (t1[2] < t2[2]) [t1, t2] = [t2, t1];
    p.Cp1 = vfrom(p.C2, t1, 1.51);
    p.H2 = vfrom(p.C2, t2, 1.1);
    return p;
  };
  const F1 = opa(I, ax);
  /* TS1: asynchronous, C1···C2 2.0, P···O 2.55; puckered (C2/O lifted toward −z, away from the P substituents) */
  const T = opa(RING(1.75, 2.0, 1.3, 2.55, 92), ax);
  T.C2 = vadd(T.C2, [0, 0, -0.35]);
  T.O = vadd(T.O, [0, 0, -0.55]);
  T.H2 = vadd(T.H2, [0, 0, -0.35]);
  T.Cp1 = vadd(T.Cp1, [0, 0, -0.35]);
  /* R: ylide (P tetrahedral, C1 trigonal) + aldehyde translated away */
  const R: Pos = { ...T };
  R.C1 = [1.68, 0, 0];
  const awayA = vmul(vnorm(vadd(vsub(T.C2, T.C1), [0, 0, -0.4])), 1.6);
  for (const k of ['C2', 'O', 'H2', 'Cp1']) R[k] = vadd(T[k], awayA);
  R.C2 = vadd(R.C2, [0, 0.4, 0]);
  {
    const u = vnorm(vsub(R.P, R.C1));
    const d = tet3(u, [0, 1, 0], 0);
    Object.assign(R, assign(R.P, d, T, 1.82));
    /* sp2 ylide carbon: Cm (+z) and H1 (−z) in the xz plane; the P=C π lies along y, toward the aldehyde */
    R.Cm = vfrom(R.C1, [0.5, 0, 0.866], 1.5);
    R.H1 = vfrom(R.C1, [0.5, 0, -0.866], 1.08);
    /* aldehyde trigonal: C2 with O, H2, Cp1 in a plane facing the ylide */
    const n = vnorm(vsub(R.C1, R.C2));
    const o = vnorm(vsub(R.O, R.C2));
    const oo = vnorm(vsub(o, vmul(n, vdot(o, n))));
    const w = vcross(n, oo);
    R.O = vfrom(R.C2, oo, 1.22);
    R.Cp1 = vfrom(R.C2, vadd(vmul(oo, -0.5), vmul(w, 0.866)), 1.48);
    R.H2 = vfrom(R.C2, vadd(vmul(oo, -0.5), vmul(w, -0.866)), 1.1);
    if (R.Cp1[2] < R.H2[2]) [R.Cp1, R.H2] = [R.H2, R.Cp1];
  }
  /* TS2 and P: syn-cycloreversion, alkene leaves along +x/+y away from P=O */
  const T2 = opa(RING(2.25, 1.42, 1.9, 1.62, 90), ax);
  const P: Pos = { ...F1 };
  const out = vnorm(vsub(vlerp(F1.C1, F1.C2, 0.5), vlerp(F1.P, F1.O, 0.5)));
  for (const k of ['C1', 'C2', 'Cm', 'H1', 'Cp1', 'H2']) P[k] = vadd(F1[k], vmul(out, 2.2));
  {
    /* planar (Z)-alkene: C1=C2 1.34, Cm and Ph cis on the +z side, everything in the plane spanned by C1–C2 and z */
    const m = vlerp(P.C1, P.C2, 0.5);
    const u = vnorm(vsub(P.C2, P.C1));
    P.C1 = vfrom(m, u, -0.67);
    P.C2 = vfrom(m, u, 0.67);
    const z = vnorm(vsub(up, vmul(u, vdot(up, u))));
    const dirs = (sgn: number) => [vnorm(vadd(vmul(u, -0.5 * sgn), vmul(z, 0.866))), vnorm(vadd(vmul(u, -0.5 * sgn), vmul(z, -0.866)))];
    const [c1a, c1b] = dirs(1);
    const [c2a, c2b] = dirs(-1);
    P.Cm = vfrom(P.C1, c1a, 1.5);
    P.H1 = vfrom(P.C1, c1b, 1.08);
    P.Cp1 = vfrom(P.C2, c2a, 1.48);
    P.H2 = vfrom(P.C2, c2b, 1.08);
    /* Me3P=O tetrahedral */
    const uo = vnorm(vsub(F1.O, F1.P));
    P.O = vfrom(P.P, uo, 1.49);
    const d = tet3(vmul(uo, -1), [0, 0, 1], 0);
    Object.assign(P, assign(P.P, d, T2, 1.8));
  }
  const F = [R, T, F1, T2, P];
  const heavy: [string, string][] = [['P', 'Mx'], ['P', 'My'], ['P', 'Mz'], ['C1', 'Cm']];
  const TW = [0, 0, -30, -45, -55];
  return F.map((p, s) => {
    const o = addH(p, heavy, { Mx: ['Hx1', 'Hx2', 'Hx3'], My: ['Hy1', 'Hy2', 'Hy3'], Mz: ['Hz1', 'Hz2', 'Hz3'], Cm: ['Hm1', 'Hm2', 'Hm3'] }, memo);
    const u = vnorm(vsub(o.Cp1, o.C2));
    const h = vsub(o.H2, o.C2);
    const v0 = vnorm(vsub(h, vmul(u, vdot(h, u))));
    /* phenyl twisted out of the alkene plane as the cis methyl comes close (Z-alkene strain) */
    const tw = TW[s] * D2R;
    const v = vadd(vmul(v0, Math.cos(tw)), vmul(vcross(u, v0), Math.sin(tw)));
    const c = vfrom(o.Cp1, u, 1.39);
    for (let j = 1; j <= 6; j++) {
      const a = (j - 1) * 60 * D2R;
      o['Cp' + j] = vadd(c, vadd(vmul(u, -1.39 * Math.cos(a)), vmul(v, 1.39 * Math.sin(a))));
      if (j > 1) o['Hp' + j] = vfrom(o['Cp' + j], vsub(o['Cp' + j], c), 1.08);
    }
    /* y up: ring plane vertical, substituent face toward the viewer */
    return Object.fromEntries(Object.entries(o).map(([k, q]) => [k, [q[0], q[1], q[2]] as Vec3]));
  });
}

const F = build();
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const atoms: AtomDef[] = [
  { id: 'P', el: 'P' }, { id: 'O', el: 'O' },
  ...['C1', 'C2', 'Cm', 'Mx', 'My', 'Mz', 'Cp1', 'Cp2', 'Cp3', 'Cp4', 'Cp5', 'Cp6'].map((id) => ({ id, el: 'C' })),
  ...['H1', 'H2', 'Hm1', 'Hm2', 'Hm3', 'Hx1', 'Hx2', 'Hx3', 'Hy1', 'Hy2', 'Hy3', 'Hz1', 'Hz2', 'Hz3', 'Hp2', 'Hp3', 'Hp4', 'Hp5', 'Hp6'].map((id) => ({ id, el: 'H' })),
];
const bonds: BondDef[] = [
  { a: 'P', b: 'C1', o: 2 }, { a: 'C2', b: 'O', o: 2 }, { a: 'C1', b: 'C2', o: 0 }, { a: 'P', b: 'O', o: 0 },
  { a: 'P', b: 'Mx', o: 1 }, { a: 'P', b: 'My', o: 1 }, { a: 'P', b: 'Mz', o: 1 }, { a: 'C1', b: 'Cm', o: 1 }, { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C2', b: 'Cp1', o: 1 },
  ...hb('Mx', ['Hx1', 'Hx2', 'Hx3']), ...hb('My', ['Hy1', 'Hy2', 'Hy3']), ...hb('Mz', ['Hz1', 'Hz2', 'Hz3']), ...hb('Cm', ['Hm1', 'Hm2', 'Hm3']),
  { a: 'Cp1', b: 'Cp2', o: 2, ref: '@ring' }, { a: 'Cp2', b: 'Cp3', o: 1 }, { a: 'Cp3', b: 'Cp4', o: 2, ref: '@ring' }, { a: 'Cp4', b: 'Cp5', o: 1 }, { a: 'Cp5', b: 'Cp6', o: 2, ref: '@ring' }, { a: 'Cp6', b: 'Cp1', o: 1 },
  ...[2, 3, 4, 5, 6].map((j) => ({ a: 'Cp' + j, b: 'Hp' + j, o: 1 })),
];
const lps: LpDef[] = [
  { id: 'o1', atom: 'O', away: 'C2', ang: 60, az: 0, ref: 'H2' }, { id: 'o2', atom: 'O', away: 'C2', ang: 60, az: 180, ref: 'H2' },
];
const B2 = (a: string, b: string) => [a, b] as [string, string];
const keyframes: Keyframe[] = [
  {
    title: '叶立德 Me₃P=CHCH₃ + PhCHO', pos: F[0], arrows: ['a1', 'a2'], orbs: ['fmo'], ep: 0,
    text: '非稳定叶立德（C 上只有烷基）：P=C 键高度极化（P⁺–C⁻ 的内鎓盐共振式贡献大），碳亲核性很强。无锂盐条件下，主流观点是叶立德与醛直接发生 [2+2] 环加成生成氧杂磷杂环丁烷。',
    orb: '叶立德 HOMO（碳上系数大）与醛 C=O 的 π*（碳上系数大）同相重叠形成 C–C 键；同时 O 的孤对电子与 P 的 σ*（P–C）作用形成 P–O 键（定性示意）。',
  },
  {
    title: '过渡态 TS1‡（不同步的 [2+2]）', ts: true, pos: F[1], bonds: { 'C1-C2': 0.5, 'P-O': 0.3, 'P-C1': 1.5, 'C2-O': 1.5 }, q: { P: 'δ+', O: 'δ−' }, arrows: ['a1', 'a2'], orbs: ['fmo'], ep: 0.25,
    text: 'C–C 键形成领先于 P–O 键。过渡态有一定折叠（puckered）：醛的苯基与叶立德的甲基都处在远离 P 上取代基的一侧，于是生成顺式（cis）氧杂磷杂环丁烷——这一步不可逆，决定了 Z 选择性。',
  },
  {
    title: '顺式氧杂磷杂环丁烷（OPA）', pos: F[2], bonds: { 'C1-C2': 1, 'P-O': 1, 'P-C1': 1, 'C2-O': 1 }, lpSpec: { o1: { tet: ['C2', 'P'], k: 0 }, o2: { tet: ['C2', 'P'], k: 1 } }, arrows: ['b1', 'b2'], ep: 0.5,
    text: '四元环中间体，P 为三角双锥（五配位），环上的 O 位于直立位置。低温下可以用 ³¹P NMR 观察到。苯基与甲基在环的同侧（顺式）。',
  },
  {
    title: '过渡态 TS2‡（顺式环逆转）', ts: true, pos: F[3], bonds: { 'C1-C2': 1.5, 'P-O': 1.5, 'P-C1': 0.5, 'C2-O': 0.5 }, lpSpec: { o1: { away: 'P', ang: 60, az: 0, ref: 'Mx' }, o2: { away: 'P', ang: 60, az: 180, ref: 'Mx' } }, q: { P: 'δ+', O: 'δ−' }, arrows: ['b1', 'b2'], ep: 0.75,
    text: 'P–C 与 C–O 键同时断裂（syn-cycloreversion），立体专一：顺式 OPA 只能给出 Z-烯烃。驱动力是极强的 P=O 键。',
  },
  {
    title: '(Z)-1-苯基丙烯 + Me₃P=O', pos: F[4], bonds: { 'C1-C2': 2, 'P-O': 2, 'P-C1': 0, 'C2-O': 0 }, ep: 1,
    text: '非稳定叶立德、无锂盐条件下以 Z-烯烃为主。另一种观点（存在争议）：先生成内鎓盐（betaine）再闭环；锂盐存在时内鎓盐可能参与，并使 Z 选择性下降（“立体化学漂移”）。',
  },
];
const rx: Reaction = {
  id: 'wittig',
  module: 'carbonyl',
  equation: 'PhCHO + Ph₃P=CHCH₃（无盐条件）→ (Z)-PhCH=CHCH₃ + Ph₃P=O（图中 Ph₃P 画成 Me₃P）',
  netCharge: 0,
  atoms, bonds, lps, keyframes,
  centers: { ring: ['Cp1', 'Cp2', 'Cp3', 'Cp4', 'Cp5', 'Cp6'] },
  view: { target: [1.2, 0.8, 0.4], dir: [0.25, 0.3, 0.92], dist: 17 },
  orbitals: [
    {
      id: 'fmo',
      lobes: [
        { at: 'C1', toward: 'C2', len: 0.9, w: 0.52, ph: 1 }, { at: 'C1', away: 'C2', len: 0.6, w: 0.42, ph: -1 },
        { at: 'C2', toward: 'C1', len: 0.85, w: 0.5, ph: 1 }, { at: 'C2', away: 'C1', len: 0.6, w: 0.42, ph: -1 },
        { at: 'O', toward: 'P', len: 0.6, w: 0.4, ph: 1 }, { at: 'P', toward: 'O', len: 0.7, w: 0.44, ph: 1 },
      ],
    },
  ],
  arrows: [
    { id: 'a1', from: { bond: B2('P', 'C1') }, to: { bond: B2('C1', 'C2') }, bend: 0.45 },
    { id: 'a2', from: { bond: B2('C2', 'O') }, to: { bond: B2('P', 'O') }, bend: 0.45 },
    { id: 'b1', from: { bond: B2('P', 'C1') }, to: { bond: B2('C1', 'C2') }, bend: 0.45 },
    { id: 'b2', from: { bond: B2('C2', 'O') }, to: { bond: B2('P', 'O') }, bend: 0.45 },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.52, type: 'R', label: '叶立德 + 醛' },
      { id: 'TS1', x: 0.25, E: 0.66, type: 'TS', label: 'TS1‡（[2+2]）' },
      { id: 'I1', x: 0.5, E: 0.3, type: 'I', label: 'cis-OPA' },
      { id: 'TS2', x: 0.75, E: 0.64, type: 'TS', label: 'TS2‡（环逆转）' },
      { id: 'P', x: 1, E: 0.04, type: 'P', label: 'Z-烯烃 + R₃P=O' },
    ],
  },
  caveats: ['Ph₃P 画成 Me₃P；叶立德的生成（膦盐 + 强碱）未画出。', 'OPA 形成与分解哪一步决速随体系而变（待核实）；内鎓盐路径存在争议。'],
  factors: [
    {
      id: 'ylide', label: '叶立德类型（Ylide）', def: 0,
      options: [
        { label: '非稳定（Ph₃P=CHCH₃，本例）', text: 'OPA 形成不可逆、动力学控制，Z-烯烃为主。' },
        { label: '半稳定（Ph₃P=CHPh）', dE: { TS1: 0.04, I1: 0.08 }, text: 'E/Z 混合物，选择性差。' },
        { label: '稳定（Ph₃P=CHCO₂Et）', dE: { R: -0.1, TS1: 0.1, I1: 0.14, TS2: -0.04 }, text: '叶立德因共轭而稳定、亲核性弱，过渡态较晚，反式 OPA 更有利，以 E-烯烃为主；对酮反应很慢。', jump: 'hwe' },
      ],
    },
    {
      id: 'salt', label: '锂盐（Li⁺）', def: 0,
      options: [
        { label: '无盐（NaHMDS / KHMDS 生成叶立德）', text: 'Z 选择性高。' },
        { label: '有 LiBr（n-BuLi 生成叶立德）', dE: { I1: 0.06 }, text: 'Li⁺ 与氧配位，可能经内鎓盐-锂加合物，使 OPA 形成可逆，Z 选择性下降（机理存在争议）。' },
      ],
    },
    {
      id: 'mod', label: '改进方法', def: 0,
      options: [
        { label: 'Wittig（本例）', text: '得到 Z-烯烃（非稳定叶立德）。' },
        { label: 'Schlosser 改进', text: '在低温下用 PhLi 使锂内鎓盐去质子化、再质子化，转成 threo 构型，最终得到 E-烯烃。' },
      ],
    },
  ],
};
export default rx;
