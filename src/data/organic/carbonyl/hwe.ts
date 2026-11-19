import type { AtomDef, BondDef, Keyframe, LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, fill2, tet3, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Horner–Wadsworth–Emmons: phosphonate carbanion (MeO)2P(O)CH⁻CO2Me (drawn for (EtO)2P(O)CH⁻CO2Et, Na⁺ omitted)
 * + PhCHO → (E)-methyl cinnamate + (MeO)2PO2⁻.
 * Frames: R, TS1 (C–C bond), I1 (β-alkoxy phosphonate), TS2 (O attacks P), I2 (trans-oxaphosphetane, P five-coordinate,
 * ring O apical), TS3 (cycloreversion), P. The four-membered ring P–C1–C2–O lies in the xy plane; the ester (on C1)
 * sits on +z and the phenyl (on C2) on −z throughout → trans-OPA → (E)-alkene.
 */
const RING = (pc: number, cc: number, co: number, op: number, angC1: number) => {
  const P: Vec3 = [0, 0, 0];
  const C1: Vec3 = [pc, 0, 0];
  const a = (180 - angC1) * D2R;
  const C2: Vec3 = [pc + cc * Math.cos(a), cc * Math.sin(a), 0];
  const d = Math.hypot(C2[0], C2[1]);
  const x = (op * op - co * co + d * d) / (2 * d);
  const h = Math.sqrt(Math.max(op * op - x * x, 0));
  const ex: Vec3 = [C2[0] / d, C2[1] / d, 0];
  const ey: Vec3 = [-ex[1], ex[0], 0];
  return { P, C1, C2, O: vadd(vmul(ex, x), vmul(ey, h)) };
};
function nerf(a: Vec3, b: Vec3, c: Vec3, len: number, ang: number, dih: number): Vec3 {
  const bc = vnorm(vsub(c, b));
  const n = vnorm(vcross(vsub(b, a), bc));
  const m = vcross(n, bc);
  const A = ang * D2R;
  const T = dih * D2R;
  return vadd(c, vadd(vmul(bc, -len * Math.cos(A)), vadd(vmul(m, len * Math.sin(A) * Math.cos(T)), vmul(n, len * Math.sin(A) * Math.sin(T)))));
}
/* assign three directions to ids so that the total motion from `prev` is smallest */
const assign = (c: Vec3, d: Vec3[], prev: Pos | null, ids: string[], len: number[]): Pos => {
  const perms = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
  let best = perms[0];
  let bs = -1e9;
  if (prev)
    for (const q of perms) {
      const sc = ids.reduce((acc, id, i) => acc + vdot(d[q[i]], vnorm(vsub(prev[id], prev.P))), 0);
      if (sc > bs) {
        bs = sc;
        best = q;
      }
    }
  return Object.fromEntries(ids.map((id, i) => [id, vfrom(c, d[best[i]], len[i])]));
};

/* frame table: P–C1, C1–C2, C2–O, O···P, ∠P–C1–C2, sp2 C1?, sp2 C2?, P five-coordinate? */
const TAB = [
  { pc: 1.72, cc: 3.4, co: 1.22, op: 4.2, a: 100, c1: 'sp2', c2: 'sp2', tbp: false },
  { pc: 1.75, cc: 2.2, co: 1.27, op: 3.75, a: 100, c1: 'sp2', c2: 'sp2', tbp: false },
  { pc: 1.82, cc: 1.56, co: 1.36, op: 2.95, a: 104, c1: 'sp3', c2: 'sp3', tbp: false },
  { pc: 1.84, cc: 1.55, co: 1.39, op: 2.2, a: 95, c1: 'sp3', c2: 'sp3', tbp: true },
  { pc: 1.86, cc: 1.55, co: 1.43, op: 1.78, a: 88, c1: 'sp3', c2: 'sp3', tbp: true },
  { pc: 2.25, cc: 1.42, co: 1.9, op: 1.62, a: 90, c1: 'sp3', c2: 'sp3', tbp: true },
];

function build(): Pos[] {
  const memo: Record<string, Vec3> = {};
  const F: Pos[] = [];
  let prevP: Pos | null = null;
  TAB.forEach((t, s) => {
    const p: Pos = { ...RING(t.pc, t.cc, t.co, t.op, t.a) };
    const ax = vnorm(vsub(p.O, p.P));
    if (t.tbp) {
      /* P: ring O apical, OMe (Oa) apical opposite, C1 / Op / Ob equatorial */
      p.Oa = vfrom(p.P, vmul(ax, -1), 1.7);
      const c = vsub(p.C1, p.P);
      const e1 = vnorm(vsub(c, vmul(ax, vdot(c, ax))));
      const e2 = vcross(ax, e1);
      const r = (q: number) => vadd(vmul(e1, Math.cos(q * D2R)), vmul(e2, Math.sin(q * D2R)));
      Object.assign(p, assign(p.P, [vmul(ax, -1), r(120), r(-120)], prevP, ['Oa', 'Op', 'Ob'], [1.7, 1.52, 1.62]));
    } else {
      /* tetrahedral phosphonate */
      const d = tet3(vnorm(vsub(p.P, p.C1)), [0, 0, -1], s <= 1 ? 220 : 240);
      Object.assign(p, assign(p.P, d, prevP, ['Oa', 'Op', 'Ob'], [1.58, 1.48, 1.58]));
    }
    prevP = p;
    /* C1: ester on +z, H on −z */
    if (t.c1 === 'sp2') {
      const u = vnorm(vsub(p.P, p.C1));
      const w: Vec3 = [0, 0, 1];
      p.Ce = vfrom(p.C1, vadd(vmul(u, -0.5), vmul(w, 0.866)), 1.44);
      p.H1 = vfrom(p.C1, vadd(vmul(u, -0.5), vmul(w, -0.866)), 1.08);
    } else {
      let [s1, s2] = fill2(p.C1, p.P, p.C2);
      if (s1[2] < s2[2]) [s1, s2] = [s2, s1];
      p.Ce = vfrom(p.C1, s1, 1.5);
      p.H1 = vfrom(p.C1, s2, 1.09);
    }
    /* C2: phenyl on −z, H on +z */
    if (t.c2 === 'sp2') {
      const n = vnorm(vsub(p.C1, p.C2));
      const o = vnorm(vsub(p.O, p.C2));
      const oo = vnorm(vsub(o, vmul(n, vdot(o, n))));
      const w = vcross(n, oo);
      p.O = vfrom(p.C2, oo, t.co);
      let a = vfrom(p.C2, vadd(vmul(oo, -0.5), vmul(w, 0.866)), 1.48);
      let b = vfrom(p.C2, vadd(vmul(oo, -0.5), vmul(w, -0.866)), 1.1);
      if (a[2] > b[2]) {
        const tmp = vfrom(p.C2, vadd(vmul(oo, -0.5), vmul(w, -0.866)), 1.48);
        b = vfrom(p.C2, vadd(vmul(oo, -0.5), vmul(w, 0.866)), 1.1);
        a = tmp;
      }
      p.Cp1 = a;
      p.H2 = b;
    } else {
      let [s1, s2] = fill2(p.C2, p.C1, p.O);
      if (s1[2] > s2[2]) [s1, s2] = [s2, s1];
      p.Cp1 = vfrom(p.C2, s1, 1.51);
      p.H2 = vfrom(p.C2, s2, 1.1);
    }
    F.push(p);
  });
  /* product: (E)-alkene moves away; phosphate tetrahedral */
  {
    const I = F[4];
    const P: Pos = { ...I };
    const out = vnorm(vsub(vlerp(I.C1, I.C2, 0.5), vlerp(I.P, I.O, 0.5)));
    for (const k of ['C1', 'C2', 'Ce', 'H1', 'Cp1', 'H2']) P[k] = vadd(I[k], vmul(out, 2.9));
    const m = vlerp(P.C1, P.C2, 0.5);
    const u = vnorm(vsub(P.C2, P.C1));
    P.C1 = vfrom(m, u, -0.67);
    P.C2 = vfrom(m, u, 0.67);
    const z = vnorm(vsub([0, 0, 1], vmul(u, vdot([0, 0, 1], u))));
    P.Ce = vfrom(P.C1, vadd(vmul(u, -0.5), vmul(z, 0.866)), 1.47);
    P.H1 = vfrom(P.C1, vadd(vmul(u, -0.5), vmul(z, -0.866)), 1.08);
    P.Cp1 = vfrom(P.C2, vadd(vmul(u, 0.5), vmul(z, -0.866)), 1.47);
    P.H2 = vfrom(P.C2, vadd(vmul(u, 0.5), vmul(z, 0.866)), 1.08);
    const uo = vnorm(vsub(I.O, I.P));
    P.O = vfrom(P.P, uo, 1.5);
    const d = tet3(vmul(uo, -1), [0, 0, 1], 0);
    Object.assign(P, assign(P.P, d, F[5], ['Oa', 'Op', 'Ob'], [1.6, 1.5, 1.6]));
    F.push(P);
  }
  /* ester (C(=O)OMe) on C1, conjugated in the late frames; OMe methyls on P; phenyl */
  return F.map((p) => {
    const ref = p.P;
    p.Oe1 = nerf(ref, p.C1, p.Ce, 1.21, 124, 180);
    p.Oe2 = nerf(ref, p.C1, p.Ce, 1.35, 111, 0);
    p.Cf = nerf(p.C1, p.Ce, p.Oe2, 1.44, 116, 180);
    p.Ma = nerf(p.C1, p.P, p.Oa, 1.43, 120, 180);
    p.Mb = nerf(p.C1, p.P, p.Ob, 1.43, 120, -60);
    const o = addH(p, [['Oa', 'Ma'], ['Ob', 'Mb'], ['Oe2', 'Cf']], { Ma: ['Ha1', 'Ha2', 'Ha3'], Mb: ['Hb1', 'Hb2', 'Hb3'], Cf: ['Hf1', 'Hf2', 'Hf3'] }, memo);
    const u = vnorm(vsub(o.Cp1, o.C2));
    const h = vsub(o.H2, o.C2);
    const v = vnorm(vsub(h, vmul(u, vdot(h, u))));
    const c = vfrom(o.Cp1, u, 1.39);
    for (let j = 1; j <= 6; j++) {
      const a = (j - 1) * 60 * D2R;
      o['Cp' + j] = vadd(c, vadd(vmul(u, -1.39 * Math.cos(a)), vmul(v, 1.39 * Math.sin(a))));
      if (j > 1) o['Hp' + j] = vfrom(o['Cp' + j], vsub(o['Cp' + j], c), 1.08);
    }
    return o;
  });
}

const F = build();
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const atoms: AtomDef[] = [
  { id: 'P', el: 'P' },
  ...['Op', 'Oa', 'Ob', 'O', 'Oe1', 'Oe2'].map((id) => ({ id, el: 'O' })),
  ...['Ma', 'Mb', 'C1', 'C2', 'Ce', 'Cf', 'Cp1', 'Cp2', 'Cp3', 'Cp4', 'Cp5', 'Cp6'].map((id) => ({ id, el: 'C' })),
  ...['Ha1', 'Ha2', 'Ha3', 'Hb1', 'Hb2', 'Hb3', 'Hf1', 'Hf2', 'Hf3', 'H1', 'H2', 'Hp2', 'Hp3', 'Hp4', 'Hp5', 'Hp6'].map((id) => ({ id, el: 'H' })),
];
const bonds: BondDef[] = [
  { a: 'P', b: 'Op', o: 2 }, { a: 'P', b: 'Oa', o: 1 }, { a: 'P', b: 'Ob', o: 1 }, { a: 'Oa', b: 'Ma', o: 1 }, { a: 'Ob', b: 'Mb', o: 1 }, ...hb('Ma', ['Ha1', 'Ha2', 'Ha3']), ...hb('Mb', ['Hb1', 'Hb2', 'Hb3']),
  { a: 'P', b: 'C1', o: 1 }, { a: 'C1', b: 'H1', o: 1 }, { a: 'C1', b: 'Ce', o: 1 }, { a: 'Ce', b: 'Oe1', o: 2 }, { a: 'Ce', b: 'Oe2', o: 1 }, { a: 'Oe2', b: 'Cf', o: 1 }, ...hb('Cf', ['Hf1', 'Hf2', 'Hf3']),
  { a: 'C1', b: 'C2', o: 0 }, { a: 'C2', b: 'O', o: 2 }, { a: 'P', b: 'O', o: 0 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C2', b: 'Cp1', o: 1 },
  { a: 'Cp1', b: 'Cp2', o: 2, ref: '@ring' }, { a: 'Cp2', b: 'Cp3', o: 1 }, { a: 'Cp3', b: 'Cp4', o: 2, ref: '@ring' }, { a: 'Cp4', b: 'Cp5', o: 1 }, { a: 'Cp5', b: 'Cp6', o: 2, ref: '@ring' }, { a: 'Cp6', b: 'Cp1', o: 1 },
  ...[2, 3, 4, 5, 6].map((j) => ({ a: 'Cp' + j, b: 'Hp' + j, o: 1 })),
];
const lps: LpDef[] = [
  { id: 'cl', atom: 'C1', toward: 'C2' },
  { id: 'o1', atom: 'O', away: 'C2', ang: 60, az: 0, ref: 'H2' }, { id: 'o2', atom: 'O', away: 'C2', ang: 60, az: 180, ref: 'H2' }, { id: 'o3', atom: 'O', toward: 'P', on: 0 },
  { id: 'p1', atom: 'Op', away: 'P', ang: 60, az: 0, ref: 'C1' }, { id: 'p2', atom: 'Op', away: 'P', ang: 60, az: 180, ref: 'C1' }, { id: 'p3', atom: 'Op', away: 'P', ang: 90, az: 90, ref: 'C1', on: 0 },
  { id: 'a1', atom: 'Oa', tet: ['P', 'Ma'], k: 0 }, { id: 'a2', atom: 'Oa', tet: ['P', 'Ma'], k: 1 },
  { id: 'b1', atom: 'Ob', tet: ['P', 'Mb'], k: 0 }, { id: 'b2', atom: 'Ob', tet: ['P', 'Mb'], k: 1 },
  { id: 'e1', atom: 'Oe1', away: 'Ce', ang: 60, az: 0, ref: 'Oe2' }, { id: 'e2', atom: 'Oe1', away: 'Ce', ang: 60, az: 180, ref: 'Oe2' },
  { id: 'f1', atom: 'Oe2', tet: ['Ce', 'Cf'], k: 0 }, { id: 'f2', atom: 'Oe2', tet: ['Ce', 'Cf'], k: 1 },
];
const B2 = (a: string, b: string) => [a, b] as [string, string];
const keyframes: Keyframe[] = [
  {
    title: '膦酸酯碳负离子 + PhCHO', pos: F[0], q: { C1: '−' }, arrows: ['a1', 'a2'], orbs: ['add'], ep: 0,
    text: '(EtO)₂P(O)CH₂CO₂Et 的 CH₂ 夹在 P=O 与酯基之间，NaH 即可去质子化（放出 H₂，图中从碳负离子开始）。碳负离子被酯基共轭稳定，但比 Wittig 的稳定叶立德亲核性更强，连酮也能反应。',
    orb: '碳负离子 HOMO（C1 上的孤对 / p 轨道）与醛 C=O 的 π*（碳上系数大）同相重叠（定性示意）。',
  },
  { title: '过渡态 TS1‡（C–C 键形成）', ts: true, pos: F[1], bonds: { 'C1-C2': 0.5, 'C2-O': 1.5 }, lp: { cl: 0.5, o3: 0.5 }, q: { C1: 'δ−', O: 'δ−' }, arrows: ['a1', 'a2'], orbs: ['add'], ep: 0.17, text: '加成是可逆的；两种非对映的加成物之间可以通过逆反应互相转化。' },
  {
    title: 'β-烷氧基膦酸酯（加成物）', pos: F[2], bonds: { 'C1-C2': 1, 'C2-O': 1 }, lp: { cl: 0, o3: 1 }, lpSpec: { o1: { tet: ['C2', 'P'], k: 0 }, o2: { tet: ['C2', 'P'], k: 1 } }, q: { O: '−' }, arrows: ['b1', 'b2'], ep: 0.33,
    text: '烷氧负离子靠近 P。导致 (E)-烯烃的加成物（酯基与苯基在形成的四元环两侧）闭环更快，且加成可逆，于是体系被引向 E 产物。',
  },
  { title: '过渡态 TS2‡（O 进攻 P，闭环）', ts: true, pos: F[3], bonds: { 'P-O': 0.5, 'P-Op': 1.5 }, lp: { o3: 0.5, p3: 0.5 }, q: { O: 'δ−', Op: 'δ−' }, arrows: ['b1', 'b2'], ep: 0.5, text: '一般认为氧杂磷杂环丁烷的形成是决速步（待核实）。' },
  {
    title: '反式氧杂磷杂环丁烷（P 五配位）', pos: F[4], bonds: { 'P-O': 1, 'P-Op': 1 }, lp: { o3: 0, p3: 1 }, lpSpec: { p1: { away: 'P', ang: 70.5, az: 0, ref: 'C1' }, p2: { away: 'P', ang: 70.5, az: 120, ref: 'C1' }, p3: { away: 'P', ang: 70.5, az: 240, ref: 'C1' } },
    q: { Op: '−' }, arrows: ['c1', 'c2', 'c3'], ep: 0.67, text: '四元环中酯基与苯基处于反式（环的两侧），环上的 O 位于三角双锥的直立位置。',
  },
  { title: '过渡态 TS3‡（环逆转）', ts: true, pos: F[5], bonds: { 'P-C1': 0.5, 'C2-O': 0.5, 'C1-C2': 1.5, 'P-Op': 1.5 }, lp: { p3: 0.5 }, q: { Op: 'δ−', O: 'δ−' }, arrows: ['c1', 'c2', 'c3'], ep: 0.83, text: 'P–C 与 C–O 键同时断裂，立体专一：反式 OPA 给出 E-烯烃。' },
  {
    title: '(E)-肉桂酸甲酯 + (MeO)₂PO₂⁻', pos: F[6], bonds: { 'P-C1': 0, 'C2-O': 0, 'C1-C2': 2, 'P-Op': 2 }, lp: { p3: 0, o3: 1 },
    lpSpec: { p1: { away: 'P', ang: 60, az: 0, ref: 'O' }, p2: { away: 'P', ang: 60, az: 180, ref: 'O' }, o1: { away: 'P', ang: 70.5, az: 0, ref: 'Op' }, o2: { away: 'P', ang: 70.5, az: 120, ref: 'Op' }, o3: { away: 'P', ang: 70.5, az: 240, ref: 'Op' } },
    q: { O: '−' }, ep: 1,
    text: '得到 (E)-α,β-不饱和酯。副产物是水溶性的磷酸二酯盐，水洗即可除去（Wittig 的 Ph₃PO 难以分离）——这是 HWE 的实用优点。',
  },
];
const rx: Reaction = {
  id: 'hwe',
  module: 'carbonyl',
  equation: 'PhCHO + (EtO)₂P(O)CH₂CO₂Et / NaH → (E)-PhCH=CHCO₂Et + (EtO)₂PO₂Na（图中乙基画成甲基，Na⁺ 未画出）',
  netCharge: -1,
  atoms, bonds, lps, keyframes,
  centers: { ring: ['Cp1', 'Cp2', 'Cp3', 'Cp4', 'Cp5', 'Cp6'] },
  view: { target: [1.0, 1.0, 0], dir: [0.3, 0.35, 0.89], dist: 18 },
  orbitals: [
    {
      id: 'add',
      lobes: [
        { at: 'C1', toward: 'C2', len: 0.95, w: 0.55, ph: 1 }, { at: 'C1', away: 'C2', len: 0.6, w: 0.42, ph: -1 },
        { at: 'C2', toward: 'C1', len: 0.85, w: 0.5, ph: 1 }, { at: 'C2', away: 'C1', len: 0.65, w: 0.44, ph: -1 },
        { at: 'O', par: ['C2', 'C1'], len: 0.5, w: 0.36, ph: -1 }, { at: 'O', par: ['C1', 'C2'], len: 0.5, w: 0.36, ph: 1 },
      ],
      nodes: [{ between: ['C2', 'O'], f: 0.45, r: 0.42 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'cl' }, to: { bond: B2('C1', 'C2') } },
    { id: 'a2', from: { bond: B2('C2', 'O') }, to: { atom: 'O' }, bend: 0.45 },
    { id: 'b1', from: { lp: 'o3' }, to: { bond: B2('P', 'O') } },
    { id: 'b2', from: { bond: B2('P', 'Op') }, to: { atom: 'Op' }, bend: 0.45 },
    { id: 'c1', from: { lp: 'p3' }, to: { bond: B2('P', 'Op') } },
    { id: 'c2', from: { bond: B2('P', 'C1') }, to: { bond: B2('C1', 'C2') }, bend: 0.45 },
    { id: 'c3', from: { bond: B2('C2', 'O') }, to: { atom: 'O' }, bend: 0.45 },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '碳负离子 + 醛' },
      { id: 'TS1', x: 0.17, E: 0.62, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.33, E: 0.48, type: 'I', label: '加成物' },
      { id: 'TS2', x: 0.5, E: 0.74, type: 'TS', label: 'TS2‡（闭环）' },
      { id: 'I2', x: 0.67, E: 0.4, type: 'I', label: 'trans-OPA' },
      { id: 'TS3', x: 0.83, E: 0.58, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.08, type: 'P', label: '(E)-烯酯' },
    ],
  },
  caveats: ['膦酸酯与羧酸酯的乙基画成甲基；NaH 去质子化一步只在说明中描述；Na⁺ 未画出。', '决速步与 E 选择性的来源为定性描述（待核实）。'],
  factors: [
    {
      id: 'reag', label: '试剂（Reagent）', def: 0,
      options: [
        { label: '(EtO)₂P(O)CH₂CO₂Et（本例）', text: 'E 选择性高。' },
        { label: 'Still–Gennari 试剂 (CF₃CH₂O)₂P(O)CH₂CO₂Me / KHMDS, 18-冠-6', dE: { TS2: -0.14, I2: -0.06, TS3: -0.1 }, text: '强吸电子的三氟乙氧基加快闭环与消除，使第一步加成变得不可逆（动力学控制），转而得到 Z-烯烃。' },
      ],
    },
    {
      id: 'cmp', label: '与 Wittig 比较', def: 0,
      options: [
        { label: 'HWE', text: '碳负离子更亲核，可与酮反应；副产物水溶性。' },
        { label: '稳定 Wittig 叶立德', dE: { TS1: 0.1 }, text: 'Ph₃P=CHCO₂Et 亲核性较弱，对酮反应慢；同样以 E 为主；副产物 Ph₃PO 难除去。', jump: 'wittig' },
      ],
    },
  ],
};
export default rx;
