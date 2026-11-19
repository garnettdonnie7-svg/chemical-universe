import type { AtomDef, BondDef, LpDef, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, vadd, vcross, vdot, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Reformatsky reaction: BrCH2CO2Et + Zn → BrZnCH2CO2Et ⇌ zinc enolate; + PhCHO → zinc alkoxide →（H3O⁺）
 * ethyl 3-hydroxy-3-phenylpropanoate.
 * Steps: Zn insertion into C–Br (surface process, drawn as one atom) → 1,3-shift C-bound → O-bound zinc enolate →
 *        aldehyde O coordinates Zn → C–C bond formation through a six-membered chair-like TS.
 * Zn–O bonds are drawn as dative with O⁻ / Zn⁺ bookkeeping (as for Mg in M01).
 * Chair ring: Zn (0°), Oc (60°), Cc (120°), Ca (180°), Cal (240°), Oal (300°) in the xy plane, alternating ±z.
 */
const Z: Vec3 = [0, 0, 1];
const lerpV = (a: Vec3, b: Vec3, t: number): Vec3 => vadd(vmul(a, 1 - t), vmul(b, t));
function nerf(a: Vec3, b: Vec3, c: Vec3, len: number, ang: number, dih: number): Vec3 {
  const bc = vnorm(vsub(c, b));
  const n = vnorm(vcross(vsub(b, a), bc));
  const m = vcross(n, bc);
  const A = ang * D2R;
  const T = dih * D2R;
  return vadd(c, vadd(vmul(bc, -len * Math.cos(A)), vadd(vmul(m, len * Math.sin(A) * Math.cos(T)), vmul(n, len * Math.sin(A) * Math.sin(T)))));
}
const ring = (i: number, r = 1.78): Vec3 => [r * Math.cos(i * 60 * D2R), r * Math.sin(i * 60 * D2R), i % 2 ? -0.32 : 0.32];
const radial = (i: number): Vec3 => vnorm([Math.cos(i * 60 * D2R), Math.sin(i * 60 * D2R), 0]);
function ph(C: Vec3, u: Vec3, hint: Vec3): Pos {
  const [U, V] = basis(u, hint);
  const c = vfrom(C, U, 1.39);
  const o: Pos = {};
  for (let k = 1; k <= 6; k++) {
    const a = (k - 1) * 60 * D2R;
    o['A' + k] = vadd(c, vadd(vmul(U, -1.39 * Math.cos(a)), vmul(V, 1.39 * Math.sin(a))));
  }
  [2, 3, 4, 5, 6].forEach((k) => (o['HA' + k] = vfrom(o['A' + k], vsub(o['A' + k], c), 1.08)));
  return o;
}
/* sp2 CH2 hydrogens on C bonded to X, in the plane containing X and ref */
const ch2 = (C: Vec3, X: Vec3, ref: Vec3): [Vec3, Vec3] => {
  const u = vnorm(vsub(X, C));
  const r = vsub(ref, C);
  const v = vnorm(vsub(r, vmul(u, vdot(r, u))));
  return [vfrom(C, vadd(vmul(u, -0.5), vmul(v, 0.866)), 1.08), vfrom(C, vadd(vmul(u, -0.5), vmul(v, -0.866)), 1.08)];
};

/* ---------- ester fragment ---------- */
const ZN = ring(0);
/* enolate / chair positions */
const Oc2 = ring(1);
const Cc2 = ring(2);
const Ca2 = ring(3);
const esterTail = (ref: Vec3, Cc: Vec3, Oe: Vec3): Pos => {
  const Ce1 = nerf(ref, Cc, Oe, 1.45, 116, 180);
  return { Oe, Ce1, Ce2: nerf(Cc, Oe, Ce1, 1.52, 109, 180) };
};
const enolate = (): Pos => {
  const Oe = vfrom(Cc2, vadd(radial(2), [0, 0, 0.25]), 1.36);
  return { Oc: Oc2, Cc: Cc2, Ca: Ca2, ...esterTail(Oc2, Cc2, Oe) };
};
/* C-bound BrZn–CH2CO2Et */
const vCa = vnorm([-0.3, 0.95, 0.1]);
const wBr = vnorm([-0.35, -0.55, 0.76]);
const cBound = (Zn: Vec3, Ca: Vec3, Br: Vec3): Pos => {
  const Cc = nerf(Br, Zn, Ca, 1.49, 110, 180);
  const Oc = nerf(Zn, Ca, Cc, 1.21, 124, 0);
  const Oe = nerf(Zn, Ca, Cc, 1.34, 111, 180);
  return { Ca, Cc, Oc, ...esterTail(Oc, Cc, Oe) };
};
const CaI1 = vfrom(ZN, vCa, 2.0);
const BrI1 = vfrom(ZN, wBr, 2.35);
const I1 = cBound(ZN, CaI1, BrI1);
/* R: C–Br intact, Zn approaching the C–Br bond side-on */
const CaR = vfrom(ZN, vCa, 3.6);
const BrR = vfrom(CaR, vnorm(vadd(vmul(vCa, -0.55), wBr)), 1.95);
const R0 = cBound(vfrom(CaR, vCa, -2.0), CaR, BrR);
const BrTS = vfrom(ZN, vnorm(vadd(wBr, vmul(vCa, 0.45))), 2.55);
const CaTS = vfrom(ZN, vCa, 2.45);
const TS1 = cBound(vfrom(CaTS, vCa, -2.0), CaTS, BrTS);
const ENOL = enolate();
const lerpP = (a: Pos, b: Pos, t: number): Pos => Object.fromEntries(Object.keys(a).map((k) => [k, lerpV(a[k], b[k], t)]));

/* aldehyde: Cal / Oal at the chair sites (Cal pushed out along its radial direction by `out`) */
const AX: Vec3 = Z; // Cal (ring site 4, z = +0.32) carries H axial (+z), Ph equatorial
const aldehyde = (out: number, cc: number, far = false): Pos => {
  const base = far ? vadd(ring(4), [-1.8, -2.6, 1.2]) : vfrom(ring(4), radial(4), out);
  const Oal = far ? vadd(ring(5), [-1.8, -2.6, 1.2]) : vfrom(base, vsub(ring(5), ring(4)), cc);
  const Cal = base;
  const eq = vnorm(vadd(radial(4), [0, 0, -0.35]));
  const o: Pos = { Cal, Oal, Hal: vfrom(Cal, vnorm(vadd(AX, vmul(radial(4), 0.25))), 1.1) };
  return { ...o, ...ph(vfrom(Cal, eq, 1.49), eq, AX) };
};

/* ---------- frames ---------- */
const BrSide = vfrom(ZN, vnorm([0.75, -0.2, 0.62]), 2.35);
const CaP = vfrom(ring(4), vsub(ring(3), ring(4)), 1.54);
const FR: Pos[] = [
  { Zn: ZN, Br: BrR, ...R0, ...aldehyde(0, 1.22, true) },
  { Zn: ZN, Br: BrTS, ...TS1, ...aldehyde(0, 1.22, true) },
  { Zn: ZN, Br: BrI1, ...I1, ...aldehyde(0, 1.22, true) },
  { Zn: ZN, Br: lerpV(BrI1, BrSide, 0.5), ...lerpP(I1, ENOL, 0.5), ...aldehyde(0, 1.22, true) },
  { Zn: ZN, Br: BrSide, ...ENOL, ...aldehyde(0, 1.22, true) },
  { Zn: ZN, Br: BrSide, ...ENOL, ...lerpP(aldehyde(0, 1.22, true), aldehyde(1.4, 1.22), 0.55) },
  { Zn: ZN, Br: BrSide, ...ENOL, ...aldehyde(1.0, 1.23) },
  { Zn: ZN, Br: BrSide, ...ENOL, Ca: vfrom(ring(3), radial(4), 0.12), ...aldehyde(0.35, 1.3) },
  { Zn: ZN, Br: BrSide, ...ENOL, Oc: vfrom(ZN, vsub(Oc2, ZN), 2.9), Ca: CaP, ...((): Pos => { const a = aldehyde(0, 1.42); return a; })() },
];
const memo: Record<string, Vec3> = {};
const P = FR.map((f, i) => {
  const o: Pos = { ...f };
  /* Ca hydrogens: sp3 in R–I1 (Br/Zn, Cc) and in the product (Cc, Cal); sp2 in the enolate frames */
  const heavy: [string, string][] = [['Oe', 'Ce1'], ['Ce1', 'Ce2']];
  const hs: Record<string, string[]> = { Ce1: ['He1', 'He2'], Ce2: ['He3', 'He4', 'He5'] };
  if (i <= 2) {
    heavy.push(['Ca', 'Cc'], ['Ca', i === 0 ? 'Br' : 'Zn']);
    hs.Ca = ['Ha1', 'Ha2'];
  } else if (i === 8) {
    heavy.push(['Ca', 'Cc'], ['Ca', 'Cal']);
    hs.Ca = ['Ha1', 'Ha2'];
  } else {
    let [h1, h2] = ch2(o.Ca, o.Cc, vadd(o.Ca, Z));
    if (memo.Ha1 && vdot(vsub(h1, o.Ca), memo.Ha1) < vdot(vsub(h2, o.Ca), memo.Ha1)) [h1, h2] = [h2, h1];
    o.Ha1 = h1;
    o.Ha2 = h2;
  }
  heavy.push(['Oe', 'Cc']);
  const r = addH(o, heavy, hs, memo);
  if (i > 2 && i < 8) {
    memo.Ha1 = vnorm(vsub(r.Ha1, r.Ca));
    memo.Ha2 = vnorm(vsub(r.Ha2, r.Ca));
  }
  return r;
});

/* ---------- atoms & bonds ---------- */
const atoms: AtomDef[] = [
  { id: 'Zn', el: 'Zn' }, { id: 'Br', el: 'Br' },
  ...['Ca', 'Cc', 'Ce1', 'Ce2', 'Cal', 'A1', 'A2', 'A3', 'A4', 'A5', 'A6'].map((id) => ({ id, el: 'C' })),
  ...['Oc', 'Oe', 'Oal'].map((id) => ({ id, el: 'O' })),
  ...['Ha1', 'Ha2', 'He1', 'He2', 'He3', 'He4', 'He5', 'Hal', 'HA2', 'HA3', 'HA4', 'HA5', 'HA6'].map((id) => ({ id, el: 'H' })),
];
const bonds: BondDef[] = [
  { a: 'Ca', b: 'Br', o: 1 }, { a: 'Ca', b: 'Cc', o: 1 }, { a: 'Cc', b: 'Oc', o: 2 }, { a: 'Cc', b: 'Oe', o: 1 }, { a: 'Oe', b: 'Ce1', o: 1 }, { a: 'Ce1', b: 'Ce2', o: 1 },
  { a: 'Ca', b: 'Ha1', o: 1 }, { a: 'Ca', b: 'Ha2', o: 1 }, { a: 'Ce1', b: 'He1', o: 1 }, { a: 'Ce1', b: 'He2', o: 1 }, { a: 'Ce2', b: 'He3', o: 1 }, { a: 'Ce2', b: 'He4', o: 1 }, { a: 'Ce2', b: 'He5', o: 1 },
  { a: 'Cal', b: 'Oal', o: 2 }, { a: 'Cal', b: 'Hal', o: 1 }, { a: 'Cal', b: 'A1', o: 1 },
  { a: 'A1', b: 'A2', o: 2, ref: '@A' }, { a: 'A2', b: 'A3', o: 1 }, { a: 'A3', b: 'A4', o: 2, ref: '@A' }, { a: 'A4', b: 'A5', o: 1 }, { a: 'A5', b: 'A6', o: 2, ref: '@A' }, { a: 'A6', b: 'A1', o: 1 },
  ...[2, 3, 4, 5, 6].map((k) => ({ a: 'A' + k, b: 'HA' + k, o: 1 })),
  { a: 'Zn', b: 'Br', o: 0 }, { a: 'Zn', b: 'Ca', o: 0 }, { a: 'Zn', b: 'Oc', o: 0, dative: 'Oc' }, { a: 'Zn', b: 'Oal', o: 0, dative: 'Oal' }, { a: 'Ca', b: 'Cal', o: 0 },
];
const lps: LpDef[] = [
  { id: 'br1', atom: 'Br', away: 'Ca', ang: 70.5, az: 0, hint: Z }, { id: 'br2', atom: 'Br', away: 'Ca', ang: 70.5, az: 120, hint: Z }, { id: 'br3', atom: 'Br', away: 'Ca', ang: 70.5, az: 240, hint: Z },
  { id: 'brZ', atom: 'Br', toward: 'Zn', on: 0 },
  { id: 'oc1', atom: 'Oc', away: 'Cc', ang: 60, az: 0, ref: 'Zn' }, { id: 'oc2', atom: 'Oc', away: 'Cc', ang: 60, az: 180, ref: 'Zn' }, { id: 'oc3', atom: 'Oc', away: 'Cc', ang: 75, az: 240, ref: 'Zn', on: 0 },
  { id: 'oe1', atom: 'Oe', tet: ['Cc', 'Ce1'], k: 0 }, { id: 'oe2', atom: 'Oe', tet: ['Cc', 'Ce1'], k: 1 },
  { id: 'oa1', atom: 'Oal', away: 'Cal', ang: 60, az: 0, ref: 'Zn' }, { id: 'oa2', atom: 'Oal', away: 'Cal', ang: 60, az: 180, ref: 'Zn' }, { id: 'oa3', atom: 'Oal', away: 'Cal', ang: 75, az: 240, ref: 'Zn', on: 0 },
  { id: 'znLP', atom: 'Zn', toward: 'Ca' },
];
const nt = (t: string): NoteDef[] => [{ id: 'ox', at: 'Zn', off: [1.2, -1.0, 1.6], text: t }];

const rx: Reaction = {
  id: 'reformatsky',
  module: 'organometallic',
  netCharge: 0,
  equation: 'BrCH₂CO₂Et + Zn → 锌烯醇盐；+ PhCHO → 锌醇盐 →（H₃O⁺）PhCH(OH)CH₂CO₂Et',
  view: { target: [-0.6, 0.2, 0.2], dir: [0.1, -0.35, 0.93], dist: 20 },
  atoms,
  bonds,
  centers: { A: ['A1', 'A2', 'A3', 'A4', 'A5', 'A6'], en: ['Ca', 'Cc', 'Oc'] },
  lps,
  orbitals: [
    {
      id: 'za',
      lobes: [
        { at: 'Ca', dir: Z, len: 0.75, w: 0.45, ph: 1 }, { at: 'Ca', dir: [0, 0, -1], len: 0.75, w: 0.45, ph: -1 },
        { at: 'Cal', dir: Z, len: 0.6, w: 0.4, ph: 1 }, { at: 'Cal', dir: [0, 0, -1], len: 0.6, w: 0.4, ph: -1 },
        { at: 'Oal', dir: Z, len: 0.42, w: 0.3, ph: -1 }, { at: 'Oal', dir: [0, 0, -1], len: 0.42, w: 0.3, ph: 1 },
      ],
      nodes: [{ between: ['Cal', 'Oal'], f: 0.5, r: 0.38 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'znLP' }, to: { bond: ['Zn', 'Ca'] }, bend: 0.4 },
    { id: 'a2', from: { bond: ['Ca', 'Br'] }, to: { bond: ['Zn', 'Br'] }, bend: 0.4 },
    { id: 's1', from: { bond: ['Zn', 'Ca'] }, to: { bond: ['Ca', 'Cc'] }, bend: 0.45 },
    { id: 's2', from: { bond: ['Cc', 'Oc'] }, to: { atom: 'Oc' }, bend: 0.4 },
    { id: 's3', from: { lp: 'oc1' }, to: { atom: 'Zn' }, bend: 0.4 },
    { id: 'k1', from: { lp: 'oa1' }, to: { atom: 'Zn' }, bend: 0.4 },
    { id: 'c1', from: { bond: ['Ca', 'Cc'] }, to: { bond: ['Ca', 'Cal'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'c2', from: { bond: ['Cal', 'Oal'] }, to: { atom: 'Oal' }, side: [0, 0, 1], bend: 0.45 },
    { id: 'c3', from: { bond: ['Zn', 'Oc'] }, to: { bond: ['Cc', 'Oc'] }, bend: 0.45 },
  ],
  keyframes: [
    {
      title: '溴乙酸乙酯 + Zn；苯甲醛', pos: P[0], arrows: ['a1', 'a2'], notes: nt('Zn(0)'), ep: 0,
      text: '锌（需活化，如 TMSCl、I₂ 或酸洗）在表面插入 C–Br 键。图中只画一个 Zn 原子；表面过程实际经单电子转移（示意）。',
    },
    { title: 'Zn 插入 C–Br（TS1‡）', ts: true, pos: P[1], bonds: { 'Ca-Br': 0.5, 'Zn-Ca': 0.5, 'Zn-Br': 0.5 }, lp: { znLP: 0.5 }, arrows: ['a1', 'a2'], notes: nt('Zn(0)→Zn(II)'), ep: 0.12, text: '三中心示意过渡态。' },
    {
      title: 'BrZn–CH₂CO₂Et（C-键合）', pos: P[2], bonds: { 'Ca-Br': 0, 'Zn-Ca': 1, 'Zn-Br': 1 }, lp: { znLP: 0 }, arrows: ['s1', 's2', 's3'], notes: nt('Zn(II)'), ep: 0.24,
      text: 'Reformatsky 试剂。有机锌比格氏试剂温和得多：不进攻酯基，所以溴代酯能与锌共存。',
    },
    { title: '1,3-迁移（TS2‡）', ts: true, pos: P[3], bonds: { 'Zn-Ca': 0.5, 'Zn-Oc': 0.5, 'Ca-Cc': 1.5, 'Cc-Oc': 1.5 }, lp: { oc3: 0.5, oc1: 0.5 }, q: { Oc: 'δ−', Zn: 'δ+' }, arrows: ['s1', 's2', 's3'], notes: nt('Zn(II)'), ep: 0.34, text: 'Zn 从碳转到氧上。' },
    {
      title: 'O-锌烯醇盐', pos: P[4], bonds: { 'Zn-Ca': 0, 'Zn-Oc': 1, 'Ca-Cc': 2, 'Cc-Oc': 1 }, lp: { oc3: 1, oc1: 0 }, q: { Oc: '−', Zn: '+' }, arrows: ['k1'], notes: nt('Zn(II)'), ep: 0.44,
      text: '溶液中 Reformatsky 试剂以 O-锌烯醇盐（常为二聚体）存在。O⁻ / Zn⁺ 只用于记账。',
    },
    { title: '醛配位（TS3‡）', ts: true, pos: P[5], bonds: { 'Zn-Oal': 0.5 }, lp: { oa1: 0.5 }, q: { Oc: '−', Zn: '+' }, arrows: ['k1'], notes: nt('Zn(II)'), ep: 0.53, text: '苯甲醛的羰基氧配位到 Zn 上。' },
    {
      title: '醛–锌烯醇盐络合物', pos: P[6], bonds: { 'Zn-Oal': 1 }, lp: { oa1: 0 }, q: { Oc: '−', Zn: '+' }, arrows: ['c1', 'c2', 'c3'], orbs: ['za'], notes: nt('Zn(II)'), ep: 0.62,
      text: 'Zn 把烯醇盐和醛拉到一起，形成六元环（类似 Zimmerman–Traxler 椅式）；苯基占平伏位。',
      orb: '烯醇盐 HOMO（α-碳 Ca 系数大，定性示意）与醛 C=O π*（羰基碳系数大）同相重叠。',
    },
    { title: 'C–C 键形成（TS4‡）', ts: true, pos: P[7], bonds: { 'Ca-Cal': 0.5, 'Ca-Cc': 1.5, 'Cc-Oc': 1.5, 'Cal-Oal': 1.5, 'Zn-Oc': 0.5 }, lp: { oa3: 0.5, oc3: 0.5, oc1: 0.5 }, q: { Oc: 'δ−', Oal: 'δ−', Zn: '+' }, arrows: ['c1', 'c2', 'c3'], orbs: ['za'], notes: nt('Zn(II)'), ep: 0.78, text: '椅式六元环过渡态：Ca–Cal 键形成，C=O 恢复在酯上，负电荷转移到醛的氧上。' },
    {
      title: '锌醇盐（β-羟基酯的锌盐）', pos: P[8], bonds: { 'Ca-Cal': 1, 'Ca-Cc': 1, 'Cc-Oc': 2, 'Cal-Oal': 1, 'Zn-Oc': 0 }, lp: { oc3: 0, oc1: 1, oa3: 1 }, q: { Oal: '−', Zn: '+' }, notes: nt('Zn(II)'), ep: 1,
      text: '得到锌醇盐，酸化（H₃O⁺）后为 3-羟基-3-苯基丙酸乙酯（外消旋）。产物 β-羟基酯不再被锌试剂进攻。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.6, type: 'R', label: 'BrCH₂CO₂Et + Zn' },
      { id: 'TS1', x: 0.12, E: 0.72, type: 'TS', label: '插入‡' },
      { id: 'I1', x: 0.24, E: 0.4, type: 'I', label: 'C-锌' },
      { id: 'TS2', x: 0.34, E: 0.5, type: 'TS', label: '‡' },
      { id: 'I2', x: 0.44, E: 0.36, type: 'I', label: 'O-锌烯醇盐' },
      { id: 'TS3', x: 0.53, E: 0.4, type: 'TS', label: '‡' },
      { id: 'I3', x: 0.62, E: 0.32, type: 'I', label: '络合物' },
      { id: 'TS4', x: 0.78, E: 0.52, type: 'TS', label: 'C–C‡' },
      { id: 'P', x: 1, E: 0.08, type: 'P', label: '锌醇盐' },
    ],
  },
  caveats: [
    'Zn 表面画成一个原子；插入 C–Br 的真实过程为表面单电子转移，图中画成三中心示意过渡态。',
    'Reformatsky 试剂在晶体和溶液中多为 C/O 桥连的二聚体；本页用单体的 C-键合 → O-键合表示。Zn–O 键按配位键画，O⁻ / Zn⁺ 只用于记账。',
    '加成画成六元椅式过渡态（与 Zimmerman–Traxler 模型类比，示意）；本例 Ca 为 CH₂，产物只有一个手性中心，为外消旋体。',
  ],
  factors: [
    {
      id: 'metal', label: '金属（Metal）', def: 0,
      options: [
        { label: 'Zn（本例）', text: '有机锌温和，不进攻酯，只与醛酮加成。' },
        { label: 'Mg（格氏条件）', dE: { TS1: -0.1 }, text: '有机镁太活泼，会进攻自身的酯基（自缩合）；溴代酯不能做成格氏试剂。', jump: 'grignard' },
      ],
    },
    {
      id: 'elec', label: '亲电试剂（Electrophile）', def: 0,
      options: [
        { label: '醛（本例）', text: '反应快。' },
        { label: '酮', dE: { TS4: 0.1 }, text: '也能加成，较慢；生成叔醇。' },
        { label: '酯', dE: { TS4: 0.35 }, text: '锌烯醇盐几乎不与酯反应（区别于 Claisen 缩合中的烯醇负离子）。', jump: 'claisen-condensation' },
      ],
    },
    {
      id: 'cmp', label: '比较：碱性烯醇负离子羟醛', def: 0,
      options: [
        { label: '锌烯醇盐（本例）', text: '中性条件生成，不需要强碱。' },
        { label: 'LDA 生成锂烯醇盐', text: '需要低温强碱；Zimmerman–Traxler 模型同样适用。', jump: 'zimmerman-traxler' },
      ],
    },
  ],
};
export default rx;
