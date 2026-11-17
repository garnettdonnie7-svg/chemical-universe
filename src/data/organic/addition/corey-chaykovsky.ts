import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, fill1, fill2, tet3, vadd, vcross, vdot, vfrom, vlen, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
/* rigid chair cyclohexane skeleton (as in imine.ts); only C1's exocyclic groups move */
const R0 = 1.446;
const H0 = 0.25;
const RING: Pos = {};
for (let k = 1; k <= 6; k++) {
  const th = (k - 1) * 60 * D2R;
  RING['C' + k] = [R0 * Math.cos(th), k % 2 ? H0 : -H0, R0 * Math.sin(th)];
}
const C1 = RING.C1;
for (let k = 2; k <= 6; k++) {
  const [u, v] = fill2(RING['C' + k], RING['C' + (k - 1)], RING['C' + ((k % 6) + 1)]);
  RING['H' + k + 'a'] = vfrom(RING['C' + k], u, 1.09);
  RING['H' + k + 'b'] = vfrom(RING['C' + k], v, 1.09);
}
const d0 = fill1(C1, RING.C2, RING.C6);
const [fa, fb] = fill2(C1, RING.C2, RING.C6);
const ax = fa[1] > fb[1] ? fa : fb;
const eq = fa[1] > fb[1] ? fb : fa;
let n1 = vnorm(vcross(vsub(RING.C2, C1), vsub(RING.C6, C1)));
if (vdot(n1, ax) < 0) n1 = vmul(n1, -1);

/**
 * ylide / betaine / epoxide geometry. The ylide CH2 (Cy) adds along the equatorial direction; the oxygen ends
 * axial. S is kept anti-periplanar to O about the C1–Cy bond so that O⁻ can displace it from the back.
 */
function frame(o: { dO: number; mO: number; dY: number; dS: number; flip: number; sAway?: number }): Pos {
  const Oc = vfrom(C1, vnorm(vlerp(d0, ax, o.mO)), o.dO);
  const Cy = vfrom(C1, eq, o.dY);
  const uOut = vnorm(vsub(Cy, C1));
  const back = vnorm(vsub(vsub(C1, Oc), vmul(uOut, vdot(vsub(C1, Oc), uOut))));
  const dS = vnorm(vadd(vmul(uOut, 1 / 3), vmul(back, 0.943)));
  const S = vfrom(Cy, dS, o.dS + (o.sAway ?? 0));
  /* Cy hydrogens: umbrella inverts from the S side (flip = 0) to the O side (flip = 1) */
  const axis = vnorm(vsub(S, Cy));
  const side = vnorm(vcross(axis, uOut));
  const h = (s: number): Vec3 => {
    const base = vnorm(vadd(vmul(uOut, -0.5), vmul(side, s * 0.866)));
    const tilt = (0.5 - o.flip) * 0.66; // 0 → H bent away from S; 1 → bent toward S (inverted)
    return vnorm(vadd(vmul(base, 0.943), vmul(axis, -tilt)));
  };
  const p: Pos = { ...RING, Oc, Cy, Hy1: vfrom(Cy, h(1), 1.09), Hy2: vfrom(Cy, h(-1), 1.09), S };
  /* sulfoxonium / DMSO: S=O and two methyls tetrahedral around the S–Cy axis */
  const t = tet3(axis, n1, 30);
  p.Os = vfrom(S, t[0], 1.49);
  p.Ma = vfrom(S, t[1], 1.79);
  p.Mb = vfrom(S, t[2], 1.79);
  (['Ma', 'Mb'] as const).forEach((M) => tet3(vnorm(vsub(p[M], S)), n1, 60).forEach((d, k) => (p['H' + M + (k + 1)] = vfrom(p[M], d, 1.09))));
  return p;
}
/* epoxide: O moves to bridge C1 and Cy */
function epoxide(sAway: number): Pos {
  const p = frame({ dO: 1.43, mO: 1, dY: 1.48, dS: 1.8, flip: 1, sAway });
  const Cy = p.Cy;
  const mid = vlerp(C1, Cy, 0.5);
  const perp = vnorm(vsub(vsub(p.Oc, mid), vmul(vnorm(vsub(Cy, C1)), vdot(vsub(p.Oc, mid), vnorm(vsub(Cy, C1))))));
  p.Oc = vfrom(mid, perp, Math.sqrt(1.43 ** 2 - (vlen(vsub(Cy, C1)) / 2) ** 2));
  return p;
}
const F: Pos[] = [
  frame({ dO: 1.22, mO: 0, dY: 3.1, dS: 1.7, flip: 0 }),
  frame({ dO: 1.29, mO: 0.5, dY: 2.2, dS: 1.72, flip: 0.15 }),
  frame({ dO: 1.36, mO: 1, dY: 1.54, dS: 1.8, flip: 0 }),
];
{
  /* TS2: O⁻ reaches round to the back of Cy while S departs (3-exo-tet) */
  const e = epoxide(0);
  const b = F[2];
  const t: Pos = {};
  for (const k in b) t[k] = vlerp(b[k], e[k], 0.5);
  const tsS = frame({ dO: 1.4, mO: 1, dY: 1.5, dS: 2.3, flip: 0.5 });
  for (const k of ['S', 'Os', 'Ma', 'Mb', 'HMa1', 'HMa2', 'HMa3', 'HMb1', 'HMb2', 'HMb3', 'Hy1', 'Hy2']) t[k] = tsS[k];
  F.push(t);
}
F.push(epoxide(1.8));

const CH = (C: string) => [1, 2, 3].map((k) => ({ id: 'H' + C + k, el: 'H' }));
const rx: Reaction = {
  id: 'corey-chaykovsky',
  module: 'addition',
  netCharge: 0,
  equation: '环己酮 + CH₂=S(O)(CH₃)₂（由 Me₃S(O)⁺I⁻ + NaH 生成）→ 1-氧杂螺[2.5]辛烷 + DMSO',
  view: { target: [1.8, 0.4, 0], dir: [0.55, 0.45, 1], dist: 18 },
  atoms: [
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ id: 'C' + k, el: 'C' })), ...[2, 3, 4, 5, 6].flatMap((k) => [{ id: 'H' + k + 'a', el: 'H' }, { id: 'H' + k + 'b', el: 'H' }]),
    { id: 'Oc', el: 'O' }, { id: 'Cy', el: 'C' }, { id: 'Hy1', el: 'H' }, { id: 'Hy2', el: 'H' }, { id: 'S', el: 'S' }, { id: 'Os', el: 'O' },
    { id: 'Ma', el: 'C' }, ...CH('Ma'), { id: 'Mb', el: 'C' }, ...CH('Mb'),
  ],
  bonds: [
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ a: 'C' + k, b: 'C' + ((k % 6) + 1), o: 1 })), ...[2, 3, 4, 5, 6].flatMap((k) => [{ a: 'C' + k, b: 'H' + k + 'a', o: 1 }, { a: 'C' + k, b: 'H' + k + 'b', o: 1 }]),
    { a: 'C1', b: 'Oc', o: 2 }, { a: 'Cy', b: 'Hy1', o: 1 }, { a: 'Cy', b: 'Hy2', o: 1 }, { a: 'Cy', b: 'S', o: 1 }, { a: 'S', b: 'Os', o: 2 }, { a: 'S', b: 'Ma', o: 1 }, { a: 'S', b: 'Mb', o: 1 },
    ...[1, 2, 3].flatMap((k) => [{ a: 'Ma', b: 'HMa' + k, o: 1 }, { a: 'Mb', b: 'HMb' + k, o: 1 }]),
    { a: 'C1', b: 'Cy', o: 0 }, { a: 'Oc', b: 'Cy', o: 0 },
  ],
  lps: [
    { id: 'oc1', atom: 'Oc', away: 'C1', ang: 60, az: 0, ref: 'C2' }, { id: 'oc2', atom: 'Oc', away: 'C1', ang: 60, az: 180, ref: 'C2' }, { id: 'oc3', atom: 'Oc', toward: 'Cy', on: 0 },
    { id: 'cyN', atom: 'Cy', toward: 'C1' }, { id: 'sN', atom: 'S', toward: 'Cy', on: 0 },
    { id: 'os1', atom: 'Os', away: 'S', ang: 60, az: 0, ref: 'Ma' }, { id: 'os2', atom: 'Os', away: 'S', ang: 60, az: 180, ref: 'Ma' },
  ],
  orbitals: [
    {
      id: 'add',
      lobes: [
        { at: 'C1', dir: vmul(n1, -1), len: 1.15, w: 0.7, ph: 1 }, { at: 'C1', dir: n1, len: 1.15, w: 0.7, ph: -1 },
        { at: 'Oc', dir: vmul(n1, -1), len: 0.55, w: 0.42, ph: -1 }, { at: 'Oc', dir: n1, len: 0.55, w: 0.42, ph: 1 },
        { at: 'Cy', toward: 'C1', len: 0.95, w: 0.58, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'Oc'], f: 0.55, r: 0.6 }],
    },
    {
      id: 'close',
      lobes: [{ at: 'Oc', toward: 'Cy', len: 0.9, w: 0.55, ph: 1 }, { at: 'Cy', away: 'S', len: 0.9, w: 0.55, ph: 1 }, { at: 'Cy', toward: 'S', len: 0.45, w: 0.32, ph: -1 }, { at: 'S', toward: 'Cy', len: 0.55, w: 0.38, ph: 1 }],
      nodes: [{ between: ['Cy', 'S'], f: 0.45, r: 0.55 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'cyN' }, to: { atom: 'C1' }, side: [0, 1, 0] },
    { id: 'a2', from: { bond: ['C1', 'Oc'] }, to: { atom: 'Oc' }, side: [0, 1, 0], bend: 0.4 },
    { id: 'b1', from: { lp: 'oc3' }, to: { atom: 'Cy' }, side: [0, 1, 0] },
    { id: 'b2', from: { bond: ['Cy', 'S'] }, to: { atom: 'S' }, side: [0, 1, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '硫叶立德 + 环己酮（Ylide）', pos: F[0], q: { Cy: '−', S: '+' }, arrows: ['a1', 'a2'], orbs: ['add'], ep: 0,
      text: 'NaH 夺取三甲基碘化亚砜（Me₃S(O)⁺I⁻）甲基上的质子，生成二甲基亚砜叶立德 CH₂⁻–S⁺(O)Me₂（图中从叶立德开始）。带负电的碳进攻羰基碳。',
      orb: '叶立德碳上的孤对电子（HOMO）与 C=O 的 π*（LUMO）在碳上的大叶同相重叠。',
    },
    {
      title: '过渡态 1（TS1‡，加成）', ts: true, pos: F[1], bonds: { 'C1-Cy': 0.5, 'C1-Oc': 1.5 }, lp: { cyN: 0.5, oc3: 0.5 }, q: { Cy: 'δ−', S: '+', Oc: 'δ−' }, arrows: ['a1', 'a2'], orbs: ['add'], ep: 0.25,
      text: 'C–C 键形成。亚砜叶立德较稳定，这一步可逆；它主要从平伏方向进攻，得到热力学上更稳定的加成物（待核实）。',
    },
    {
      title: '甜菜碱型中间体（Betaine）', pos: F[2], bonds: { 'C1-Cy': 1, 'C1-Oc': 1 }, lp: { cyN: 0, oc3: 1 }, q: { Oc: '−', S: '+' }, arrows: ['b1', 'b2'], orbs: ['close'], ep: 0.5,
      text: '得到烷氧负离子 + 锍（亚砜鎓）正离子的两性离子。O⁻ 与离去基团 S 处于反式共平面。',
      orb: 'O⁻ 的孤对电子（HOMO）与 σ*(C–S⁺)（LUMO）在碳背面的大叶同相重叠，分子内 SN2。',
    },
    {
      title: '过渡态 2（TS2‡，成环，决速步）', ts: true, pos: F[3], bonds: { 'Oc-Cy': 0.5, 'Cy-S': 0.5 }, lp: { oc3: 0.5, sN: 0.5 }, q: { Oc: 'δ−', S: 'δ+' }, arrows: ['b1', 'b2'], orbs: ['close'], ep: 0.72,
      text: '3-exo-tet 成环：O⁻ 从背面进攻 CH₂，CH₂ 发生构型翻转（伞形翻转），DMSO 离去。',
    },
    {
      title: '环氧化物 + DMSO（Epoxide）', pos: F[4], bonds: { 'Oc-Cy': 1, 'Cy-S': 0 }, lp: { oc3: 0, sN: 1 }, lpSpec: { oc1: { tet: ['C1', 'Cy'], k: 0 }, oc2: { tet: ['C1', 'Cy'], k: 1 }, sN: { away: 'Cy' } }, ep: 1,
      text: '得到螺环氧化物 1-氧杂螺[2.5]辛烷和 DMSO。与 Wittig 反应不同：S–O 键弱，所以不形成 C=C，而是闭环成环氧化物；P–O 键强，磷叶立德则生成烯烃。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '叶立德 + 酮' },
      { id: 'TS1', x: 0.25, E: 0.66, type: 'TS', label: 'TS1‡' },
      { id: 'I', x: 0.5, E: 0.46, type: 'I', label: '甜菜碱' },
      { id: 'TS2', x: 0.72, E: 0.7, type: 'TS', label: 'TS2‡（决速）' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '环氧化物' },
    ],
  },
  factors: [
    {
      id: 'ylide', label: '叶立德（Ylide）', def: 0,
      options: [
        { label: '亚砜叶立德 CH₂=S(O)Me₂（本例）', text: '较稳定，加成可逆，平伏进攻为主；与 α,β-不饱和酮主要发生 1,4-加成，得到环丙烷。' },
        { label: '锍叶立德 CH₂=SMe₂', dE: { R: 0.08, TS1: -0.04, TS2: -0.12 }, text: '活性更高、不稳定，加成不可逆、直立进攻为主（动力学控制）；离去基团 Me₂S 更好，成环更快（示意）。与烯酮主要发生 1,2-加成得到环氧化物（待核实）。' },
      ],
    },
    {
      id: 'compare', label: '对比：Wittig 反应', def: 0,
      options: [
        { label: '硫叶立德（本例）', text: 'S–O 弱，生成环氧化物。' },
        { label: '磷叶立德', text: '生成很强的 P=O 键，经氧杂磷杂环丁烷得到烯烃。', jump: 'wittig' },
      ],
    },
  ],
  caveats: [
    '甜菜碱中间体的构象需旋转到 O⁻ 与 S 反式共平面才能闭环；图中让叶立德一开始就以这种构象接近。',
    '环己烷骨架画成刚性椅式；未取代的环己酮可以环翻转，平伏 / 直立进攻的区别在 4-叔丁基环己酮这类构象锁定底物中才表现出来（待核实）。',
  ],
};
export default rx;
