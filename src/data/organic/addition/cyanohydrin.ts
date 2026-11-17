import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, lerp, tet3, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const Z: Vec3 = [0, 0, 1];
/* acetone in the xy plane, carbonyl C at the origin, O along +y; the nucleophile adds from +z */
const sO: Vec3 = [0, 1, 0];
const sM = vnorm([-0.866, -0.5, 0]);
const sE = vnorm([0.866, -0.5, 0]);
/** trigonal direction s bent toward the tetrahedral position (fourth group on +z) by sp3 character m */
const td = (s: Vec3, m: number) => vnorm(vlerp(s, vsub(vmul(s, 0.943), vmul(Z, 1 / 3)), m));
function acetone(m: number, dO: number): Pos {
  const p: Pos = { Cc: [0, 0, 0], Oc: vfrom([0, 0, 0], td(sO, m), dO) };
  ([['Ca1', 'Ha', sM], ['Ca2', 'Hb', sE]] as [string, string, Vec3][]).forEach(([C, H, s]) => {
    const d = td(s, m);
    p[C] = vfrom([0, 0, 0], d, 1.51);
    tet3(d, Z, 0).forEach((h, k) => (p[H + (k + 1)] = vfrom(p[C], h, 1.09)));
  });
  return p;
}
/* cyanide approaches along the Bürgi–Dunitz direction (about 107° from C=O) */
const dNu = vnorm([0, -0.3, 1]);
const cn = (d: number): Pos => ({ Cn: vfrom([0, 0, 0], dNu, d), Nn: vfrom([0, 0, 0], dNu, d + 1.16) });
/* HCN donates its proton to the alkoxide oxygen, from the side away from the methyl groups */
const OcI = vfrom([0, 0, 0], td(sO, 1), 1.38);
const dOH = bent(vnorm(vsub([0, 0, 0], OcI)), [-1, 0, 0], 108);
const hcn = (dH: number, dHC: number): Pos => ({ Hx: vfrom(OcI, dOH, dH), Cx: vfrom(OcI, dOH, dH + dHC), Nx: vfrom(OcI, dOH, dH + dHC + 1.16) });
const P: Pos[] = [
  { ...acetone(0, 1.22), ...cn(3.2), ...hcn(3.2, 1.07) },
  { ...acetone(0.4, 1.28), ...cn(2.1), ...hcn(3.2, 1.07) },
  { ...acetone(1, 1.36), ...cn(1.48), ...hcn(2.0, 1.07) },
  { ...acetone(1, lerp(1.36, 1.43, 0.5)), ...cn(1.48), ...hcn(1.25, 1.45) },
  { ...acetone(1, 1.43), ...cn(1.48), ...hcn(0.97, 2.3) },
];
const OC_ALK = { oc3: { toward: 'Hx' }, oc1: { tet: ['Cc', 'Hx'] as [string, string], k: 0 as const }, oc2: { tet: ['Cc', 'Hx'] as [string, string], k: 1 as const } };

const rx: Reaction = {
  id: 'cyanohydrin',
  module: 'addition',
  netCharge: -1,
  equation: '(CH₃)₂C=O + HCN —CN⁻（催化）→ (CH₃)₂C(OH)CN（丙酮氰醇）',
  view: { target: [0, 0.4, 0.8], dir: [0.55, 0.35, 1], dist: 15 },
  atoms: [
    { id: 'Cc', el: 'C' }, { id: 'Oc', el: 'O' }, { id: 'Ca1', el: 'C' }, { id: 'Ca2', el: 'C' },
    ...['Ha1', 'Ha2', 'Ha3', 'Hb1', 'Hb2', 'Hb3'].map((id) => ({ id, el: 'H' })),
    { id: 'Cn', el: 'C' }, { id: 'Nn', el: 'N' }, { id: 'Hx', el: 'H' }, { id: 'Cx', el: 'C' }, { id: 'Nx', el: 'N' },
  ],
  bonds: [
    { a: 'Cc', b: 'Oc', o: 2 }, { a: 'Cc', b: 'Ca1', o: 1 }, { a: 'Cc', b: 'Ca2', o: 1 },
    ...['1', '2', '3'].flatMap((k) => [{ a: 'Ca1', b: 'Ha' + k, o: 1 }, { a: 'Ca2', b: 'Hb' + k, o: 1 }]),
    { a: 'Cn', b: 'Nn', o: 3 }, { a: 'Cc', b: 'Cn', o: 0 }, { a: 'Hx', b: 'Cx', o: 1 }, { a: 'Cx', b: 'Nx', o: 3 }, { a: 'Oc', b: 'Hx', o: 0 },
  ],
  lps: [
    { id: 'oc1', atom: 'Oc', away: 'Cc', ang: 60, az: 0, ref: 'Ca1' },
    { id: 'oc2', atom: 'Oc', away: 'Cc', ang: 60, az: 180, ref: 'Ca1' },
    { id: 'oc3', atom: 'Oc', toward: 'Hx', on: 0 },
    { id: 'cnA', atom: 'Cn', toward: 'Cc' }, { id: 'nnA', atom: 'Nn', away: 'Cn' },
    { id: 'cxA', atom: 'Cx', toward: 'Hx', on: 0 }, { id: 'nxA', atom: 'Nx', away: 'Cx' },
  ],
  orbitals: [
    {
      id: 'pistar',
      lobes: [
        { at: 'Cc', dir: [0, 0, 1], len: 1.2, w: 0.72, ph: 1 }, { at: 'Cc', dir: [0, 0, -1], len: 1.2, w: 0.72, ph: -1 },
        { at: 'Oc', dir: [0, 0, 1], len: 0.6, w: 0.44, ph: -1 }, { at: 'Oc', dir: [0, 0, -1], len: 0.6, w: 0.44, ph: 1 },
        { at: 'Cn', toward: 'Cc', len: 1.0, w: 0.58, ph: 1 },
      ],
      nodes: [{ between: ['Cc', 'Oc'], f: 0.55, r: 0.6 }],
    },
    { id: 'oH', lobes: [{ at: 'Oc', toward: 'Hx', len: 0.9, w: 0.55, ph: 1 }, { at: 'Hx', away: 'Cx', len: 0.75, w: 0.45, ph: 1 }, { at: 'Cx', away: 'Hx', len: 0.7, w: 0.45, ph: -1 }] },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'cnA' }, to: { atom: 'Cc' }, side: [1, 0, 0] },
    { id: 'a2', from: { bond: ['Cc', 'Oc'] }, to: { atom: 'Oc' }, side: [1, 0, 0], bend: 0.5 },
    { id: 'a3', from: { lp: 'oc3' }, to: { atom: 'Hx' }, side: [0, 1, 0] },
    { id: 'a4', from: { bond: ['Hx', 'Cx'] }, to: { atom: 'Cx' }, side: [0, 1, 0], bend: 0.5 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], q: { Cn: '−' }, arrows: ['a1', 'a2'], orbs: ['pistar'], ep: 0,
      text: 'HCN 本身是弱酸，亲核性差；加入少量碱（或 KCN）产生 CN⁻，CN⁻ 才是进攻羰基的亲核试剂。它沿约 107° 的 Bürgi–Dunitz 角接近羰基碳。',
      orb: 'CN⁻ 碳端的孤对电子（HOMO）与 C=O 的 π*（LUMO）同相重叠；π* 在碳上的系数大、在氧上的系数小，中间有节面，所以亲核试剂进攻碳。',
    },
    {
      title: '过渡态 1（TS1‡，决速步）', ts: true, pos: P[1], bonds: { 'Cc-Cn': 0.5, 'Cc-Oc': 1.5 }, lp: { cnA: 0.5, oc3: 0.5 }, q: { Cn: 'δ−', Oc: 'δ−' }, arrows: ['a1', 'a2'], orbs: ['pistar'], ep: 0.25,
      text: '羰基碳由平面变为四面体，π 电子移向氧。',
    },
    {
      title: '烷氧负离子（Alkoxide）', pos: P[2], bonds: { 'Cc-Cn': 1, 'Cc-Oc': 1 }, lp: { cnA: 0, oc3: 1 }, lpSpec: OC_ALK, q: { Oc: '−' }, arrows: ['a3', 'a4'], orbs: ['oH'], ep: 0.5,
      text: '得到四面体的烷氧负离子。它碱性比 CN⁻ 强，从 HCN 上夺取质子。',
      orb: 'O⁻ 的孤对电子与 H–C σ* 的 H 端同相重叠，H–C 键断裂。',
    },
    {
      title: '过渡态 2（TS2‡，质子转移）', ts: true, pos: P[3], bonds: { 'Oc-Hx': 0.5, 'Hx-Cx': 0.5 }, lp: { oc3: 0.5, cxA: 0.5 }, lpSpec: OC_ALK, q: { Oc: 'δ−', Cx: 'δ−' }, arrows: ['a3', 'a4'], orbs: ['oH'], ep: 0.7,
      text: '质子由 HCN 转移到氧上。',
    },
    {
      title: '氰醇 + CN⁻（Cyanohydrin）', pos: P[4], bonds: { 'Oc-Hx': 1, 'Hx-Cx': 0 }, lp: { oc3: 0, cxA: 1 }, lpSpec: OC_ALK, q: { Cx: '−' }, ep: 1,
      text: '得到丙酮氰醇，同时再生 CN⁻：CN⁻ 只起催化作用。整个过程可逆；对醛和位阻小的酮平衡偏向氰醇。若底物是醛或不对称酮，CN⁻ 从羰基两面进攻的机会相等，产物外消旋。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.4, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.25, E: 0.72, type: 'TS', label: 'TS1‡（决速）' },
      { id: 'I', x: 0.5, E: 0.52, type: 'I', label: '烷氧负离子' },
      { id: 'TS2', x: 0.7, E: 0.58, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.3, type: 'P', label: '氰醇' },
    ],
  },
  factors: [
    {
      id: 'cat', label: '碱催化（Catalysis）', def: 0,
      options: [
        { label: '加少量碱 / KCN（本例）', text: '体系中有足量 CN⁻，加成较快。' },
        { label: '只用 HCN（无碱）', dE: { TS1: 0.25 }, text: 'HCN（pKa ≈ 9）几乎不电离，CN⁻ 浓度极低，反应非常慢；图中用 TS1 升高示意表观速率下降。' },
        { label: '强酸性', dE: { TS1: 0.3 }, text: '酸性条件下 CN⁻ 几乎全部变成 HCN，加成同样很慢。最适 pH 在弱碱性附近（待核实）。' },
      ],
    },
    {
      id: 'sub', label: '羰基化合物（Substrate）', def: 1,
      options: [
        { label: '乙醛', dE: { TS1: -0.08, I: -0.08, P: -0.12 }, text: '醛的位阻小，羰基碳正电性更强，平衡更偏向氰醇；产物 C2 为手性中心，外消旋。' },
        { label: '丙酮（本例）', text: '平衡常数中等，仍以氰醇为主。' },
        { label: '二叔丁基酮', dE: { TS1: 0.12, I: 0.2, TS2: 0.2, P: 0.32 }, text: '加成后四面体碳上很拥挤，平衡偏向原料，几乎不生成氰醇（示意）。' },
      ],
    },
  ],
  caveats: [
    '氰醇生成可逆：在碱中氰醇会失去 CN⁻ 回到羰基化合物（逆反应即本图倒放）。',
    '实际质子来源可以是 HCN 或水；图中画 HCN，使 CN⁻ 再生、体现催化循环。',
  ],
};
export default rx;
