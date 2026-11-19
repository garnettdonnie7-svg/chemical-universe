import type { AtomDef, BondDef, Keyframe, LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, vadd, vcross, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Mannich reaction under acid (Me2NH·HCl), starting from the iminium ion Me2N+=CH2 (formed from Me2NH + HCHO).
 * Acetone: C1(=O) with C2 (enolised CH3) and C3. Frames: R, TS1 (O-protonation by H3O+ = Ow1), I1 (oxocarbenium),
 * TS2 (α-deprotonation by water Ow2), I2 (enol), TS3 (enol C2 attacks the iminium carbon Ci), I3 (protonated
 * Mannich base), TS4 (Ow1 takes the O–H proton back), P (Mannich base + 2 H3O+).
 * Acetone lies in the xz plane (C=O along +z); the iminium and Ow2 approach C2 from opposite faces.
 */
function nerf(a: Vec3, b: Vec3, c: Vec3, len: number, ang: number, dih: number): Vec3 {
  const bc = vnorm(vsub(c, b));
  const n = vnorm(vcross(vsub(b, a), bc));
  const m = vcross(n, bc);
  const A = ang * D2R;
  const T = dih * D2R;
  return vadd(c, vadd(vmul(bc, -len * Math.cos(A)), vadd(vmul(m, len * Math.sin(A) * Math.cos(T)), vmul(n, len * Math.sin(A) * Math.sin(T)))));
}
/* n substituents of X at angle th from u, azimuths roll + 360k/n */
const cone = (X: Vec3, u: Vec3, th: number, d: number[], roll: number, ids: string[]): Pos => {
  const [, e1, e2] = basis(u, [1, 0, 0]);
  const o: Pos = {};
  ids.forEach((id, k) => {
    const ph = (roll + (360 / ids.length) * k) * D2R;
    const s = Math.sin(th * D2R);
    o[id] = vfrom(X, vadd(vmul(u, Math.cos(th * D2R)), vadd(vmul(e1, s * Math.cos(ph)), vmul(e2, s * Math.sin(ph)))), d[k]);
  });
  return o;
};

const CO = [1.22, 1.25, 1.28, 1.31, 1.36, 1.32, 1.28, 1.25, 1.22];
const CC = [1.51, 1.51, 1.5, 1.42, 1.35, 1.4, 1.51, 1.52, 1.52];
const HANG = [109.5, 109.5, 109.5, 113, 120, 116, 109.5, 109.5, 109.5];
const H21 = [30, 30, 30, 15, 0, -10, -30, -30, -30];
const H22 = [150, 150, 150, 165, 180, 190, 210, 210, 210];
const DI = [3.4, 3.4, 3.4, 3.4, 3.3, 2.2, 1.54, 1.54, 1.54];
const AI = [100, 100, 100, 100, 100, 104, 109.5, 109.5, 109.5];
const CN = [1.29, 1.29, 1.29, 1.29, 1.29, 1.35, 1.47, 1.47, 1.47];
const TI = [90, 90, 90, 90, 90, 82, 70.5, 70.5, 70.5];

function build(): Pos[] {
  const memo: Record<string, Vec3> = {};
  const F: Pos[] = [];
  let u23: Vec3 = [0, -1, 0];
  let d: Vec3 = [0, 0, 1];
  for (let s = 0; s < 9; s++) {
    const p: Pos = { C1: [0, 0, 0] };
    p.O = [0, 0, CO[s]];
    p.C2 = vfrom(p.C1, [Math.sin(121 * D2R), 0, Math.cos(121 * D2R)], CC[s]);
    p.C3 = vfrom(p.C1, [-Math.sin(121 * D2R), 0, Math.cos(121 * D2R)], 1.5);
    p.H21 = nerf(p.O, p.C1, p.C2, 1.09, HANG[s], H21[s]);
    p.H22 = nerf(p.O, p.C1, p.C2, 1.09, HANG[s], H22[s]);
    if (s === 0) u23 = vnorm(vsub(nerf(p.O, p.C1, p.C2, 1.09, 109.5, -90), p.C2));
    /* water Ow2 below C2 takes H23 */
    if (s <= 2) {
      p.H23 = vfrom(p.C2, u23, 1.09);
      p.Ow2 = vfrom(p.C2, u23, 1.09 + 2.1);
    } else if (s === 3) {
      p.H23 = vfrom(p.C2, u23, 1.38);
      p.Ow2 = vfrom(p.C2, u23, 2.66);
    } else {
      p.Ow2 = vfrom(p.C2, u23, 3.05);
      p.H23 = vfrom(p.Ow2, vmul(u23, -1), 1.0);
    }
    Object.assign(p, cone(p.Ow2, u23, 70, [0.98, 0.98], 90, ['Hy1', 'Hy2']));
    /* H3O+ / water Ow1 at the in-plane O lone pair on the C3 side */
    d = vnorm(vsub(nerf(p.C2, p.C1, p.O, 1, 115, 180), p.O));
    const [dO, dH] = s === 0 ? [2.6, 1.6] : s === 1 || s === 7 ? [2.45, 1.2] : s === 8 ? [2.75, 1.75] : [2.6, 0.98];
    p.Ow1 = vfrom(p.O, d, dO);
    p.Hx1 = vfrom(p.O, d, dH);
    Object.assign(p, cone(p.Ow1, d, 70, [0.98, 0.98], 90, ['Hx2', 'Hx3']));
    /* iminium above C2 */
    p.Ci = nerf(p.O, p.C1, p.C2, DI[s], AI[s], 90);
    const u = vnorm(vsub(p.Ci, p.C2));
    Object.assign(p, cone(p.Ci, u, TI[s], [CN[s], 1.08, 1.08], 0, ['N', 'Hi1', 'Hi2']));
    const sp3 = s >= 6;
    p.Cm1 = nerf(p.Hi1, p.Ci, p.N, 1.47, sp3 ? 111 : 121, sp3 ? 30 : 0);
    p.Cm2 = nerf(p.Hi1, p.Ci, p.N, 1.47, sp3 ? 111 : 121, sp3 ? 150 : 180);
    Object.assign(p, addH(p, [['C1', 'C3'], ['C1', 'C2'], ['N', 'Cm1'], ['N', 'Cm2'], ['Ci', 'N']], { C3: ['H31', 'H32', 'H33'], Cm1: ['Hm1', 'Hm2', 'Hm3'], Cm2: ['Hm4', 'Hm5', 'Hm6'] }, memo));
    F[s] = p;
  }
  return F;
}

const F = build();
const atoms: AtomDef[] = [
  ...['C1', 'C2', 'C3', 'O', 'Ci', 'N', 'Cm1', 'Cm2', 'Ow1', 'Ow2'].map((id) => ({ id, el: id === 'N' ? 'N' : id[0] === 'O' ? 'O' : 'C' })),
  ...['H21', 'H22', 'H23', 'H31', 'H32', 'H33', 'Hi1', 'Hi2', 'Hm1', 'Hm2', 'Hm3', 'Hm4', 'Hm5', 'Hm6', 'Hx1', 'Hx2', 'Hx3', 'Hy1', 'Hy2'].map((id) => ({ id, el: 'H' })),
];
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const bonds: BondDef[] = [
  { a: 'C1', b: 'O', o: 2 }, { a: 'C1', b: 'C2', o: 1 }, { a: 'C1', b: 'C3', o: 1 }, ...hb('C2', ['H21', 'H22', 'H23']), ...hb('C3', ['H31', 'H32', 'H33']),
  { a: 'Ci', b: 'N', o: 2 }, ...hb('Ci', ['Hi1', 'Hi2']), { a: 'N', b: 'Cm1', o: 1 }, { a: 'N', b: 'Cm2', o: 1 }, ...hb('Cm1', ['Hm1', 'Hm2', 'Hm3']), ...hb('Cm2', ['Hm4', 'Hm5', 'Hm6']),
  { a: 'C2', b: 'Ci', o: 0 },
  ...hb('Ow1', ['Hx1', 'Hx2', 'Hx3']), { a: 'O', b: 'Hx1', o: 0 },
  ...hb('Ow2', ['Hy1', 'Hy2']), { a: 'Ow2', b: 'H23', o: 0 },
];
const lps: LpDef[] = [
  { id: 'o1', atom: 'O', away: 'C1', ang: 60, az: 0, ref: 'C2' }, { id: 'o2', atom: 'O', away: 'C1', ang: 60, az: 180, ref: 'C2' },
  { id: 'o3', atom: 'O', away: 'C1', ang: 90, az: 90, ref: 'C2', on: 0 },
  { id: 'u1', atom: 'Ow1', opp: ['Hx1', 'Hx2', 'Hx3'] }, { id: 'u2', atom: 'Ow1', toward: 'Hx1', on: 0 },
  { id: 'v1', atom: 'Ow2', toward: 'H23' }, { id: 'v2', atom: 'Ow2', opp: ['Hy1', 'Hy2', 'H23'] },
  { id: 'n1', atom: 'N', opp: ['Ci', 'Cm1', 'Cm2'], on: 0 },
];
const B2 = (a: string, b: string) => [a, b] as [string, string];
const keyframes: Keyframe[] = [
  {
    title: '丙酮 + H₃O⁺ + Me₂N⁺=CH₂ + H₂O', pos: F[0], q: { N: '+', Ow1: '+' }, arrows: ['a1', 'a2'], ep: 0,
    text: 'Me₂NH 与 HCHO 在酸性条件下先缩合成亚胺离子 Me₂N⁺=CH₂（与亚胺生成同理，图中从亚胺离子开始）。酸性条件下酮以烯醇（而不是烯醇负离子）作亲核试剂。',
  },
  { title: '过渡态 TS1‡（羰基 O-质子化）', ts: true, pos: F[1], bonds: { 'O-Hx1': 0.5, 'Ow1-Hx1': 0.5 }, lp: { o2: 0.5, u2: 0.5 }, q: { N: '+', Ow1: 'δ+', O: 'δ+' }, arrows: ['a1', 'a2'], ep: 0.125, text: '羰基氧接受 H₃O⁺ 的质子（快速、可逆）。' },
  {
    title: '质子化的酮（氧鎓）', pos: F[2], bonds: { 'O-Hx1': 1, 'Ow1-Hx1': 0 }, lp: { o2: 0, u2: 1 }, lpSpec: { u1: { tet: ['Hx2', 'Hx3'], k: 0 }, u2: { tet: ['Hx2', 'Hx3'], k: 1 } },
    q: { N: '+', O: '+' }, arrows: ['b1', 'b2', 'b3'], orbs: ['enol'], ep: 0.25,
    text: '质子化使 C=O 更强地吸电子，α-C–H 的酸性大大增加，水就能夺取它。',
    orb: 'α-C–H 的 σ 轨道与质子化 C=O 的 π*（定性示意）平行，去质子后直接形成 C=C（烯醇）。',
  },
  { title: '过渡态 TS2‡（α-去质子化，烯醇化）', ts: true, pos: F[3], bonds: { 'C2-H23': 0.5, 'Ow2-H23': 0.5, 'C1-C2': 1.5, 'C1-O': 1.5 }, lp: { v1: 0.5, o3: 0.5 }, q: { N: '+', O: 'δ+', Ow2: 'δ+' }, arrows: ['b1', 'b2', 'b3'], orbs: ['enol'], ep: 0.375, text: '一般认为酸催化烯醇化是整个反应中较慢的一步（待核实）。' },
  {
    title: '烯醇 + H₃O⁺', pos: F[4], bonds: { 'C2-H23': 0, 'Ow2-H23': 1, 'C1-C2': 2, 'C1-O': 1 }, lp: { v1: 0, o3: 1 }, lpSpec: { o1: { tet: ['C1', 'Hx1'], k: 0 }, o3: { tet: ['C1', 'Hx1'], k: 1 } },
    q: { N: '+', Ow2: '+' }, arrows: ['c1', 'c2', 'c3'], orbs: ['man'], ep: 0.5,
    text: '烯醇：O 的孤对电子与 C=C 共轭，使 C2 富电子。亚胺离子是很强的亲电试剂（比 HCHO 本身更容易被烯醇进攻）。',
    orb: '烯醇的 HOMO（C2 上系数大）与亚胺离子 C=N⁺ 的 π*（碳上系数大，定性示意）同相重叠。',
  },
  { title: '过渡态 TS3‡（C–C 键形成）', ts: true, pos: F[5], bonds: { 'C2-Ci': 0.5, 'C1-C2': 1.5, 'C1-O': 1.5, 'Ci-N': 1.5 }, lp: { o3: 0.5, n1: 0.5 }, q: { O: 'δ+', N: 'δ+', Ow2: '+' }, arrows: ['c1', 'c2', 'c3'], orbs: ['man'], ep: 0.625, text: '烯醇 C2 从垂直于烯醇平面的方向进攻亚胺离子碳，C=N 的 π 电子移到 N 上。' },
  {
    title: '质子化的 Mannich 碱', pos: F[6], bonds: { 'C2-Ci': 1, 'C1-C2': 1, 'C1-O': 2, 'Ci-N': 1 }, lp: { o3: 0, n1: 1 }, lpSpec: { o1: { away: 'C1', ang: 60, az: 0, ref: 'C2' } },
    q: { O: '+', Ow2: '+' }, arrows: ['d1', 'd2'], ep: 0.75, text: '新的 C–C 键形成，N 变成中性的叔胺，正电荷回到质子化的羰基上。',
  },
  { title: '过渡态 TS4‡（O-去质子化）', ts: true, pos: F[7], bonds: { 'O-Hx1': 0.5, 'Ow1-Hx1': 0.5 }, lp: { u2: 0.5, o2: 0.5 }, q: { O: 'δ+', Ow1: 'δ+', Ow2: '+' }, arrows: ['d1', 'd2'], ep: 0.875, text: '水夺回羰基氧上的质子。' },
  {
    title: 'Mannich 碱（4-二甲氨基丁-2-酮）+ 2 H₃O⁺', pos: F[8], bonds: { 'O-Hx1': 0, 'Ow1-Hx1': 1 }, lp: { u2: 0, o2: 1 }, lpSpec: { u1: { opp: ['Hx1', 'Hx2', 'Hx3'] } },
    q: { Ow1: '+', Ow2: '+' }, ep: 1,
    text: '得到 β-氨基酮（Mannich 碱）；在酸性溶液中胺被质子化，以盐酸盐形式析出。Mannich 碱经季铵化、Hofmann 消除可得到 α,β-不饱和酮（甲基乙烯基酮的等价物）。',
  },
];
const rx: Reaction = {
  id: 'mannich',
  module: 'carbonyl',
  equation: 'CH₃COCH₃ + HCHO + Me₂NH·HCl → Me₂NCH₂CH₂COCH₃·HCl（图中从亚胺离子 Me₂N⁺=CH₂ 开始）',
  netCharge: 2,
  atoms, bonds, lps, keyframes,
  view: { target: [0.6, 0.8, 0.2], dir: [0.35, 0.3, 0.89], dist: 19 },
  orbitals: [
    {
      /* σ(C2–H23) parallel to π*(C1=O+H): lobes on the H23 side in phase */
      id: 'enol',
      lobes: [
        { at: 'C1', par: ['C2', 'H23'], len: 0.75, w: 0.46, ph: 1 }, { at: 'C1', par: ['H23', 'C2'], len: 0.65, w: 0.42, ph: -1 },
        { at: 'O', par: ['C2', 'H23'], len: 0.55, w: 0.38, ph: -1 }, { at: 'O', par: ['H23', 'C2'], len: 0.55, w: 0.38, ph: 1 },
        { between: ['C2', 'H23'], w: 0.42, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'O'], f: 0.45, r: 0.42 }],
    },
    {
      /* enol HOMO (C2 large, O opposite phase) and iminium π* (C large; N opposite phase on the same side) */
      id: 'man',
      lobes: [
        { at: 'C2', par: ['C2', 'Ci'], len: 0.95, w: 0.55, ph: 1 }, { at: 'C2', par: ['Ci', 'C2'], len: 0.75, w: 0.48, ph: -1 },
        { at: 'O', par: ['C2', 'Ci'], len: 0.5, w: 0.36, ph: -1 }, { at: 'O', par: ['Ci', 'C2'], len: 0.5, w: 0.36, ph: 1 },
        { at: 'Ci', par: ['Ci', 'C2'], len: 0.85, w: 0.52, ph: 1 }, { at: 'Ci', par: ['C2', 'Ci'], len: 0.65, w: 0.44, ph: -1 },
        { at: 'N', par: ['Ci', 'C2'], len: 0.5, w: 0.36, ph: -1 }, { at: 'N', par: ['C2', 'Ci'], len: 0.5, w: 0.36, ph: 1 },
      ],
      nodes: [{ between: ['Ci', 'N'], f: 0.45, r: 0.42 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'o2' }, to: { atom: 'Hx1' } },
    { id: 'a2', from: { bond: B2('Ow1', 'Hx1') }, to: { atom: 'Ow1' }, bend: 0.45 },
    { id: 'b1', from: { lp: 'v1' }, to: { atom: 'H23' } },
    { id: 'b2', from: { bond: B2('C2', 'H23') }, to: { bond: B2('C1', 'C2') }, bend: 0.45 },
    { id: 'b3', from: { bond: B2('C1', 'O') }, to: { atom: 'O' }, bend: 0.45 },
    { id: 'c1', from: { lp: 'o3' }, to: { bond: B2('C1', 'O') } },
    { id: 'c2', from: { bond: B2('C1', 'C2') }, to: { bond: B2('C2', 'Ci') }, bend: 0.45 },
    { id: 'c3', from: { bond: B2('Ci', 'N') }, to: { atom: 'N' }, bend: 0.45 },
    { id: 'd1', from: { lp: 'u2' }, to: { atom: 'Hx1' } },
    { id: 'd2', from: { bond: B2('O', 'Hx1') }, to: { atom: 'O' }, bend: 0.45 },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '酮 + 亚胺离子' },
      { id: 'TS1', x: 0.125, E: 0.56, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.25, E: 0.54, type: 'I', label: '质子化酮' },
      { id: 'TS2', x: 0.375, E: 0.78, type: 'TS', label: 'TS2‡（烯醇化）' },
      { id: 'I2', x: 0.5, E: 0.62, type: 'I', label: '烯醇' },
      { id: 'TS3', x: 0.625, E: 0.74, type: 'TS', label: 'TS3‡（C–C）' },
      { id: 'I3', x: 0.75, E: 0.42, type: 'I', label: '质子化产物' },
      { id: 'TS4', x: 0.875, E: 0.47, type: 'TS', label: 'TS4‡' },
      { id: 'P', x: 1, E: 0.3, type: 'P', label: 'Mannich 碱' },
    ],
  },
  caveats: ['亚胺离子的生成（胺 + 甲醛，与亚胺生成同理）未画出；只画两个水分子作质子转移。', 'Cl⁻ 未画出；各步能量高低为定性示意。'],
  factors: [
    {
      id: 'el', label: '亲电试剂（Electrophile）', def: 0,
      options: [
        { label: '原位生成的亚胺离子（本例）', text: '胺与甲醛在酸中生成亚胺离子，浓度低但很活泼。', jump: 'imine' },
        { label: '预先制备的 Eschenmoser 盐（Me₂N⁺=CH₂ I⁻）', dE: { TS3: -0.06 }, text: '亚胺离子浓度高，可以在非质子溶剂中与烯醇硅醚或烯醇负离子反应，条件更温和。' },
      ],
    },
    {
      id: 'amine', label: '胺（Amine）', def: 0,
      options: [
        { label: '仲胺（Me₂NH，本例）', text: '生成叔胺产物，不再与甲醛反应。' },
        { label: '伯胺 / NH₃', dE: { P: 0.04 }, text: '产物仍是仲胺或伯胺，可以继续与甲醛形成亚胺离子，得到双 Mannich 产物。' },
        { label: '叔胺', dE: { TS3: 0.5, I3: 0.5, TS4: 0.5, P: 0.5 }, text: '叔胺不能与甲醛形成亚胺离子，没有亲电试剂，反应不发生。' },
      ],
    },
    {
      id: 'use', label: '产物的用途（Use）', def: 0,
      options: [
        { label: 'Mannich 碱', text: 'β-氨基酮是许多生物碱的结构单元。' },
        { label: '→ 消除得到 α,β-不饱和酮', text: '季铵化后 Hofmann 消除得到烯酮，可作为 Michael 受体（例如用于 Robinson 环化）。', jump: 'robinson' },
      ],
    },
  ],
};
export default rx;
