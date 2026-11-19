import type { AtomDef, BondDef, Keyframe, LpDef, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, fill2, lerp, vadd, vdot, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Gilman cuprate conjugate addition: 2-cyclohexenone + Me2CuLi (Et2O) → lithium enolate → (H3O+) 3-methylcyclohexanone.
 * Textbook sequence: Li+ coordinates the carbonyl O and Cu(I) forms a d→π* π-complex with C2=C3;
 * oxidative addition at C3 gives a σ-allyl/enolate Cu(III); reductive elimination delivers Me to C3.
 * Drawn as monomeric Me2Cu⁻ Li⁺ (the real reagent is a dimer / cluster; solvent omitted).
 * The enone lies in the xy plane; Cu approaches the +z face of C3.
 */
const Z: Vec3 = [0, 0, 1];
const R6 = 1.42;
const ang = [90, 150, 210, 270, 330, 30];
const ring: Pos = {};
ang.forEach((a, i) => (ring['C' + (i + 1)] = [R6 * Math.cos(a * D2R), R6 * Math.sin(a * D2R), i === 4 ? -0.62 : 0]));
const O: Vec3 = vfrom(ring.C1, [0, 1, 0], 1.22);
const Ldir: Vec3 = [Math.sin(60 * D2R), Math.cos(60 * D2R), 0]; // in-plane sp2 lone-pair direction of O
const C3 = ring.C3;
const r3 = vnorm(C3);
let [tUp, tDn] = fill2(C3, ring.C2, ring.C4);
if (tUp[2] < tDn[2]) [tUp, tDn] = [tDn, tUp];
const u = vnorm(vsub(ring.C3, ring.C2));
const m = vmul(vadd(ring.C2, ring.C3), 0.5);
const sv = vnorm(vadd(u, vmul(r3, 0.7))); // Me–Cu–Me axis: along C2→C3, tilted outward to keep clear of the C4 hydrogens
const sP = vnorm(vsub(sv, vmul(tUp, vdot(sv, tUp)))); // perpendicular to tUp, pointing past C3 and outward
const at = (a: number, s: number, len: number) => vfrom(C3, vnorm(vadd(vmul(tUp, Math.cos(a * D2R)), vmul(sP, s * Math.sin(a * D2R)))), len);

interface Fr { cu: Vec3; m1: Vec3; m2: Vec3; li: number; p: number; mig?: boolean; onC3?: boolean }
const bentMe = (cu: Vec3, half: number): [Vec3, Vec3] => [
  vfrom(cu, vadd(vmul(Z, Math.cos(half * D2R)), vmul(sv, Math.sin(half * D2R))), 1.95),
  vfrom(cu, vadd(vmul(Z, Math.cos(half * D2R)), vmul(sv, -Math.sin(half * D2R))), 1.95),
];
const cuR = vadd(m, [-0.6, 0, 4.2]);
const cuT1 = vadd(m, [-0.3, 0, 2.9]);
const cuI1 = vadd(m, [0, 0, 2.0]);
const cuI2 = vfrom(C3, tUp, 1.98);
const I1me = bentMe(cuI1, 70);
const I2me: [Vec3, Vec3] = [vfrom(cuI2, sP, 1.95), vfrom(cuI2, tUp, 1.95)];
const cuT3 = at(-22, 1, 2.15);
const cuP = at(-35, 1, 4.2);
const m1P = vfrom(C3, tUp, 1.53);
const L3 = (a: Vec3, b: Vec3, t: number): Vec3 => [lerp(a[0], b[0], t), lerp(a[1], b[1], t), lerp(a[2], b[2], t)];
const FR: Fr[] = [
  { cu: cuR, m1: vfrom(cuR, sv, 1.95), m2: vfrom(cuR, sv, -1.95), li: 3.4, p: 0 },
  { cu: cuT1, ...(([a, b]) => ({ m1: a, m2: b }))(bentMe(cuT1, 80)), li: 2.6, p: 0 },
  { cu: cuI1, m1: I1me[0], m2: I1me[1], li: 1.95, p: 0.1 },
  { cu: L3(cuI1, cuI2, 0.5), m1: L3(I1me[0], I2me[0], 0.5), m2: L3(I1me[1], I2me[1], 0.5), li: 1.93, p: 0.55 },
  { cu: cuI2, m1: I2me[0], m2: I2me[1], li: 1.9, p: 1, onC3: true },
  { cu: cuT3, m1: at(40, 1, 2.1), m2: vfrom(cuT3, vnorm(vsub(cuT3, C3)), 1.95), li: 1.9, p: 1, mig: true },
  { cu: cuP, m1: m1P, m2: vfrom(cuP, vnorm(vsub(cuP, m1P)), 1.95), li: 1.88, p: 1 },
];
const memo: Record<string, Vec3> = {};
const POS: Pos[] = FR.map((f, i) => {
  const p: Pos = { ...ring, O, Li: vfrom(O, Ldir, f.li), Cu: f.cu, Cm1: f.m1, Cm2: f.m2 };
  p.H2 = vfrom(ring.C2, vnorm(ring.C2), 1.08);
  p.H3 = vfrom(C3, vnorm(vadd(vmul(r3, 1 - f.p), vmul(tDn, f.p))), 1.09);
  const heavy: [string, string][] = [['C3', 'C4'], ['C4', 'C5'], ['C5', 'C6'], ['C6', 'C1'], ['Cu', 'Cm2']];
  if (f.mig) {
    // migrating methyl: its sp3 lobe points between Cu and C3, the H umbrella faces away from both
    const ax = vnorm(vadd(vnorm(vsub(f.m1, f.cu)), vnorm(vsub(f.m1, C3))));
    p.Xm = vsub(f.m1, ax);
    heavy.push(['Cm1', 'Xm']);
  } else heavy.push(i === 6 ? ['C3', 'Cm1'] : ['Cu', 'Cm1']);
  const o = addH(p, heavy, { C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'], C6: ['H6a', 'H6b'], Cm1: ['Hm1', 'Hm2', 'Hm3'], Cm2: ['Hm4', 'Hm5', 'Hm6'] }, memo);
  delete o.Xm;
  return o;
});

const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const atoms: AtomDef[] = [
  { id: 'Cu', el: 'Cu' }, { id: 'Li', el: 'Li' }, { id: 'O', el: 'O' },
  ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Cm1', 'Cm2'].map((id) => ({ id, el: 'C' })),
  ...['H2', 'H3', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b', 'Hm1', 'Hm2', 'Hm3', 'Hm4', 'Hm5', 'Hm6'].map((id) => ({ id, el: 'H' })),
];
const bonds: BondDef[] = [
  { a: 'C1', b: 'O', o: 2 }, { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 2 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
  { a: 'C2', b: 'H2', o: 1 }, { a: 'C3', b: 'H3', o: 1 }, ...hb('C4', ['H4a', 'H4b']), ...hb('C5', ['H5a', 'H5b']), ...hb('C6', ['H6a', 'H6b']),
  { a: 'Cu', b: 'Cm1', o: 1 }, { a: 'Cu', b: 'Cm2', o: 1 }, ...hb('Cm1', ['Hm1', 'Hm2', 'Hm3']), ...hb('Cm2', ['Hm4', 'Hm5', 'Hm6']),
  { a: 'Li', b: 'O', o: 0, dative: 'O' }, { a: 'Cu', b: 'C2', o: 0 }, { a: 'Cu', b: 'C3', o: 0 }, { a: 'C3', b: 'Cm1', o: 0 },
];
const lps: LpDef[] = [
  { id: 'o1', atom: 'O', away: 'C1', ang: 60, az: 0, ref: 'Li' }, { id: 'o2', atom: 'O', away: 'C1', ang: 60, az: 180, ref: 'Li' },
  { id: 'o3', atom: 'O', perp: ['C1', 'Li'], on: 0 },
  { id: 'cuLP', atom: 'Cu', toward: 'C3' },
];
const cn = (t: string): NoteDef[] => [{ id: 'ox', at: 'Cu', off: [-2.2, 0.6, 0.3], text: t }];
const exc = { Cu: 'metal' as const };
const keyframes: Keyframe[] = [
  {
    title: '2-环己烯酮 + Me₂CuLi（Et₂O，−78 °C）', pos: POS[0], q: { Li: '+', Cu: '−' }, arrows: ['k1', 'p1'], notes: cn('Cu(I) · d¹⁰ · 14 e⁻'), exceptions: exc, ep: 0,
    text: '二甲基铜锂（Gilman 试剂）中 Cu(I) 为 d¹⁰，Me–Cu–Me 近似直线。铜酸盐是“软”亲核试剂，进攻烯酮的 β-碳（C3）。',
  },
  {
    title: '过渡态 TS1‡（Li⁺ 配位、Cu–π 络合）', ts: true, pos: POS[1], bonds: { 'Li-O': 0.5, 'Cu-C2': 0.25, 'Cu-C3': 0.25 }, lp: { o1: 0.5 }, q: { Li: 'δ+', Cu: 'δ−' }, arrows: ['k1', 'p1'], orbs: ['bd'], notes: cn('Cu(I) · d¹⁰'), ep: 0.12,
    text: 'Li⁺ 与羰基氧配位，使 C=C–C=O 体系更缺电子；铜从 C=C 的一面靠近，Me–Cu–Me 弯曲。',
  },
  {
    title: 'Cu(I)–π 络合物（d→π* 反馈）', pos: POS[2], bonds: { 'Li-O': 1, 'Cu-C2': 0.5, 'Cu-C3': 0.5, 'C2-C3': 1.5 }, lp: { o1: 0 }, q: { Li: '+', Cu: '−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['bd'], notes: cn('Cu(I) · d¹⁰ · 16 e⁻'), exceptions: exc, ep: 0.28,
    text: 'Cu 的满 d 轨道向烯酮的 π*（LUMO）反馈电子，C2=C3 键被削弱（图中画成 1.5 级）。',
    orb: '烯酮 π*（LUMO，定性示意）在 β-碳 C3 上系数最大，C2–C3、C1–O 之间各有一个节面；Cu 的 d 轨道两叶分别与 C3、C2 上相位相同的叶重叠。',
  },
  {
    title: '过渡态 TS2‡（氧化加成到 C3）', ts: true, pos: POS[3], bonds: { 'Cu-C2': 0.25, 'Cu-C3': 0.75, 'C2-C3': 1.25, 'C1-C2': 1.5, 'C1-O': 1.5 }, lp: { cuLP: 0.4, o3: 0.5 }, q: { O: 'δ−', Li: '+' }, arrows: ['a1', 'a2', 'a3'], orbs: ['bd'], notes: cn('Cu(I)→Cu(III)'), ep: 0.42,
    text: 'Cu 的一对 d 电子形成 Cu–C3 σ 键，C2=C3 的 π 电子移到 C1=C2，C=O 的 π 电子移到氧上。C3 开始变为 sp³。',
  },
  {
    title: 'Cu(III) σ-络合物（β-铜基烯醇锂）', pos: POS[4], bonds: { 'Cu-C2': 0, 'Cu-C3': 1, 'C2-C3': 1, 'C1-C2': 2, 'C1-O': 1 }, lp: { cuLP: 0, o3: 1 }, q: { O: '−', Li: '+' }, arrows: ['r1', 'r2'], orbs: ['re'], notes: cn('Cu(III) · d⁸ · 14 e⁻'), exceptions: exc, ep: 0.58,
    text: 'Cu 被氧化为 Cu(III)（d⁸），带三个烷基：两个甲基和 C3。底物部分已经是烯醇锂。T 形三配位的第四个位置实际由溶剂或簇中的其他原子占据（待核实）。',
    orb: 'Cu–CH₃ 与 Cu–C3 两个 σ 键处于顺式，成键电子可直接组合成新的 C3–CH₃ σ 键（还原消除）。',
  },
  {
    title: '过渡态 TS3‡（还原消除）', ts: true, pos: POS[5], bonds: { 'Cu-C3': 0.5, 'C3-Cm1': 0.5, 'Cu-Cm1': 0.5 }, lp: { cuLP: 0.4 }, q: { O: '−', Li: '+' }, arrows: ['r1', 'r2'], orbs: ['re'], notes: cn('Cu(III)→Cu(I)'), ep: 0.74,
    text: '甲基从 Cu 迁移到 C3，碳构型保持；Cu 收回一对电子。',
  },
  {
    title: '烯醇锂 + MeCu', pos: POS[6], bonds: { 'Cu-C3': 0, 'C3-Cm1': 1, 'Cu-Cm1': 0 }, lp: { cuLP: 1 }, q: { O: '−', Li: '+' }, notes: cn('Cu(I) · d¹⁰ · 12 e⁻'), exceptions: exc, ep: 1,
    text: '得到 3-甲基环己-1-烯-1-醇锂（O⁻/Li⁺ 只是记账）和 MeCu。酸化后烯醇互变为 3-甲基环己酮。C3 为新的手性中心，但两面进攻概率相同，产物为外消旋体。',
  },
];

const rx: Reaction = {
  id: 'gilman',
  module: 'organometallic',
  netCharge: 0,
  equation: '2-环己烯酮 + Me₂CuLi →（Et₂O，−78 °C）烯醇锂 + MeCu →（H₃O⁺）3-甲基环己酮',
  view: { target: [-1.0, -0.8, 1.0], dir: [0.45, -0.7, 0.55], dist: 19 },
  atoms,
  bonds,
  centers: { en: ['C2', 'C3'] },
  lps,
  orbitals: [
    {
      id: 'bd',
      lobes: [
        { at: 'Cu', toward: 'C3', len: 0.85, w: 0.48, ph: 1 }, { at: 'Cu', toward: 'C2', len: 0.85, w: 0.48, ph: -1 },
        { at: 'C3', dir: Z, len: 0.8, w: 0.46, ph: 1 }, { at: 'C3', dir: [0, 0, -1], len: 0.8, w: 0.46, ph: -1 },
        { at: 'C2', dir: Z, len: 0.55, w: 0.36, ph: -1 }, { at: 'C2', dir: [0, 0, -1], len: 0.55, w: 0.36, ph: 1 },
        { at: 'C1', dir: Z, len: 0.5, w: 0.33, ph: -1 }, { at: 'C1', dir: [0, 0, -1], len: 0.5, w: 0.33, ph: 1 },
        { at: 'O', dir: Z, len: 0.38, w: 0.28, ph: 1 }, { at: 'O', dir: [0, 0, -1], len: 0.38, w: 0.28, ph: -1 },
      ],
      nodes: [{ between: ['C2', 'C3'], f: 0.5, r: 0.45 }, { between: ['C1', 'O'], f: 0.5, r: 0.4 }],
    },
    { id: 're', lobes: [{ between: ['Cu', 'Cm1'], w: 0.45, ph: 1 }, { between: ['Cu', 'C3'], w: 0.45, ph: 1 }] },
  ],
  arrows: [
    { id: 'k1', from: { lp: 'o1' }, to: { atom: 'Li' } },
    { id: 'p1', from: { lp: 'cuLP' }, to: { bond: ['C2', 'C3'] }, bend: 0.4 },
    { id: 'a1', from: { lp: 'cuLP' }, to: { bond: ['Cu', 'C3'] }, bend: 0.45 },
    { id: 'a2', from: { bond: ['C2', 'C3'] }, to: { bond: ['C1', 'C2'] }, side: [0, 0, -1], bend: 0.45 },
    { id: 'a3', from: { bond: ['C1', 'O'] }, to: { atom: 'O' }, side: [0, 0, -1], bend: 0.45 },
    { id: 'r1', from: { bond: ['Cu', 'Cm1'] }, to: { bond: ['C3', 'Cm1'] }, bend: 0.45 },
    { id: 'r2', from: { bond: ['Cu', 'C3'] }, to: { atom: 'Cu' }, bend: 0.45 },
  ],
  keyframes,
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.62, type: 'R', label: '烯酮 + R₂CuLi' },
      { id: 'TS1', x: 0.12, E: 0.66, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.28, E: 0.48, type: 'I', label: 'π 络合物' },
      { id: 'TS2', x: 0.42, E: 0.62, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.58, E: 0.44, type: 'I', label: 'Cu(III)' },
      { id: 'TS3', x: 0.74, E: 0.7, type: 'TS', label: 'RE‡' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '烯醇锂' },
    ],
  },
  caveats: [
    '存在争议：是否经过 Cu(III) 中间体。本动画按主流教材写法（π 络合 → 氧化加成成 Cu(III) → 还原消除）；低温 NMR 已观察到相关 Cu(III) 物种，但也有观点认为反应经单电子转移，或 Cu(III) 只存在于过渡态附近。',
    '还原消除常被认为是决速步（待核实）。',
    '真实试剂是 (Me₂CuLi)₂ 二聚体或更大的簇，Li⁺ 同时桥连甲基和羰基氧；这里用单体并省略溶剂。O⁻/Li⁺、Cu⁻ 只是记账。',
    '图中 Cu(III) 的价电子数按离子法计数（d⁸ + 3 个烷基 = 14 e⁻），第四配位未画出。',
  ],
  factors: [
    {
      id: 'nu', label: '亲核试剂（Nucleophile）', def: 0,
      options: [
        { label: 'Me₂CuLi（本例）', text: '软亲核试剂，经 Cu 的 d→π* 作用进攻 β-碳：1,4-加成。' },
        { label: 'MeLi', dE: { TS2: 0.2 }, text: '硬亲核试剂，电荷控制，直接进攻羰基碳：主要发生 1,2-加成，得到叔醇。机理改变，见有机锂反应。', jump: 'organolithium' },
        { label: 'MeMgBr', dE: { TS2: 0.15 }, text: '以 1,2-加成为主；加入催化量 CuI 后转为 1,4-加成（原位生成有机铜物种）。', jump: 'grignard' },
      ],
    },
    {
      id: 'add', label: '添加剂（Additive）', def: 0,
      options: [
        { label: '无', text: '普通条件，−78 °C 到 0 °C 进行。' },
        { label: 'TMSCl', dE: { TS2: -0.08, TS3: -0.08 }, text: 'TMSCl 把生成的烯醇盐捕获为硅基烯醇醚，并加快加成（定性；加速的确切原因存在争议）。' },
        { label: 'BF₃·OEt₂', dE: { TS2: -0.1 }, text: 'Lewis 酸活化烯酮，可用于位阻大或活性低的受体（Yamamoto 条件）。' },
      ],
    },
    {
      id: 'trap', label: '烯醇盐的后续反应', def: 0,
      options: [
        { label: '酸化（H₃O⁺）', text: '得到 3-甲基环己酮。' },
        { label: '加入 MeI（串联烷基化）', text: '烯醇锂在 C2 上被烷基化，得到 2,3-二取代环己酮，新取代基多与 3-位甲基成反式。烯醇盐 C/O 烷基化见对应反应。', jump: 'enolate-c-o-alkylation' },
      ],
    },
  ],
};
export default rx;
