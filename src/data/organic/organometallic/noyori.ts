import type { AtomDef, BondDef, CycleDef, LpDef, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, tet3, vadd, vfrom, vmul, vnorm } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Noyori asymmetric hydrogenation of a β-keto ester (inner-sphere, monohydride):
 * MeC(O)CH2CO2Me + H2 →（(R)-BINAP–Ru(II)）(R)-MeCH(OH)CH2CO2Me.
 * Active species RuHCl(BINAP) (BINAP drawn as two cis PMe3; the chiral environment is not modelled).
 * Steps: O,O-chelation → hydride transfer to the ketone carbon → H2 heterolysis (alkoxide takes H⁺, Ru–H forms)
 *        → product release. Ru(II) throughout.
 * Ru at origin; P at 135° / 225° (xy); Cl at −z; hydride at +z; the chelate ring lies on the +x side.
 * The hydride reaches C3 from the +z face, which gives the (R) alcohol for this layout (checked by signed volume).
 */
const Z: Vec3 = [0, 0, 1];
const O: Vec3 = [0, 0, 0];
const dir = (a: number): Vec3 => [Math.cos(a * D2R), Math.sin(a * D2R), 0];
const lerpV = (a: Vec3, b: Vec3, t: number): Vec3 => vadd(vmul(a, 1 - t), vmul(b, t));

/* chelated substrate (local = global, Ru at origin): six-membered Ru–Ok–C3–C2–C1–Oe ring */
const chel = (c3z: number): Pos => {
  const o: Pos = {
    Ok: [1.55, 1.4, 0.15], C3: [2.75, 1.3, c3z], C2: [3.5, 0.02, 0], C1: [2.78, -1.25, 0], Oe: [1.55, -1.4, 0],
  };
  o.C4 = vfrom(o.C3, [0.58, 0.82, -c3z * 0.6], 1.5);
  o.Om = vfrom(o.C1, [0.58, -0.82, 0], 1.34);
  o.Cm = vfrom(o.Om, [-0.25, -0.97, 0], 1.43);
  return o;
};
const shift = (p: Pos, d: Vec3): Pos => Object.fromEntries(Object.entries(p).map(([k, v]) => [k, vadd(v, d)]));
const CH = chel(0.3);
const FAR: Vec3 = [3.2, 0.4, 0.6];
const H2FAR: Pos = { Hx: [1.0, 3.2, 3.6], Hy: [1.5, 3.6, 3.2] };
const HrRu: Vec3 = [0, 0, 1.58];
const HrC3 = (c: Pos): Vec3 => vfrom(c.C3, [-0.15, -0.05, 1], 1.1);
const I2 = chel(0.55);
const FR: Pos[] = [
  { ...shift(chel(0), FAR), Hr: HrRu, ...H2FAR },
  { ...shift(chel(0.1), vmul(FAR, 0.45)), Hr: HrRu, ...H2FAR },
  { ...CH, Hr: HrRu, ...H2FAR },
  { ...chel(0.7), Hr: [1.25, 0.65, 1.62], ...H2FAR },
  { ...I2, Hr: HrC3(I2), ...lerpV3(H2FAR, { Hx: [0.4, 1.4, 3.0], Hy: [1.1, 1.8, 3.1] }, 0.6) },
  { ...I2, Hr: HrC3(I2), Hx: [0.15, 0.25, 1.75], Hy: [0.9, 0.95, 1.6] },
  { ...I2, Hr: HrC3(I2), Hx: [0, 0, 1.58], Hy: vfrom(I2.Ok, [-0.25, 0.75, 0.6], 0.97) },
  { ...shift({ ...I2, Hr: HrC3(I2), Hy: vfrom(I2.Ok, [-0.25, 0.75, 0.6], 0.97) }, vmul(FAR, 0.45)), Hx: [0, 0, 1.58] },
  { ...shift({ ...I2, Hr: HrC3(I2), Hy: vfrom(I2.Ok, [-0.25, 0.75, 0.6], 0.97) }, vmul(FAR, 1.1)), Hx: [0, 0, 1.58] },
];
function lerpV3(a: Pos, b: Pos, t: number): Pos {
  const o: Pos = {};
  for (const k in a) o[k] = lerpV(a[k], b[k], t);
  return o;
}
const RP1 = 15;
const RP2 = 30;
const lig = (tag: string, u: Vec3, roll: number): Pos => {
  const P = vfrom(O, u, 2.3);
  const o: Pos = { ['P' + tag]: P };
  tet3(vnorm(u), Z, roll).forEach((d, k) => {
    const c = `M${tag}${'abc'[k]}`;
    o[c] = vfrom(P, d, 1.82);
    tet3(d, Z, 60).forEach((h, j) => (o[c + (j + 1)] = vfrom(o[c], h, 1.09)));
  });
  return o;
};
const LIG: Pos = { ...lig('1', dir(132), RP1), ...lig('2', dir(228), RP2), Cl: [0, 0, -2.4] };
const memo: Record<string, Vec3> = {};
const P = FR.map((f) => {
  const o: Pos = { Ru: O, ...LIG, ...f };
  return addH(o, [['C3', 'C2'], ['C2', 'C1'], ['C3', 'C4'], ['Om', 'Cm']], { C2: ['H2a', 'H2b'], C4: ['H4a', 'H4b', 'H4c'], Cm: ['Hm1', 'Hm2', 'Hm3'] }, memo);
});

/* ---------- atoms & bonds ---------- */
const atoms: AtomDef[] = [{ id: 'Ru', el: 'Ru' }, { id: 'Cl', el: 'Cl' }];
const bonds: BondDef[] = [{ a: 'Ru', b: 'Cl', o: 1 }];
['1', '2'].forEach((t) => {
  atoms.push({ id: 'P' + t, el: 'P' });
  bonds.push({ a: 'Ru', b: 'P' + t, o: 1, dative: 'P' + t });
  ['a', 'b', 'c'].forEach((c) => {
    const C = `M${t}${c}`;
    atoms.push({ id: C, el: 'C' });
    bonds.push({ a: 'P' + t, b: C, o: 1 });
    [1, 2, 3].forEach((j) => {
      atoms.push({ id: C + j, el: 'H' });
      bonds.push({ a: C, b: C + j, o: 1 });
    });
  });
});
['C1', 'C2', 'C3', 'C4', 'Cm'].forEach((id) => atoms.push({ id, el: 'C' }));
['Ok', 'Oe', 'Om'].forEach((id) => atoms.push({ id, el: 'O' }));
['Hr', 'Hx', 'Hy', 'H2a', 'H2b', 'H4a', 'H4b', 'H4c', 'Hm1', 'Hm2', 'Hm3'].forEach((id) => atoms.push({ id, el: 'H' }));
bonds.push(
  { a: 'C3', b: 'Ok', o: 2 }, { a: 'C3', b: 'C2', o: 1 }, { a: 'C2', b: 'C1', o: 1 }, { a: 'C1', b: 'Oe', o: 2 }, { a: 'C1', b: 'Om', o: 1 }, { a: 'Om', b: 'Cm', o: 1 }, { a: 'C3', b: 'C4', o: 1 },
  { a: 'C2', b: 'H2a', o: 1 }, { a: 'C2', b: 'H2b', o: 1 }, { a: 'C4', b: 'H4a', o: 1 }, { a: 'C4', b: 'H4b', o: 1 }, { a: 'C4', b: 'H4c', o: 1 },
  { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
  { a: 'Ru', b: 'Hr', o: 1 }, { a: 'Hx', b: 'Hy', o: 1 },
  { a: 'Ru', b: 'Ok', o: 0, dative: 'Ok' }, { a: 'Ru', b: 'Oe', o: 0, dative: 'Oe' }, { a: 'C3', b: 'Hr', o: 0 }, { a: 'Ru', b: 'Hx', o: 0 }, { a: 'Ok', b: 'Hy', o: 0 },
);
const lps: LpDef[] = [
  { id: 'ok1', atom: 'Ok', away: 'C3', ang: 60, az: 0, ref: 'Ru' }, { id: 'ok2', atom: 'Ok', away: 'C3', ang: 60, az: 180, ref: 'Ru' },
  { id: 'ok3', atom: 'Ok', toward: 'Hx', on: 0 },
  { id: 'oe1', atom: 'Oe', away: 'C1', ang: 60, az: 0, ref: 'Ru' }, { id: 'oe2', atom: 'Oe', away: 'C1', ang: 60, az: 180, ref: 'Ru' },
  { id: 'om1', atom: 'Om', tet: ['C1', 'Cm'], k: 0 }, { id: 'om2', atom: 'Om', tet: ['C1', 'Cm'], k: 1 },
  ...[0, 120, 240].map((az, i) => ({ id: `clL${i + 1}`, atom: 'Cl', away: 'Ru', ang: 70.5, az, hint: [1, 0, 0] as Vec3 })),
];
const nt = (t: string): NoteDef[] => [{ id: 'ox', at: 'Ru', off: [-1.6, 1.6, 1.4], text: t }];

const cycle: CycleDef = {
  title: '催化循环（内层单氢化物机理）',
  nodes: [
    { id: 'h', label: 'RuHCl(BINAP)', ox: 'Ru(II)', e: 14, ep: 0 },
    { id: 'ch', label: 'O,O-螯合物', ox: 'Ru(II)', e: 18, ep: 0.26 },
    { id: 'al', label: 'Ru–烷氧基', ox: 'Ru(II)', e: 16, ep: 0.52 },
    { id: 'pr', label: 'RuH(产物)', ox: 'Ru(II)', e: 18, ep: 0.76 },
  ],
  steps: ['底物 O,O-螯合', '负氢转移到羰基碳', 'H₂ 异裂（烷氧基接受 H⁺）', '产物解离'],
};

const rx: Reaction = {
  id: 'noyori',
  module: 'organometallic',
  netCharge: 0,
  equation: 'CH₃COCH₂CO₂Me + H₂ →（(R)-BINAP–Ru(II)）(R)-CH₃CH(OH)CH₂CO₂Me（BINAP 画成两个 PMe₃）',
  view: { target: [1.8, 0.3, 0.6], dir: [0.15, -0.45, 0.88], dist: 20 },
  atoms,
  bonds,
  lps,
  orbitals: [
    {
      id: 'ht',
      lobes: [
        { between: ['Ru', 'Hr'], w: 0.42, ph: 1 },
        { at: 'C3', dir: Z, len: 0.75, w: 0.45, ph: 1 }, { at: 'C3', dir: [0, 0, -1], len: 0.75, w: 0.45, ph: -1 },
        { at: 'Ok', dir: Z, len: 0.5, w: 0.34, ph: -1 }, { at: 'Ok', dir: [0, 0, -1], len: 0.5, w: 0.34, ph: 1 },
      ],
      nodes: [{ between: ['C3', 'Ok'], f: 0.5, r: 0.4 }],
    },
    { id: 'hh', lobes: [{ between: ['Hx', 'Hy'], w: 0.36, ph: 1 }, { at: 'Ru', toward: 'Hx', len: 0.9, w: 0.5, ph: 1 }, { at: 'Ok', toward: 'Hy', len: 0.6, w: 0.38, ph: 1 }] },
  ],
  arrows: [
    { id: 'c1', from: { lp: 'ok1' }, to: { atom: 'Ru' } },
    { id: 'c2', from: { lp: 'oe1' }, to: { atom: 'Ru' } },
    { id: 'h1', from: { bond: ['Ru', 'Hr'] }, to: { bond: ['C3', 'Hr'] }, bend: 0.45 },
    { id: 'h2', from: { bond: ['C3', 'Ok'] }, to: { atom: 'Ok' }, side: [0, 0, -1], bend: 0.45 },
    { id: 'g1', from: { bond: ['Hx', 'Hy'] }, to: { bond: ['Ru', 'Hx'] }, bend: 0.45 },
    { id: 'g2', from: { lp: 'ok3' }, to: { bond: ['Ok', 'Hy'] }, bend: 0.4 },
    { id: 'd1', from: { bond: ['Ru', 'Ok'] }, to: { atom: 'Ok' }, bend: 0.4 },
    { id: 'd2', from: { bond: ['Ru', 'Oe'] }, to: { atom: 'Oe' }, bend: 0.4 },
  ],
  keyframes: [
    {
      title: 'RuHCl(BINAP) + 乙酰乙酸甲酯 + H₂', pos: P[0], arrows: ['c1', 'c2'], notes: nt('Ru(II) · 14 e⁻'), ep: 0,
      text: 'RuCl₂(BINAP) 与 H₂ 作用失去 HCl，生成单氢化物 RuHCl(BINAP)（d⁶）。β-酮酯用酮羰基氧和酯羰基氧双齿螯合。BINAP 在图中画成两个 PMe₃，手性环境未画出。',
    },
    { title: '螯合配位（TS1‡）', ts: true, pos: P[1], bonds: { 'Ru-Ok': 0.5, 'Ru-Oe': 0.5 }, lp: { ok1: 0.5, oe1: 0.5 }, arrows: ['c1', 'c2'], notes: nt('Ru(II)'), ep: 0.13, text: '两个羰基氧同时靠近 Ru。' },
    {
      title: 'O,O-螯合物（18 电子）', pos: P[2], bonds: { 'Ru-Ok': 1, 'Ru-Oe': 1 }, lp: { ok1: 0, oe1: 0 }, arrows: ['h1', 'h2'], orbs: ['ht'], notes: nt('Ru(II) · 18 e⁻'), ep: 0.26,
      text: '六元螯合环把酮羰基固定在 Ru–H 旁边。BINAP 的手性把螯合物的两面区分开：只有一面能接受负氢。',
      orb: 'Ru–H σ 键（满）与 C=O π*（定性示意，羰基碳一端系数大）同相重叠；O 配位到 Ru 上使 π* 能量降低。',
    },
    { title: '负氢转移（TS2‡）', ts: true, pos: P[3], bonds: { 'Ru-Hr': 0.5, 'C3-Hr': 0.5, 'C3-Ok': 1.5 }, lp: { ok3: 0.5 }, q: { Ok: 'δ−' }, arrows: ['h1', 'h2'], orbs: ['ht'], notes: nt('Ru(II)'), ep: 0.4, text: '负氢从 +z 一面加到羰基碳 C3 上，C=O 的 π 电子移到氧上。决定立体化学的一步。' },
    {
      title: 'Ru–烷氧基中间体', pos: P[4], bonds: { 'Ru-Hr': 0, 'C3-Hr': 1, 'C3-Ok': 1 }, lp: { ok3: 1 }, q: { Ok: '−', Ru: '+' }, arrows: ['g1', 'g2'], orbs: ['hh'], notes: nt('Ru(II) · 16 e⁻'), ep: 0.52,
      text: 'C3 已成为手性中心：负氢从图中 +z 面进入，得到 (R) 构型（(R)-BINAP 时）。O⁻ / Ru⁺ 只用于记账。随后 H₂ 配位到空出的位置。',
    },
    { title: 'H₂ 异裂（TS3‡）', ts: true, pos: P[5], bonds: { 'Hx-Hy': 0.5, 'Ru-Hx': 0.5, 'Ok-Hy': 0.5 }, lp: { ok3: 0.5 }, q: { Ok: 'δ−' }, arrows: ['g1', 'g2'], orbs: ['hh'], notes: nt('Ru(II)'), ep: 0.64, text: '四中心过渡态 Ru–H–H–O：H⁻ 留在 Ru 上，H⁺ 转给烷氧基氧。Ru 的氧化态不变。' },
    {
      title: 'RuHCl(BINAP)(β-羟基酯)', pos: P[6], bonds: { 'Hx-Hy': 0, 'Ru-Hx': 1, 'Ok-Hy': 1 }, lp: { ok3: 0 }, arrows: ['d1', 'd2'], notes: nt('Ru(II) · 18 e⁻'), ep: 0.76,
      text: 'Ru–H 再生，产物醇仍以两个氧配位。',
    },
    { title: '产物解离（TS4‡）', ts: true, pos: P[7], bonds: { 'Ru-Ok': 0.5, 'Ru-Oe': 0.5 }, lp: { ok1: 0.5, oe1: 0.5 }, arrows: ['d1', 'd2'], notes: nt('Ru(II)'), ep: 0.88, text: '产物离开。' },
    {
      title: '(R)-3-羟基丁酸甲酯 + RuHCl(BINAP)', pos: P[8], bonds: { 'Ru-Ok': 0, 'Ru-Oe': 0 }, lp: { ok1: 1, oe1: 1 }, notes: nt('Ru(II) · 14 e⁻'), ep: 1,
      text: '得到 (R)-3-羟基丁酸甲酯，对映选择性很高（文献报道 >99% ee 的量级，待核实）。用 (S)-BINAP 则得到 (S) 构型。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.55, type: 'R', label: 'RuHCl' },
      { id: 'TS1', x: 0.13, E: 0.6, type: 'TS', label: '‡' },
      { id: 'I1', x: 0.26, E: 0.38, type: 'I', label: '螯合物' },
      { id: 'TS2', x: 0.4, E: 0.62, type: 'TS', label: 'H⁻‡' },
      { id: 'I2', x: 0.52, E: 0.3, type: 'I', label: 'Ru–OR' },
      { id: 'TS3', x: 0.64, E: 0.56, type: 'TS', label: 'H₂‡' },
      { id: 'I3', x: 0.76, E: 0.24, type: 'I', label: 'RuH(产物)' },
      { id: 'TS4', x: 0.88, E: 0.34, type: 'TS', label: '‡' },
      { id: 'P', x: 1, E: 0.15, type: 'P', label: '产物' },
    ],
  },
  cycle,
  caveats: [
    '存在争议（部分）：BINAP–RuX₂ 还原 β-酮酯通常写作内层机理（底物配位、负氢转移到配位的羰基，本页）；而 Noyori 的 Ru–二胺–双膦催化剂还原简单酮走外层“金属–配体双功能”机理（底物不与金属配位，H⁻ 与 N–H 的 H⁺ 协同转移）。',
    '本页质子来源画成 H₂ 的异裂；实际体系中 HCl / 醇溶剂也可提供质子（待核实）。(R)-BINAP 给出 (R) 产物的对应关系与 ee 数值待核实。',
    'BINAP 画成两个 PMe₃，手性口袋未画出；面选择性只在图中按 +z 面进攻表示。O⁻ / Ru⁺ 只用于记账。',
  ],
  factors: [
    {
      id: 'lig', label: '配体手性（Ligand）', def: 0,
      options: [
        { label: '(R)-BINAP（本例）', text: '负氢从图中 +z 面加到 C3，得到 (R)-醇。' },
        { label: '(S)-BINAP', text: '镜像的手性环境，负氢从另一面进入，得到 (S)-醇。' },
        { label: '外消旋 / 非手性膦', text: '两面进攻机会相等，得外消旋醇。' },
      ],
    },
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: 'β-酮酯（本例）', text: '能双齿螯合，选择性高。' },
        { label: '简单芳基酮', dE: { TS2: 0.2 }, text: '不能螯合，BINAP–RuCl₂ 效果差；需要 Ru–BINAP–二胺催化剂，走外层双功能机理（存在争议，见说明）。' },
      ],
    },
    {
      id: 'cmp', label: '比较：化学计量手性还原', def: 0,
      options: [
        { label: '催化不对称氢化（本例）', text: '少量手性催化剂、H₂ 为还原剂。' },
        { label: 'CBS 还原', text: '手性噁唑硼烷催化硼烷还原，同样区分羰基两面。', jump: 'cbs' },
      ],
    },
  ],
};
export default rx;
