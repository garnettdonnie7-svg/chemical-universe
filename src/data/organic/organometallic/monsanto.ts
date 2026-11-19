import type { AtomDef, BondDef, CycleDef, LpDef, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { coneDir, vadd, vfrom, vnorm } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
/*
 * Monsanto acetic acid process: CH3OH + CO →（[Rh(CO)2I2]⁻ / HI）CH3COOH.
 * Organic steps (not drawn): CH3OH + HI → CH3I + H2O; CH3COI + H2O → CH3COOH + HI.
 * Rhodium cycle: SN2-type oxidative addition of CH3I (rate-determining) → I⁻ coordination → methyl migration to CO
 *                → CO coordination → reductive elimination of CH3COI.
 * cis-[Rh(CO)2I2]⁻ in the xy plane: COa +x, COb +y, I1 −x, I2 −y; CH3I approaches along +z.
 * CO drawn as ⁻C≡O⁺ (Lewis formal charges); the overall −1 charge of the complex is booked on Rh.
 */
const Z: Vec3 = [0, 0, 1];
const O: Vec3 = [0, 0, 0];

/* methyl with C at Cm, umbrella axis u (H's lean towards +u by cone angle ang) */
const methyl = (Cm: Vec3, u: Vec3, ang: number): Pos => {
  const o: Pos = { Cm };
  [0, 120, 240].forEach((az, k) => (o['Hm' + (k + 1)] = vfrom(Cm, coneDir(vnorm(u), [1, 0, 0], ang, az + 30), 1.09)));
  return o;
};

/* ---------- frames ---------- */
const COa: Pos = { Ca: [1.86, 0, 0], Oa: [3.0, 0, 0] };
const COb: Pos = { Cb: [0, 1.86, 0], Ob: [0, 3.0, 0] };
const I12: Pos = { I1: [-2.65, 0, 0], I2: [0, -2.65, 0] };
const COcFar: Pos = { Cc: [2.8, 2.6, 3.8], Oc: [3.4, 3.2, 4.6] };
const ImeFree: Vec3 = [-4.2, -4.2, 2.4];
/* acyl on the +y site: planar Rh–Cb(=Ob)–Cm in the yz plane */
const acyl = (r: number): Pos => {
  const Cb: Vec3 = [0, r, 0];
  return { Cb, Ob: vfrom(Cb, [0, 0.5, -0.866], 1.21), ...methyl(vfrom(Cb, [0, 0.5, 0.866], 1.5), [0, 0.5, 0.866], 70.5) };
};
const AC = acyl(1.98);
const FR: Pos[] = [
  { ...COa, ...COb, ...I12, ...methyl([0, 0, 3.3], [0, 0, 1], 109.5), Ime: [0, 0, 5.45], ...COcFar },
  { ...COa, ...COb, ...I12, ...methyl([0, 0, 2.55], [0, 0, 1], 90), Ime: [0, 0, 4.95], ...COcFar },
  { ...COa, ...COb, ...I12, ...methyl([0, 0, 2.08], [0, 0, 1], 70.5), Ime: ImeFree, ...COcFar },
  { ...COa, ...COb, ...I12, ...methyl([0, 0, 2.08], [0, 0, 1], 70.5), Ime: [-2.3, -2.3, -3.3], ...COcFar },
  { ...COa, ...COb, ...I12, ...methyl([0, 0, 2.08], [0, 0, 1], 70.5), Ime: [0, 0, -2.72], ...COcFar },
  { ...COa, Cb: [0, 1.9, 0.15], Ob: vfrom([0, 1.9, 0.15], [0, 0.6, -0.8], 1.18), ...I12, ...methyl([0, 1.2, 1.7], vnorm([0, 0.2, 1]), 75), Ime: [0, 0, -2.72], ...COcFar },
  { ...COa, ...AC, ...I12, Ime: [0, 0, -2.72], ...COcFar },
  { ...COa, ...AC, ...I12, Ime: [0, 0, -2.72], Cc: [0.6, 0.5, 2.9], Oc: [0.9, 0.8, 4.0] },
  { ...COa, ...AC, ...I12, Ime: [0, 0, -2.72], Cc: [0, 0, 1.9], Oc: [0, 0, 3.05] },
  { ...COa, ...acyl(2.1), ...I12, Ime: [0, 0.75, -2.55], Cc: [0, 0, 1.9], Oc: [0, 0, 3.05] },
  {
    ...COa, ...I12, Cc: [0, 1.86, 0], Oc: [0, 3.0, 0],
    ...((): Pos => {
      const d: Vec3 = [0, 2.6, -3.6];
      const a = acyl(1.98);
      const o: Pos = {};
      for (const k in a) o[k] = vadd(a[k], d);
      o.Ime = vfrom(o.Cb, [0, -0.55, -0.83], 2.15);
      return o;
    })(),
  },
];
const P = FR.map((f) => ({ Rh: O, ...f }));

/* ---------- atoms & bonds ---------- */
const atoms: AtomDef[] = [
  { id: 'Rh', el: 'Rh' }, { id: 'I1', el: 'I' }, { id: 'I2', el: 'I' }, { id: 'Ime', el: 'I' },
  ...['Ca', 'Cb', 'Cc', 'Cm'].map((id) => ({ id, el: 'C' })), ...['Oa', 'Ob', 'Oc'].map((id) => ({ id, el: 'O' })), ...['Hm1', 'Hm2', 'Hm3'].map((id) => ({ id, el: 'H' })),
];
const bonds: BondDef[] = [
  { a: 'Rh', b: 'I1', o: 1 }, { a: 'Rh', b: 'I2', o: 1 },
  { a: 'Rh', b: 'Ca', o: 1, dative: 'Ca' }, { a: 'Ca', b: 'Oa', o: 3 }, { a: 'Rh', b: 'Cb', o: 1, dative: 'Cb' }, { a: 'Cb', b: 'Ob', o: 3 }, { a: 'Cc', b: 'Oc', o: 3 },
  { a: 'Cm', b: 'Ime', o: 1 }, { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
  { a: 'Rh', b: 'Cm', o: 0 }, { a: 'Rh', b: 'Ime', o: 0 }, { a: 'Cb', b: 'Cm', o: 0 }, { a: 'Rh', b: 'Cc', o: 0, dative: 'Cc' }, { a: 'Cb', b: 'Ime', o: 0 },
];
const i3 = (atom: string, from: string): LpDef[] => [0, 120, 240].map((az, k) => ({ id: `${atom}L${k + 1}`, atom, away: from, ang: 70.5, az, hint: Z }));
const lps: LpDef[] = [
  ...i3('I1', 'Rh'), ...i3('I2', 'Rh'), ...i3('Ime', 'Cm'), { id: 'imeL4', atom: 'Ime', toward: 'Rh', on: 0 },
  { id: 'oa1', atom: 'Oa', away: 'Ca' }, { id: 'ob1', atom: 'Ob', away: 'Cb' }, { id: 'oc1', atom: 'Oc', away: 'Cc' }, { id: 'ccLP', atom: 'Cc', away: 'Oc' },
  { id: 'obX', atom: 'Ob', away: 'Cb', ang: 60, az: 90, ref: 'Cm', on: 0 },
  { id: 'rhLP', atom: 'Rh', toward: 'Cm' },
];
const nt = (t: string): NoteDef[] => [{ id: 'ox', at: 'Rh', off: [1.6, -1.6, 1.6], text: t }];
const CO3 = { Ca: '−', Oa: '+', Cb: '−', Ob: '+', Cc: '−', Oc: '+' };

const cycle: CycleDef = {
  title: '铑循环（Monsanto）',
  nodes: [
    { id: 'a', label: '[Rh(CO)₂I₂]⁻', ox: 'Rh(I)', e: 16, ep: 0 },
    { id: 'b', label: 'MeRh(CO)₂I₂ + I⁻', ox: 'Rh(III)', e: 16, ep: 0.22 },
    { id: 'c', label: '[MeRh(CO)₂I₃]⁻', ox: 'Rh(III)', e: 18, ep: 0.4 },
    { id: 'd', label: '[MeC(O)Rh(CO)I₃]⁻', ox: 'Rh(III)', e: 16, ep: 0.58 },
    { id: 'e', label: '[MeC(O)Rh(CO)₂I₃]⁻', ox: 'Rh(III)', e: 18, ep: 0.78 },
  ],
  steps: ['CH₃I 氧化加成（SN2，决速）', 'I⁻ 配位', '甲基迁移到 CO', 'CO 配位', 'CH₃COI 还原消除'],
};

const rx: Reaction = {
  id: 'monsanto',
  module: 'organometallic',
  netCharge: -1,
  equation: 'CH₃I + CO →（[Rh(CO)₂I₂]⁻）CH₃COI；外部：CH₃OH + HI → CH₃I + H₂O，CH₃COI + H₂O → CH₃COOH + HI',
  view: { target: [0, 0.6, 0.4], dir: [0.75, 0.35, 0.55], dist: 22 },
  atoms,
  bonds,
  lps,
  orbitals: [
    {
      id: 'sn2',
      lobes: [
        { at: 'Rh', toward: 'Cm', len: 0.9, w: 0.55, ph: 1 },
        { at: 'Cm', toward: 'Rh', len: 0.6, w: 0.42, ph: 1 }, { at: 'Cm', toward: 'Ime', len: 0.45, w: 0.34, ph: -1 }, { at: 'Ime', toward: 'Cm', len: 0.6, w: 0.42, ph: 1 },
      ],
      nodes: [{ between: ['Cm', 'Ime'], f: 0.4, r: 0.5 }],
    },
    { id: 'mig', lobes: [{ between: ['Rh', 'Cm'], w: 0.45, ph: 1 }, { at: 'Cb', toward: 'Cm', len: 0.7, w: 0.42, ph: 1 }, { at: 'Cb', away: 'Cm', len: 0.55, w: 0.36, ph: -1 }] },
  ],
  arrows: [
    { id: 's1', from: { lp: 'rhLP' }, to: { bond: ['Rh', 'Cm'] }, bend: 0.35 },
    { id: 's2', from: { bond: ['Cm', 'Ime'] }, to: { atom: 'Ime' }, bend: 0.4 },
    { id: 'c1', from: { lp: 'imeL4' }, to: { bond: ['Rh', 'Ime'] }, bend: 0.4 },
    { id: 'm1', from: { bond: ['Rh', 'Cm'] }, to: { bond: ['Cb', 'Cm'] }, bend: 0.45 },
    { id: 'm2', from: { bond: ['Cb', 'Ob'] }, to: { atom: 'Ob' }, bend: 0.4 },
    { id: 'k1', from: { lp: 'ccLP' }, to: { atom: 'Rh' }, bend: 0.4 },
    { id: 'r1', from: { bond: ['Rh', 'Ime'] }, to: { bond: ['Cb', 'Ime'] }, bend: 0.45 },
    { id: 'r2', from: { bond: ['Rh', 'Cb'] }, to: { atom: 'Rh' }, bend: 0.45 },
  ],
  keyframes: [
    {
      title: '顺式 [Rh(CO)₂I₂]⁻ + CH₃I', pos: P[0], q: { ...CO3, Rh: '−' }, arrows: ['s1', 's2'], orbs: ['sn2'], notes: nt('Rh(I) · 16 e⁻'), ep: 0,
      text: '平面四边形 Rh(I)（d⁸，16 电子）阴离子。CH₃I 由甲醇和 HI 生成（未画出）。Rh 的满 d_z² 轨道像亲核试剂一样从背面进攻甲基碳。',
      orb: 'Rh 的 d_z²（满，定性示意）与 C–I σ* 背面一叶同相重叠：SN2 式氧化加成。',
    },
    { title: 'SN2 式氧化加成（TS1‡，决速）', ts: true, pos: P[1], bonds: { 'Rh-Cm': 0.5, 'Cm-Ime': 0.5 }, lp: { rhLP: 0.5, imeL4: 0.5 }, q: { ...CO3, Rh: 'δ−', Ime: 'δ−' }, arrows: ['s1', 's2'], orbs: ['sn2'], notes: nt('Rh(I)→Rh(III)'), ep: 0.11, text: '线形 Rh···C···I 过渡态，甲基的三个 H 像伞一样翻转（碳构型翻转）。这是整个循环的决速步：速率对 [CH₃I] 和 [Rh] 各为一级。' },
    {
      title: 'MeRh(CO)₂I₂ + I⁻（五配位）', pos: P[2], bonds: { 'Rh-Cm': 1, 'Cm-Ime': 0 }, lp: { rhLP: 0, imeL4: 1 }, q: { ...CO3, Ime: '−' }, arrows: ['c1'], notes: nt('Rh(III) · 16 e⁻'), ep: 0.22,
      text: 'Rh 被氧化为 Rh(III)（d⁶）。碘离子离开后很快重新配位到 Rh 上。',
    },
    { title: 'I⁻ 配位（TS2‡）', ts: true, pos: P[3], bonds: { 'Rh-Ime': 0.5 }, lp: { imeL4: 0.5 }, q: { ...CO3, Ime: 'δ−', Rh: 'δ−' }, arrows: ['c1'], notes: nt('Rh(III)'), ep: 0.31, text: 'I⁻ 占据甲基对位。' },
    {
      title: '[MeRh(CO)₂I₃]⁻（18 电子）', pos: P[4], bonds: { 'Rh-Ime': 1 }, lp: { imeL4: 0 }, q: { ...CO3, Rh: '−' }, arrows: ['m1', 'm2'], orbs: ['mig'], notes: nt('Rh(III) · 18 e⁻'), ep: 0.4,
      text: '八面体 Rh(III) 甲基配合物，甲基与 CO 互为顺式。',
      orb: 'Rh–CH₃ σ 键的电子迁移到顺位 CO 的 π*（碳端系数大，定性示意）。',
    },
    { title: '甲基迁移到 CO（TS3‡）', ts: true, pos: P[5], bonds: { 'Rh-Cm': 0.5, 'Cb-Cm': 0.5, 'Cb-Ob': 2.5 }, lp: { obX: 0.5 }, q: { ...CO3, Ob: 'δ+', Rh: 'δ−' }, arrows: ['m1', 'm2'], orbs: ['mig'], notes: nt('Rh(III)'), ep: 0.49, text: '甲基带着成键电子迁移到 CO 碳上。' },
    {
      title: '[MeC(O)Rh(CO)I₃]⁻（酰基，16 电子）', pos: P[6], bonds: { 'Rh-Cm': 0, 'Cb-Cm': 1, 'Cb-Ob': 2 }, lp: { obX: 1 }, q: { Ca: '−', Oa: '+', Cb: '−', Cc: '−', Oc: '+' }, arrows: ['k1'], notes: nt('Rh(III) · 16 e⁻'), ep: 0.58,
      text: '五配位酰基配合物，原甲基所在位置空出。酰基碳–Rh 键按配位键记账（Cb⁻）。',
    },
    { title: 'CO 配位（TS4‡）', ts: true, pos: P[7], bonds: { 'Rh-Cc': 0.5 }, lp: { ccLP: 0.5 }, q: { Ca: '−', Oa: '+', Cb: '−', Cc: '−', Oc: '+' }, arrows: ['k1'], notes: nt('Rh(III)'), ep: 0.68, text: '溶液中的 CO 配位到空位上。' },
    {
      title: '[MeC(O)Rh(CO)₂I₃]⁻（18 电子）', pos: P[8], bonds: { 'Rh-Cc': 1 }, lp: { ccLP: 0 }, q: { Ca: '−', Oa: '+', Cb: '−', Cc: '−', Oc: '+' }, arrows: ['r1', 'r2'], notes: nt('Rh(III) · 18 e⁻'), ep: 0.78,
      text: '酰基与一个碘互为顺式，发生还原消除，生成乙酰碘。',
    },
    { title: '还原消除（TS5‡）', ts: true, pos: P[9], bonds: { 'Rh-Ime': 0.5, 'Cb-Ime': 0.5, 'Rh-Cb': 0.5 }, lp: { rhLP: 0.5 }, q: { Ca: '−', Oa: '+', Cb: 'δ−', Cc: '−', Oc: '+' }, arrows: ['r1', 'r2'], notes: nt('Rh(III)→Rh(I)'), ep: 0.89, text: 'C–I 键形成，Rh 收回一对电子。' },
    {
      title: 'CH₃COI + [Rh(CO)₂I₂]⁻', pos: P[10], bonds: { 'Rh-Ime': 0, 'Cb-Ime': 1, 'Rh-Cb': 0 }, lp: { rhLP: 1 }, q: { Ca: '−', Oa: '+', Cc: '−', Oc: '+', Rh: '−' }, notes: nt('Rh(I) · 16 e⁻'), ep: 1,
      text: '乙酰碘离开，顺式 [Rh(CO)₂I₂]⁻ 再生（新配位的 CO 回到平面内）。乙酰碘被水解为乙酸并放出 HI，HI 再把甲醇转成 CH₃I。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '[Rh(CO)₂I₂]⁻' },
      { id: 'TS1', x: 0.11, E: 0.82, type: 'TS', label: 'OA‡（决速）' },
      { id: 'I1', x: 0.22, E: 0.48, type: 'I', label: 'MeRh + I⁻' },
      { id: 'TS2', x: 0.31, E: 0.52, type: 'TS', label: '‡' },
      { id: 'I2', x: 0.4, E: 0.36, type: 'I', label: 'MeRhI₃⁻' },
      { id: 'TS3', x: 0.49, E: 0.56, type: 'TS', label: '迁移‡' },
      { id: 'I3', x: 0.58, E: 0.38, type: 'I', label: '酰基' },
      { id: 'TS4', x: 0.68, E: 0.42, type: 'TS', label: '‡' },
      { id: 'I4', x: 0.78, E: 0.28, type: 'I', label: '+CO' },
      { id: 'TS5', x: 0.89, E: 0.5, type: 'TS', label: 'RE‡' },
      { id: 'P', x: 1, E: 0.2, type: 'P', label: 'CH₃COI' },
    ],
  },
  cycle,
  caveats: [
    'CH₃I 的氧化加成是决速步（对 CH₃I 一级、对 CO 零级），这是 Monsanto 法的主流结论。',
    'Cativa 法（Ir 催化）中决速步变为 CO 迁移插入，常加 Ru 促进剂；本页只画 Rh 循环。',
    'CO 画成 ⁻C≡O⁺（Lewis 形式电荷）；配合物的总电荷记在 Rh 上；酰基碳–Rh 按配位键记账（Cb⁻）。',
    'I⁻ 从离去到重新配位的路径为示意；甲醇转化与乙酰碘水解两个有机步骤未画出。',
  ],
  factors: [
    {
      id: 'metal', label: '金属（Metal）', def: 0,
      options: [
        { label: 'Rh（Monsanto，本例）', text: 'CH₃I 氧化加成决速。' },
        { label: 'Ir（Cativa）', dE: { TS1: -0.25, TS3: 0.25 }, text: 'Ir 的氧化加成快得多，决速步变为 CO 迁移插入（需要促进剂帮助脱去 I⁻）。' },
      ],
    },
    {
      id: 'x', label: '碘化物（Iodide）', def: 0,
      options: [
        { label: 'HI / CH₃I（本例）', text: '甲醇必须先转化为 CH₃I：C–I 键弱，SN2 式氧化加成快。' },
        { label: '直接用 CH₃OH', dE: { TS1: 0.4 }, text: 'C–O 键太强、OH⁻ 是差的离去基，不能直接氧化加成；HI 是必需的共催化剂。' },
      ],
    },
    {
      id: 'cmp', label: '比较：SN2', def: 0,
      options: [
        { label: 'Rh 作亲核试剂（本例）', text: '甲基碳构型翻转（甲基本身无手性，用 CHDT 标记可以观察到）。' },
        { label: '有机 SN2', text: '同样的背面进攻与 Walden 翻转。', jump: 'sn2' },
      ],
    },
  ],
};
export default rx;
