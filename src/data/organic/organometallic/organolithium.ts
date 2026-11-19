import type { AtomDef, BondDef, Keyframe, LpDef, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, fill2, vadd, vcross, vdot, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Organolithium, two stages (variants):
 *  '' lithium–halogen exchange: PhBr + n-BuLi (THF, −78 °C) → "ate" complex [Ph–Br–Bu]⁻ Li⁺ → PhLi + n-BuBr.
 *     Equilibrium lies toward the more stable carbanion (sp2 phenyl). The ate pathway is drawn; SET is the other view.
 *  'add' PhLi + PhCHO → four-centre TS → PhCH(OLi)Ph (H3O+ → benzhydrol). Solvent shown as one Me2O on Li.
 * Aggregation of RLi (tetramers / dimers) is not drawn.
 */
const Z: Vec3 = [0, 0, 1];
const ring = (o: Pos, pre: string, hpre: string, c1: string, u: Vec3, inPlane: Vec3) => {
  const v = vnorm(vsub(inPlane, vmul(u, vdot(inPlane, u))));
  const c = vfrom(o[c1], u, 1.39);
  for (let j = 1; j <= 6; j++) {
    const a = (j - 1) * 60 * D2R;
    o[pre + j] = vadd(c, vadd(vmul(u, -1.39 * Math.cos(a)), vmul(v, 1.39 * Math.sin(a))));
    if (j > 1) o[hpre + j] = vfrom(o[pre + j], vsub(o[pre + j], c), 1.08);
  }
};
const RING = (pre: string, hpre: string): { atoms: AtomDef[]; bonds: BondDef[] } => ({
  atoms: [...[1, 2, 3, 4, 5, 6].map((j) => ({ id: pre + j, el: 'C' })), ...[2, 3, 4, 5, 6].map((j) => ({ id: hpre + j, el: 'H' }))],
  bonds: [
    { a: pre + 1, b: pre + 2, o: 2, ref: '@' + pre }, { a: pre + 2, b: pre + 3, o: 1 }, { a: pre + 3, b: pre + 4, o: 2, ref: '@' + pre }, { a: pre + 4, b: pre + 5, o: 1 }, { a: pre + 5, b: pre + 6, o: 2, ref: '@' + pre }, { a: pre + 6, b: pre + 1, o: 1 },
    ...[2, 3, 4, 5, 6].map((j) => ({ a: pre + j, b: hpre + j, o: 1 })),
  ],
});
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const B2 = (a: string, b: string) => [a, b] as [string, string];

/* ---------------- Li–Br exchange ---------------- */
function exchange(): Partial<ReactionBody> {
  const memo: Record<string, Vec3> = {};
  /* per frame: C1–Br, Br–Cb1, Li position (relative), Cb1 sp3 umbrella orientation */
  const T = [
    { cpbr: 1.9, bbr: 3.6, li: 'b' },
    { cpbr: 1.98, bbr: 2.65, li: 'b' },
    { cpbr: 2.22, bbr: 2.28, li: 'm' },
    { cpbr: 2.65, bbr: 2.05, li: 't' },
    { cpbr: 4.2, bbr: 1.96, li: 'p' },
  ];
  const F = T.map((t) => {
    const p: Pos = { Br: [0, 0, 0] };
    p.C1 = [-t.cpbr, 0, 0];
    /* phenyl ring in the xy plane, so Li (−y side) stays in the ring plane on the C1 σ lobe */
    ring(p, 'C', 'H', 'C1', [-1, 0, 0], [0, 1, 0]);
    p.Cb1 = [t.bbr, 0, 0];
    /* n-butyl zig-zag in the xz plane: Br–C1–C2 110°, C–C–C 112°, anti */
    const a1: Vec3 = [Math.cos(70 * D2R), 0, Math.sin(70 * D2R)];
    const a2: Vec3 = [Math.cos(2 * D2R), 0, Math.sin(2 * D2R)];
    p.Cb2 = vfrom(p.Cb1, a1, 1.53);
    p.Cb3 = vfrom(p.Cb2, a2, 1.53);
    p.Cb4 = vfrom(p.Cb3, a1, 1.53);
    /* Li: on the Bu carbon (R, TS1), bridging below Br (ate), moving onto the phenyl σ lobe (TS2, P) */
    p.Li = t.li === 'b' ? vfrom(p.Cb1, vnorm([-0.71, -0.71, 0]), 2.05) : t.li === 'm' ? [0, -2.35, 0] : t.li === 't' ? [-1.0, -1.9, 0] : vfrom(p.C1, [Math.cos(22 * D2R), -Math.sin(22 * D2R), 0], 2.0);
    const heavy: [string, string][] = [['Cb1', 'Cb2'], ['Cb2', 'Cb3'], ['Cb3', 'Cb4']];
    heavy.push(t.li === 'b' ? ['Cb1', 'Li'] : ['Cb1', 'Br']);
    return addH(p, heavy, { Cb1: ['Hb1a', 'Hb1b'], Cb2: ['Hb2a', 'Hb2b'], Cb3: ['Hb3a', 'Hb3b'], Cb4: ['Hb4a', 'Hb4b', 'Hb4c'] }, memo);
  });
  const R = RING('C', 'H');
  const atoms: AtomDef[] = [{ id: 'Br', el: 'Br' }, { id: 'Li', el: 'Li' }, ...['Cb1', 'Cb2', 'Cb3', 'Cb4'].map((id) => ({ id, el: 'C' })), ...R.atoms, ...['Hb1a', 'Hb1b', 'Hb2a', 'Hb2b', 'Hb3a', 'Hb3b', 'Hb4a', 'Hb4b', 'Hb4c'].map((id) => ({ id, el: 'H' }))];
  const bonds: BondDef[] = [
    { a: 'C1', b: 'Br', o: 1 }, { a: 'Cb1', b: 'Br', o: 0 }, { a: 'Cb1', b: 'Li', o: 1 }, { a: 'C1', b: 'Li', o: 0 },
    { a: 'Cb1', b: 'Cb2', o: 1 }, { a: 'Cb2', b: 'Cb3', o: 1 }, { a: 'Cb3', b: 'Cb4', o: 1 },
    ...hb('Cb1', ['Hb1a', 'Hb1b']), ...hb('Cb2', ['Hb2a', 'Hb2b']), ...hb('Cb3', ['Hb3a', 'Hb3b']), ...hb('Cb4', ['Hb4a', 'Hb4b', 'Hb4c']), ...R.bonds,
  ];
  const lps: LpDef[] = [
    { id: 'r1', atom: 'Br', away: 'C1', ang: 90, az: 0, hint: [0, 1, 0] }, { id: 'r2', atom: 'Br', away: 'C1', ang: 90, az: 120, hint: [0, 1, 0] }, { id: 'r3', atom: 'Br', away: 'C1', ang: 90, az: 240, hint: [0, 1, 0] },
  ];
  const keyframes: Keyframe[] = [
    {
      title: '溴苯 + n-BuLi（THF，−78 °C）', pos: F[0], arrows: ['x1'], ep: 0,
      text: 'C–Li 键高度极化，n-BuLi 的碳带负电荷。锂–卤交换极快，在 −78 °C 下就能完成（比加成到 C–Br 上的取代快得多）。',
    },
    { title: '过渡态 TS1‡（丁基碳进攻溴）', ts: true, pos: F[1], bonds: { 'Cb1-Br': 0.5, 'Cb1-Li': 0.5 }, q: { Li: 'δ+', Br: 'δ−' }, arrows: ['x1'], orbs: ['ate'], ep: 0.25, text: '亲核的碳进攻 Br（亲卤进攻），沿 C–Br 键轴的反方向接近。' },
    {
      title: '“ate”络合物 [Ph–Br–Bu]⁻ Li⁺', pos: F[2], bonds: { 'Cb1-Br': 1, 'Cb1-Li': 0 }, q: { Br: '−', Li: '+' }, arrows: ['x2'], orbs: ['ate'], ep: 0.5,
      text: '溴变成十电子的高价“ate”中心（C–Br–C 接近直线），Li⁺ 桥连在旁边。低温下这类卤-ate 络合物已被光谱观察到。',
      orb: '丁基碳负离子的孤对电子（定性示意）进攻 C–Br σ* 在 Br 背面的一叶，形成三中心四电子的 C–Br–C 键。',
    },
    { title: '过渡态 TS2‡（Ph–Br 断裂）', ts: true, pos: F[3], bonds: { 'C1-Br': 0.5, 'C1-Li': 0.5 }, q: { Br: 'δ−', Li: 'δ+' }, arrows: ['x2'], ep: 0.75, text: '苯基带着 C–Br 键的电子对离开，交给 Li。' },
    {
      title: 'PhLi + n-BuBr', pos: F[4], bonds: { 'C1-Br': 0, 'C1-Li': 1 }, ep: 1,
      text: '平衡偏向更稳定的碳负离子（sp² 苯基负离子比 sp³ 丁基负离子稳定）。另一种观点（存在争议）：部分体系经单电子转移 / 自由基对进行。',
    },
  ];
  return {
    equation: 'PhBr + n-BuLi →（THF，−78 °C）PhLi + n-BuBr（锂–卤交换；聚集体未画出）',
    netCharge: 0, atoms, bonds, lps, keyframes,
    centers: { C: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'] },
    orbitals: [
      {
        id: 'ate',
        lobes: [
          { at: 'Cb1', toward: 'Br', len: 0.85, w: 0.5, ph: 1 },
          { at: 'Br', toward: 'Cb1', len: 0.75, w: 0.48, ph: 1 }, { at: 'Br', toward: 'C1', len: 0.5, w: 0.36, ph: -1 }, { at: 'C1', toward: 'Br', len: 0.55, w: 0.38, ph: 1 },
        ],
        nodes: [{ between: ['C1', 'Br'], f: 0.55, r: 0.45 }],
      },
    ],
    arrows: [
      { id: 'x1', from: { bond: B2('Cb1', 'Li') }, to: { bond: B2('Cb1', 'Br') }, bend: 0.45 },
      { id: 'x2', from: { bond: B2('C1', 'Br') }, to: { bond: B2('C1', 'Li') }, bend: 0.45 },
    ],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.6, type: 'R', label: 'PhBr + BuLi' },
        { id: 'TS1', x: 0.25, E: 0.68, type: 'TS', label: 'TS1‡' },
        { id: 'I1', x: 0.5, E: 0.5, type: 'I', label: 'ate 络合物' },
        { id: 'TS2', x: 0.75, E: 0.58, type: 'TS', label: 'TS2‡' },
        { id: 'P', x: 1, E: 0.36, type: 'P', label: 'PhLi + BuBr' },
      ],
    },
    view: { target: [0.3, -0.6, 0], dir: [0.2, 0.3, 0.93], dist: 20 },
  };
}

/* ---------------- addition to benzaldehyde ---------------- */
function addition(): Partial<ReactionBody> {
  const memo: Record<string, Vec3> = {};
  const T = [
    { lc: 2.05, cc: 3.6, lo: 3.4, co: 1.22, p: 0 },
    { lc: 2.06, cc: 3.3, lo: 2.5, co: 1.22, p: 0 },
    { lc: 2.08, cc: 3.0, lo: 1.95, co: 1.24, p: 0 },
    { lc: 2.35, cc: 2.2, lo: 1.86, co: 1.3, p: 0.5 },
    { lc: 3.2, cc: 1.52, lo: 1.82, co: 1.41, p: 1 },
  ];
  const F = T.map((t, s) => {
    const p: Pos = { Li: [0, 0, 0] };
    p.Oc = vfrom(p.Li, vnorm([0.25, 1, 0]), t.lo);
    p.Cc = vfrom(p.Oc, [1, -0.12, 0], t.co);
    const d = Math.hypot(...p.Cc);
    const x = (t.lc * t.lc - t.cc * t.cc + d * d) / (2 * d);
    const h = Math.sqrt(Math.max(t.lc * t.lc - x * x, 0));
    const ex = vnorm(p.Cc);
    const ey = vnorm(vcross(Z, ex));
    p.C1 = vadd(vmul(ex, x), vmul(ey, -h));
    /* aldehyde: H (+z) and Ph (−z) trigonal → tetrahedral */
    const uO = vnorm(vsub(p.Oc, p.Cc));
    const tri = [vnorm(vadd(vmul(uO, -0.5), vmul(Z, 0.866))), vnorm(vadd(vmul(uO, -0.5), vmul(Z, -0.866)))];
    let tet = fill2(p.Cc, p.Oc, p.C1);
    if (vdot(tet[0], Z) < vdot(tet[1], Z)) tet = [tet[1], tet[0]];
    p.Hc = vfrom(p.Cc, vnorm(vadd(vmul(tri[0], 1 - t.p), vmul(tet[0], t.p))), 1.1);
    p.Q1 = vfrom(p.Cc, vnorm(vadd(vmul(tri[1], 1 - t.p), vmul(tet[1], t.p))), 1.49);
    if (s === 0) for (const k of ['Oc', 'Cc', 'Hc', 'Q1']) p[k] = vadd(p[k], [0.3, 1.3, 0]);
    ring(p, 'Q', 'Hq', 'Q1', vnorm(vsub(p.Q1, p.Cc)), vsub(p.Hc, p.Cc));
    /* solvent on Li */
    p.Oe = vfrom(p.Li, vnorm([-0.7, -0.4, -0.6]), 1.95);
    const ue = vnorm(vsub(p.Oe, p.Li));
    const pe = vnorm(vcross(ue, Z));
    p.Ce1 = vfrom(p.Oe, vnorm(vadd(vmul(ue, 0.55), vmul(pe, 0.83))), 1.42);
    p.Ce2 = vfrom(p.Oe, vnorm(vadd(vmul(ue, 0.55), vmul(pe, -0.83))), 1.42);
    const u = vnorm(vadd(vmul(vnorm(vsub(p.C1, p.Li)), 1 - t.p), vmul(vnorm(vsub(p.C1, p.Cc)), t.p)));
    ring(p, 'C', 'H', 'C1', u, [0, 1, 0]);
    return addH(p, [['Oe', 'Ce1'], ['Oe', 'Ce2']], { Ce1: ['He1', 'He2', 'He3'], Ce2: ['He4', 'He5', 'He6'] }, memo);
  });
  const R1 = RING('C', 'H');
  const R2 = RING('Q', 'Hq');
  const atoms: AtomDef[] = [
    { id: 'Li', el: 'Li' }, { id: 'Oc', el: 'O' }, { id: 'Oe', el: 'O' }, ...['Cc', 'Ce1', 'Ce2'].map((id) => ({ id, el: 'C' })), { id: 'Hc', el: 'H' },
    ...R1.atoms, ...R2.atoms, ...['He1', 'He2', 'He3', 'He4', 'He5', 'He6'].map((id) => ({ id, el: 'H' })),
  ];
  const bonds: BondDef[] = [
    { a: 'Li', b: 'C1', o: 1 }, { a: 'Li', b: 'Oe', o: 1, dative: 'Oe' }, { a: 'Li', b: 'Oc', o: 0, dative: 'Oc' },
    { a: 'Cc', b: 'Oc', o: 2 }, { a: 'Cc', b: 'Hc', o: 1 }, { a: 'Cc', b: 'Q1', o: 1 }, { a: 'Cc', b: 'C1', o: 0 },
    { a: 'Oe', b: 'Ce1', o: 1 }, { a: 'Oe', b: 'Ce2', o: 1 }, ...hb('Ce1', ['He1', 'He2', 'He3']), ...hb('Ce2', ['He4', 'He5', 'He6']), ...R1.bonds, ...R2.bonds,
  ];
  const lps: LpDef[] = [
    { id: 'o1', atom: 'Oc', away: 'Cc', ang: 60, az: 0, ref: 'Li' }, { id: 'o2', atom: 'Oc', away: 'Cc', ang: 60, az: 180, ref: 'Li' }, { id: 'o3', atom: 'Oc', toward: 'Li', on: 0 },
    { id: 'e1', atom: 'Oe', away: 'Li', ang: 60, az: 90, ref: 'Ce1' },
  ];
  const keyframes: Keyframe[] = [
    { title: 'PhLi(OMe₂) + PhCHO', pos: F[0], arrows: ['k1'], ep: 0, text: '有机锂比格氏试剂更活泼（C–Li 键离子性更强），在 −78 °C 下即可与醛酮加成。' },
    { title: '过渡态 TS1‡（醛氧配位到 Li）', ts: true, pos: F[1], bonds: { 'Li-Oc': 0.5 }, lp: { o1: 0.5 }, arrows: ['k1'], ep: 0.25, text: 'Li⁺ 作为 Lewis 酸活化羰基。' },
    {
      title: '羰基–Li 配合物', pos: F[2], bonds: { 'Li-Oc': 1 }, lp: { o1: 0 }, arrows: ['a1', 'a2'], orbs: ['add'], ep: 0.5,
      text: '配位把苯基负离子和羰基碳拉近。',
      orb: 'C–Li σ 键（碳端系数大，定性示意）与配位后 C=O 的 π*（碳端）同相重叠。',
    },
    { title: '四中心过渡态（TS2‡）', ts: true, pos: F[3], bonds: { 'Li-C1': 0.5, 'Cc-C1': 0.5, 'Cc-Oc': 1.5 }, lp: { o3: 0.5 }, q: { Oc: 'δ−', Li: 'δ+' }, arrows: ['a1', 'a2'], orbs: ['add'], ep: 0.75, text: '苯基从 Li 迁移到羰基碳，O–Li 键加强。' },
    {
      title: '锂醇盐 Ph₂CHOLi', pos: F[4], bonds: { 'Li-C1': 0, 'Cc-C1': 1, 'Cc-Oc': 1, 'Li-Oc': 1 }, lp: { o3: 1 }, q: { Oc: '−', Li: '+' }, ep: 1,
      text: 'O–Li 键以离子性为主（O⁻ / Li⁺ 只用于记账）。酸化后得到二苯甲醇。对 α,β-不饱和酮，有机锂主要发生 1,2-加成（与 Gilman 试剂的 1,4-加成相反）。',
    },
  ];
  return {
    equation: 'PhLi + PhCHO →（THF，−78 °C）Ph₂CHOLi →（H₃O⁺）Ph₂CHOH（溶剂画成一个 Me₂O）',
    netCharge: 0, atoms, bonds, lps, keyframes,
    centers: { C: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'], Q: ['Q1', 'Q2', 'Q3', 'Q4', 'Q5', 'Q6'] },
    orbitals: [
      {
        id: 'add',
        lobes: [
          { between: ['Li', 'C1'], w: 0.42, ph: 1 }, { at: 'C1', toward: 'Cc', len: 0.8, w: 0.48, ph: 1 },
          { at: 'Cc', toward: 'C1', len: 0.85, w: 0.5, ph: 1 }, { at: 'Cc', away: 'C1', len: 0.6, w: 0.42, ph: -1 },
          { at: 'Oc', par: ['Cc', 'C1'], len: 0.5, w: 0.36, ph: -1 }, { at: 'Oc', par: ['C1', 'Cc'], len: 0.5, w: 0.36, ph: 1 },
        ],
        nodes: [{ between: ['Cc', 'Oc'], f: 0.45, r: 0.42 }],
      },
    ],
    arrows: [
      { id: 'k1', from: { lp: 'o1' }, to: { atom: 'Li' } },
      { id: 'a1', from: { bond: B2('Li', 'C1') }, to: { bond: B2('Cc', 'C1') }, bend: 0.45 },
      { id: 'a2', from: { bond: B2('Cc', 'Oc') }, to: { atom: 'Oc' }, bend: 0.45 },
    ],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.62, type: 'R', label: 'PhLi + PhCHO' },
        { id: 'TS1', x: 0.25, E: 0.64, type: 'TS', label: 'TS1‡' },
        { id: 'I1', x: 0.5, E: 0.52, type: 'I', label: '配合物' },
        { id: 'TS2', x: 0.75, E: 0.68, type: 'TS', label: 'TS2‡' },
        { id: 'P', x: 1, E: 0.08, type: 'P', label: '锂醇盐' },
      ],
    },
    view: { target: [0.8, 1.2, 0], dir: [0.25, 0.3, 0.92], dist: 19 },
  };
}

const EX = exchange();
const rx: Reaction = {
  id: 'organolithium',
  module: 'organometallic',
  ...(EX as ReactionBody),
  caveats: ['有机锂的聚集体（BuLi 在 THF 中为四聚体 / 二聚体）与溶剂化未完整画出。', '锂–卤交换按“ate”络合物路径画出；单电子转移路径存在争议。'],
  factors: [
    {
      id: 'stage', label: '阶段（Stage）', def: 0,
      options: [
        { label: '① 锂–卤交换', variant: '', text: '经“ate”络合物生成 PhLi。' },
        { label: '② 对苯甲醛加成', variant: 'add', text: '四中心加成，得到锂醇盐。' },
      ],
    },
    {
      id: 'x', label: '卤素（Halogen）', def: 1,
      options: [
        { label: 'I（最快）', dE: { TS1: -0.06, I1: -0.04 }, text: 'I 最容易形成高价 ate 中心，交换最快。' },
        { label: 'Br（本例）', text: '−78 °C 下几分钟完成。' },
        { label: 'Cl / F', dE: { TS1: 0.25 }, text: '几乎不发生交换；ArCl 与 BuLi 更可能发生邻位去质子化或生成苯炔。', jump: 'benzyne' },
      ],
    },
    {
      id: 'cmp', label: '与格氏试剂比较', def: 0,
      options: [
        { label: '有机锂', text: '更活泼、碱性更强；对烯酮以 1,2-加成为主。' },
        { label: '格氏试剂', text: '活性稍低；在 Mg 表面生成。', jump: 'grignard' },
        { label: 'Gilman 试剂（R₂CuLi）', text: '软的亲核试剂，对烯酮做 1,4-共轭加成。', jump: 'gilman' },
      ],
    },
  ],
  variantFactor: 'stage',
  variants: { add: addition() },
};
export default rx;
