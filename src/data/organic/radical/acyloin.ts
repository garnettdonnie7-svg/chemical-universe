import type { AtomDef, BondDef, Keyframe, LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, vadd, vcross, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, addH, relax } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Acyloin condensation of diethyl adipate with Na (toluene, reflux), intramolecular:
 *   2 Na → 2 e⁻ into the two ester C=O (two ketyl radical anions) → radical coupling C1–C6 (ring) →
 *   loss of 2 EtO⁻ → cyclohexane-1,2-dione → 2 more e⁻ (2 Na) → ene-1,2-diolate; H3O+ workup → 2-hydroxycyclohexanone.
 * Frames: R, TS1, I1 (bis-ketyl), TS2, I2 (cyclic dialkoxide), TS3, I3 (1,2-dione + 2 EtO⁻), TS4, P (enediolate).
 * Atom numbering: C1 and C6 are the ester carbons; ring C1–C2–C3–C4–C5–C6. Na atoms carry the electrons (e:1).
 */
function nerf(a: Vec3, b: Vec3, c: Vec3, len: number, ang: number, dih: number): Vec3 {
  const bc = vnorm(vsub(c, b));
  const n = vnorm(vcross(vsub(b, a), bc));
  const m = vcross(n, bc);
  const A = ang * D2R;
  const T = dih * D2R;
  return vadd(c, vadd(vmul(bc, -len * Math.cos(A)), vadd(vmul(m, len * Math.sin(A) * Math.cos(T)), vmul(n, len * Math.sin(A) * Math.sin(T)))));
}
/* per frame: C1···C6, C=O (O1/O6), C–OEt, sp2 at C1/C6 */
const T = [
  { cc: 3.3, co: 1.21, ce: 1.34, sp2: true },
  { cc: 3.3, co: 1.26, ce: 1.36, sp2: true },
  { cc: 3.2, co: 1.32, ce: 1.38, sp2: true },
  { cc: 2.3, co: 1.36, ce: 1.4, sp2: false },
  { cc: 1.58, co: 1.38, ce: 1.43, sp2: false },
  { cc: 1.55, co: 1.3, ce: 1.95, sp2: false },
  { cc: 1.54, co: 1.22, ce: 3.2, sp2: true },
  { cc: 1.45, co: 1.27, ce: 3.3, sp2: true },
  { cc: 1.37, co: 1.33, ce: 3.4, sp2: true },
];
function build(): Pos[] {
  const memo: Record<string, Vec3> = {};
  const seed: Pos = {};
  const ring = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'];
  const ang = [240, 180, 120, 60, 0, 300];
  ring.forEach((k, i) => (seed[k] = [1.53 * Math.cos(ang[i] * D2R), 1.33 + 1.53 * Math.sin(ang[i] * D2R), i === 2 || i === 3 ? 0.3 : 0]));
  /* ester groups below the ring: carbonyl O toward −z, OEt toward −y */
  seed.O1 = vadd(seed.C1, [-0.3, -0.4, -1.1]);
  seed.Oe1 = vadd(seed.C1, [-0.5, -1.1, 0.5]);
  seed.O6 = vadd(seed.C6, [0.3, -0.4, -1.1]);
  seed.Oe6 = vadd(seed.C6, [0.5, -1.1, 0.5]);
  let prev = seed;
  return T.map((t, s) => {
    const b: DistC[] = [['C1', 'C2', 1.52], ['C2', 'C3', 1.53], ['C3', 'C4', 1.53], ['C4', 'C5', 1.53], ['C5', 'C6', 1.52], ['C1', 'O1', t.co], ['C6', 'O6', t.co]];
    if (s <= 4) b.push(['C1', 'Oe1', t.ce], ['C6', 'Oe6', t.ce]);
    if (s >= 4) b.push(['C1', 'C6', t.cc]);
    const extra: DistC[] = s <= 3 ? [['C1', 'C6', t.cc]] : [];
    const angs: Record<string, number> = t.sp2 ? { C1: 120, C6: 120 } : {};
    const r = relax(prev, b, { extra, ang: angs, iters: 1500, ring: s >= 4 ? ring : [], noAngle: s >= 5 ? [] : [] });
    prev = r;
    const p: Pos = { ...r };
    /* ethoxide leaves along its C–O direction (frames ≥ 5) */
    if (s >= 5) {
      for (const k of ['1', '6']) {
        const u = vnorm(vadd(vnorm(vsub(prevE['Oe' + k], prevE['C' + k])), [k === '1' ? -0.6 : 0.6, -0.3, 0]));
        p['Oe' + k] = vfrom(p['C' + k], u, t.ce);
      }
    } else prevE = { ...p };
    for (const k of ['1', '6']) {
      p['Ce' + k] = nerf(p['C' + (k === '1' ? '2' : '5')], p['C' + k], p['Oe' + k], 1.45, 116, s >= 5 ? (k === '1' ? 180 : 160) : (k === '1' ? 120 : -120));
      p['Cf' + k] = nerf(p['C' + k], p['Oe' + k], p['Ce' + k], 1.52, 109.5, 180);
    }
    /* Na: Na1/Na2 donate first (below the carbonyl O), Na3/Na4 later (beside them) */
    for (const [k, sg] of [['1', -1], ['6', 1]] as [string, number][]) {
      const O = p['O' + k];
      p['Na' + (k === '1' ? '1' : '2')] = vfrom(O, [sg * 0.5, 0.3, -0.8], s === 0 ? 2.9 : s === 1 ? 2.6 : 2.35);
      p['Na' + (k === '1' ? '3' : '4')] = vadd(O, [sg * 3.2, s <= 6 ? 0.6 : 0.4, s <= 6 ? 0.2 : s === 7 ? 0.1 : 0]);
    }
    const heavy: [string, string][] = [['C1', 'C2'], ['C2', 'C3'], ['C3', 'C4'], ['C4', 'C5'], ['C5', 'C6'], ['Oe1', 'Ce1'], ['Ce1', 'Cf1'], ['Oe6', 'Ce6'], ['Ce6', 'Cf6']];
    const hs: Record<string, string[]> = {
      C2: ['H2a', 'H2b'], C3: ['H3a', 'H3b'], C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'],
      Ce1: ['He1a', 'He1b'], Cf1: ['Hf1a', 'Hf1b', 'Hf1c'], Ce6: ['He6a', 'He6b'], Cf6: ['Hf6a', 'Hf6b', 'Hf6c'],
    };
    return addH(p, heavy, hs, memo);
  });
}
let prevE: Pos = {};

const F = build();
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const atoms: AtomDef[] = [
  ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Ce1', 'Cf1', 'Ce6', 'Cf6'].map((id) => ({ id, el: 'C' })),
  ...['O1', 'Oe1', 'O6', 'Oe6'].map((id) => ({ id, el: 'O' })), ...['Na1', 'Na2', 'Na3', 'Na4'].map((id) => ({ id, el: 'Na' })),
  ...['H2a', 'H2b', 'H3a', 'H3b', 'H4a', 'H4b', 'H5a', 'H5b', 'He1a', 'He1b', 'Hf1a', 'Hf1b', 'Hf1c', 'He6a', 'He6b', 'Hf6a', 'Hf6b', 'Hf6c'].map((id) => ({ id, el: 'H' })),
];
const bonds: BondDef[] = [
  { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C1', b: 'C6', o: 0 },
  { a: 'C1', b: 'O1', o: 2 }, { a: 'C6', b: 'O6', o: 2 }, { a: 'C1', b: 'Oe1', o: 1 }, { a: 'C6', b: 'Oe6', o: 1 },
  { a: 'Oe1', b: 'Ce1', o: 1 }, { a: 'Ce1', b: 'Cf1', o: 1 }, { a: 'Oe6', b: 'Ce6', o: 1 }, { a: 'Ce6', b: 'Cf6', o: 1 },
  ...hb('C2', ['H2a', 'H2b']), ...hb('C3', ['H3a', 'H3b']), ...hb('C4', ['H4a', 'H4b']), ...hb('C5', ['H5a', 'H5b']),
  ...hb('Ce1', ['He1a', 'He1b']), ...hb('Cf1', ['Hf1a', 'Hf1b', 'Hf1c']), ...hb('Ce6', ['He6a', 'He6b']), ...hb('Cf6', ['Hf6a', 'Hf6b', 'Hf6c']),
];
const lps: LpDef[] = [
  ...['1', '6'].flatMap((k) => [
    { id: 'o1' + k, atom: 'O' + k, away: 'C' + k, ang: 60, az: 0, ref: 'Oe' + k }, { id: 'o2' + k, atom: 'O' + k, away: 'C' + k, ang: 60, az: 180, ref: 'Oe' + k },
    { id: 'o3' + k, atom: 'O' + k, away: 'C' + k, ang: 90, az: 90, ref: 'Oe' + k, on: 0 },
    { id: 'e1' + k, atom: 'Oe' + k, tet: ['C' + k, 'Ce' + k], k: 0 }, { id: 'e2' + k, atom: 'Oe' + k, tet: ['C' + k, 'Ce' + k], k: 1 },
    { id: 'e3' + k, atom: 'Oe' + k, toward: 'C' + k, on: 0 },
    { id: 'r' + k, atom: 'C' + k, e: 1, toward: 'C' + (k === '1' ? '6' : '1'), on: 0 },
  ] as LpDef[]),
  ...[1, 2, 3, 4].map((i) => ({ id: 'na' + i, atom: 'Na' + i, e: 1, toward: i % 2 ? 'O1' : 'O6' }) as LpDef),
];
const B2 = (a: string, b: string) => [a, b] as [string, string];
const NA4 = ['Na1', 'Na2', 'Na3', 'Na4'];
const keyframes: Keyframe[] = [
  {
    title: '己二酸二乙酯 + 4 Na', pos: F[0], radicals: NA4, arrows: ['n1', 'n2'], ep: 0,
    text: '在回流的甲苯中用金属钠（非质子溶剂，否则酯会被还原成醇）。两个酯羰基各从 Na 得到一个电子。',
  },
  { title: '过渡态 TS1‡（单电子转移 ×2）', ts: true, pos: F[1], bonds: { 'C1-O1': 1.5, 'C6-O6': 1.5 }, lp: { na1: 0.5, na2: 0.5, o31: 0.5, o36: 0.5, r1: 0.5, r6: 0.5 }, q: { Na1: 'δ+', Na2: 'δ+', O1: 'δ−', O6: 'δ−' }, radicals: ['Na3', 'Na4'], arrows: ['n1', 'n2'], ep: 1 / 8, text: '电子进入酯 C=O 的 π*。' },
  {
    title: '双羰自由基负离子', pos: F[2], bonds: { 'C1-O1': 1, 'C6-O6': 1 }, lp: { na1: 0, na2: 0, o31: 1, o36: 1, r1: 1, r6: 1 }, q: { Na1: '+', Na2: '+', O1: '−', O6: '−' },
    radicals: ['C1', 'C6', 'Na3', 'Na4'], exceptions: { C1: 'radical', C6: 'radical' }, arrows: ['c1', 'c2'], orbs: ['couple'], ep: 2 / 8,
    text: '两个羰自由基负离子处于同一分子的两端，相遇偶联成六元环（分子内反应，中、大环也能形成）。',
    orb: '两个碳上的单电子轨道相互重叠（定性示意），配对成新的 C–C σ 键。',
  },
  { title: '过渡态 TS2‡（自由基偶联成环）', ts: true, pos: F[3], bonds: { 'C1-C6': 0.5 }, lp: { r1: 0.5, r6: 0.5 }, q: { Na1: '+', Na2: '+', O1: '−', O6: '−' }, radicals: ['Na3', 'Na4'], arrows: ['c1', 'c2'], orbs: ['couple'], ep: 3 / 8, text: '自由基偶联几乎没有能垒。' },
  {
    title: '环状二烷氧负离子', pos: F[4], bonds: { 'C1-C6': 1 }, lp: { r1: 0, r6: 0 }, lpSpec: { o11: { away: 'C1', ang: 70.5, az: 0, ref: 'C6' }, o21: { away: 'C1', ang: 70.5, az: 120, ref: 'C6' }, o31: { away: 'C1', ang: 70.5, az: 240, ref: 'C6' }, o16: { away: 'C6', ang: 70.5, az: 0, ref: 'C1' }, o26: { away: 'C6', ang: 70.5, az: 120, ref: 'C1' }, o36: { away: 'C6', ang: 70.5, az: 240, ref: 'C1' } },
    q: { Na1: '+', Na2: '+', O1: '−', O6: '−' }, radicals: ['Na3', 'Na4'], arrows: ['x1', 'x2', 'x3', 'x4'], ep: 4 / 8,
    text: '每个碳上都连着 O⁻ 和离去基团 OEt（像四面体中间体）。',
  },
  { title: '过渡态 TS3‡（失去 2 EtO⁻）', ts: true, pos: F[5], bonds: { 'C1-Oe1': 0.5, 'C6-Oe6': 0.5, 'C1-O1': 1.5, 'C6-O6': 1.5 }, lp: { o31: 0.5, o36: 0.5, e31: 0.5, e36: 0.5 }, q: { Na1: '+', Na2: '+', O1: 'δ−', O6: 'δ−', Oe1: 'δ−', Oe6: 'δ−' }, radicals: ['Na3', 'Na4'], arrows: ['x1', 'x2', 'x3', 'x4'], ep: 5 / 8, text: 'O⁻ 推电子重新形成 C=O，EtO⁻ 离去。' },
  {
    title: '环己-1,2-二酮 + 2 EtO⁻（存在争议）', pos: F[6], bonds: { 'C1-Oe1': 0, 'C6-Oe6': 0, 'C1-O1': 2, 'C6-O6': 2 }, lp: { o31: 0, o36: 0, e31: 1, e36: 1 },
    lpSpec: { o11: { away: 'C1', ang: 60, az: 0, ref: 'C6' }, o21: { away: 'C1', ang: 60, az: 180, ref: 'C6' }, o16: { away: 'C6', ang: 60, az: 0, ref: 'C1' }, o26: { away: 'C6', ang: 60, az: 180, ref: 'C1' }, e11: { away: 'Ce1', ang: 70.5, az: 120, ref: 'C1' }, e21: { away: 'Ce1', ang: 70.5, az: 240, ref: 'C1' }, e31: { away: 'Ce1', ang: 70.5, az: 0, ref: 'C1' }, e16: { away: 'Ce6', ang: 70.5, az: 120, ref: 'C6' }, e26: { away: 'Ce6', ang: 70.5, az: 240, ref: 'C6' }, e36: { away: 'Ce6', ang: 70.5, az: 0, ref: 'C6' } },
    q: { Na1: '+', Na2: '+', Oe1: '−', Oe6: '−' }, radicals: ['Na3', 'Na4'], arrows: ['n3', 'n4', 'd1', 'd2'], ep: 6 / 8,
    text: '1,2-二酮比酯更容易被还原，立即再从 Na 得到两个电子。另一种观点（存在争议）：不经游离的二酮，而由二烷氧负离子直接转化。',
  },
  { title: '过渡态 TS4‡（再得两个电子）', ts: true, pos: F[7], bonds: { 'C1-C6': 1.5, 'C1-O1': 1.5, 'C6-O6': 1.5 }, lp: { na3: 0.5, na4: 0.5, o31: 0.5, o36: 0.5 }, q: { Na1: '+', Na2: '+', Na3: 'δ+', Na4: 'δ+', Oe1: '−', Oe6: '−', O1: 'δ−', O6: 'δ−' }, radicals: [], arrows: ['n3', 'n4', 'd1', 'd2'], ep: 7 / 8, text: '两个电子进入二酮的 π* 体系。' },
  {
    title: '烯二醇二负离子（Na 盐）+ 2 EtONa', pos: F[8], bonds: { 'C1-C6': 2, 'C1-O1': 1, 'C6-O6': 1 }, lp: { na3: 0, na4: 0, o31: 1, o36: 1 },
    q: { Na1: '+', Na2: '+', Na3: '+', Na4: '+', Oe1: '−', Oe6: '−', O1: '−', O6: '−' }, ep: 1,
    text: '酸化后烯二醇互变异构为 α-羟基酮（偶姻）：2-羟基环己酮。Rühlmann 改进：加入 Me₃SiCl 把烯二醇盐捕获成双硅基醚（同时除去 EtO⁻，避免 Claisen / Dieckmann 副反应），产率大大提高。',
  },
];
const rx: Reaction = {
  id: 'acyloin',
  module: 'radical',
  equation: '己二酸二乙酯 + 4 Na（甲苯，回流）→ 烯二醇二钠 + 2 EtONa →（H₃O⁺）2-羟基环己酮',
  netCharge: 0,
  atoms, bonds, lps, keyframes,
  view: { target: [0, 0.6, -0.4], dir: [0.2, 0.4, 0.9], dist: 20 },
  orbitals: [
    {
      id: 'couple',
      lobes: [
        { at: 'C1', toward: 'C6', len: 0.9, w: 0.52, ph: 1 }, { at: 'C1', away: 'C6', len: 0.6, w: 0.42, ph: -1 },
        { at: 'C6', toward: 'C1', len: 0.9, w: 0.52, ph: 1 }, { at: 'C6', away: 'C1', len: 0.6, w: 0.42, ph: -1 },
      ],
    },
  ],
  arrows: [
    { id: 'n1', half: true, from: { lp: 'na1' }, to: { bond: B2('C1', 'O1') }, bend: 0.4 },
    { id: 'n2', half: true, from: { lp: 'na2' }, to: { bond: B2('C6', 'O6') }, bend: -0.4 },
    { id: 'c1', half: true, from: { lp: 'r1' }, to: { bond: B2('C1', 'C6') }, bend: 0.5 },
    { id: 'c2', half: true, from: { lp: 'r6' }, to: { bond: B2('C1', 'C6') }, bend: -0.5 },
    { id: 'x1', from: { lp: 'o31' }, to: { bond: B2('C1', 'O1') } },
    { id: 'x2', from: { bond: B2('C1', 'Oe1') }, to: { atom: 'Oe1' }, bend: 0.45 },
    { id: 'x3', from: { lp: 'o36' }, to: { bond: B2('C6', 'O6') } },
    { id: 'x4', from: { bond: B2('C6', 'Oe6') }, to: { atom: 'Oe6' }, bend: 0.45 },
    { id: 'n3', half: true, from: { lp: 'na3' }, to: { bond: B2('C1', 'C6') }, bend: 0.4 },
    { id: 'n4', half: true, from: { lp: 'na4' }, to: { bond: B2('C1', 'C6') }, bend: -0.4 },
    { id: 'd1', half: true, from: { bond: B2('C1', 'O1') }, to: { atom: 'O1' }, bend: 0.5 },
    { id: 'd2', half: true, from: { bond: B2('C6', 'O6') }, to: { atom: 'O6' }, bend: -0.5 },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.62, type: 'R', label: '二酯 + 4 Na' },
      { id: 'TS1', x: 1 / 8, E: 0.74, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 2 / 8, E: 0.6, type: 'I', label: '双羰自由基' },
      { id: 'TS2', x: 3 / 8, E: 0.62, type: 'TS', label: 'TS2‡（偶联）' },
      { id: 'I2', x: 4 / 8, E: 0.4, type: 'I', label: '二烷氧负离子' },
      { id: 'TS3', x: 5 / 8, E: 0.5, type: 'TS', label: 'TS3‡' },
      { id: 'I3', x: 6 / 8, E: 0.36, type: 'I', label: '1,2-二酮' },
      { id: 'TS4', x: 7 / 8, E: 0.42, type: 'TS', label: 'TS4‡' },
      { id: 'P', x: 1, E: 0.08, type: 'P', label: '烯二醇盐' },
    ],
  },
  caveats: ['两个酯基画成同时得到电子、同时失去 EtO⁻；Na 原子位置只示意电子来源。', '是否经过游离的 1,2-二酮存在争议；能量高低为定性示意。'],
  factors: [
    {
      id: 'tms', label: 'Rühlmann 改进（Me₃SiCl）', def: 0,
      options: [
        { label: '不加 Me₃SiCl', text: '生成的 EtO⁻ 会引起 Dieckmann / Claisen 缩合等副反应。', jump: 'dieckmann' },
        { label: '加 Me₃SiCl', dE: { P: -0.06 }, text: 'Me₃SiCl 捕获 EtO⁻ 和烯二醇盐，得到 1,2-双(三甲基硅氧基)环己烯，水解后得偶姻，产率高。' },
      ],
    },
    {
      id: 'ring', label: '环的大小', def: 0,
      options: [
        { label: '六元环（本例）', text: '常见环都能形成。' },
        { label: '中环、大环（10–20 元）', text: '偶姻缩合是合成中、大环的好方法：两个酯基在钠表面上相遇，不需要高度稀释。' },
      ],
    },
    {
      id: 'solv', label: '溶剂', def: 0,
      options: [
        { label: '非质子（甲苯、二甲苯）', text: '偶联。' },
        { label: '质子溶剂（EtOH）', dE: { TS2: 0.1 }, text: 'Bouveault–Blanc 还原：羰自由基被质子化并进一步还原，酯被还原成醇。' },
      ],
    },
  ],
};
export default rx;
