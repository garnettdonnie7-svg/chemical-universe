import type { AtomDef, BondDef, Keyframe, LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, vadd, vcross, vdot, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Autoxidation of cumene, chain propagation:
 *   PhC•Me2 + •O–O• (triplet O2) → PhCMe2–O–O• (peroxyl radical)
 *   PhCMe2–O–O• + H–CMe2Ph → PhCMe2–O–O–H + •CMe2Ph (chain carrier regenerated)
 * Frames: R, TS1, I1, TS2, P. Cumyl A: Ca at the origin, planar radical in the xz plane, O2 comes from +y.
 * Cumene B waits beyond Ob; its tertiary C–H points at Ob.
 */
function nerf(a: Vec3, b: Vec3, c: Vec3, len: number, ang: number, dih: number): Vec3 {
  const bc = vnorm(vsub(c, b));
  const n = vnorm(vcross(vsub(b, a), bc));
  const m = vcross(n, bc);
  const A = ang * D2R;
  const T = dih * D2R;
  return vadd(c, vadd(vmul(bc, -len * Math.cos(A)), vadd(vmul(m, len * Math.sin(A) * Math.cos(T)), vmul(n, len * Math.sin(A) * Math.sin(T)))));
}
/* three substituents of X at angle th from axis u, azimuths roll + 120k (basis from hint) */
const umb = (X: Vec3, u: Vec3, th: number, d: number[], ids: string[], hint: Vec3): Pos => {
  const [, e1, e2] = basis(u, hint);
  const o: Pos = {};
  ids.forEach((id, k) => {
    const ph = 120 * k * D2R;
    o[id] = vfrom(X, vadd(vmul(u, Math.cos(th * D2R)), vadd(vmul(e1, Math.sin(th * D2R) * Math.cos(ph)), vmul(e2, Math.sin(th * D2R) * Math.sin(ph)))), d[k]);
  });
  return o;
};
const phenyl = (o: Pos, c1: string, at: string, pre: string, hpre: string, inPlane: Vec3) => {
  const u = vnorm(vsub(o[c1], o[at]));
  const v = vnorm(vsub(inPlane, vmul(u, vdot(inPlane, u))));
  const c = vfrom(o[c1], u, 1.39);
  for (let j = 1; j <= 6; j++) {
    const a = (j - 1) * 60 * D2R;
    o[pre + j] = vadd(c, vadd(vmul(u, -1.39 * Math.cos(a)), vmul(v, 1.39 * Math.sin(a))));
    if (j > 1) o[hpre + j] = vfrom(o[pre + j], vsub(o[pre + j], c), 1.08);
  }
};
const Y: Vec3 = [0, 1, 0];
/* per frame: Ca–Oa, O–O, angle of A's substituents from +y (90 planar → 109.5), Ob–Hb, Hb–Cb, B's angle from the Cb→Hb axis */
const T = [
  { cao: 3.3, oo: 1.21, thA: 90, obh: 2.6, hcb: 1.09, thB: 109.5 },
  { cao: 2.3, oo: 1.25, thA: 97, obh: 2.6, hcb: 1.09, thB: 109.5 },
  { cao: 1.47, oo: 1.32, thA: 109.5, obh: 2.5, hcb: 1.09, thB: 109.5 },
  { cao: 1.47, oo: 1.4, thA: 109.5, obh: 1.25, hcb: 1.36, thB: 100 },
  { cao: 1.47, oo: 1.46, thA: 109.5, obh: 0.97, hcb: 2.3, thB: 90 },
];
function build(): Pos[] {
  const memo: Record<string, Vec3> = {};
  /* reference I1 geometry fixes where cumene B waits */
  const ref: Pos = { Ca: [0, 0, 0] };
  Object.assign(ref, umb(ref.Ca, Y, 109.5, [1.51, 1.53, 1.53], ['Cpa1', 'Ma1', 'Ma2'], [1, 0, 0]));
  ref.Oa = vfrom(ref.Ca, Y, 1.47);
  ref.Ob = nerf(ref.Cpa1, ref.Ca, ref.Oa, 1.32, 110, 180);
  const dH = vnorm(vsub(nerf(ref.Ca, ref.Oa, ref.Ob, 1, 105, 90), ref.Ob));
  return T.map((t, s) => {
    const p: Pos = { Ca: [0, 0, 0] };
    Object.assign(p, umb(p.Ca, Y, t.thA, [1.5, 1.52, 1.52], ['Cpa1', 'Ma1', 'Ma2'], [1, 0, 0]));
    p.Oa = vfrom(p.Ca, Y, t.cao);
    p.Ob = s === 0 ? vfrom(p.Oa, vnorm(vsub(ref.Ob, ref.Oa)), t.oo) : nerf(p.Cpa1, p.Ca, p.Oa, t.oo, s === 1 ? 115 : 110, 180);
    /* cumene B: Hb on the Ob → B line; B moves off after the abstraction */
    const ObRef = s <= 2 ? ref.Ob : p.Ob;
    p.Hb = vfrom(ObRef, dH, t.obh);
    p.Cb = vfrom(p.Hb, dH, t.hcb);
    if (s === 4) p.Cb = vfrom(p.Ob, dH, 3.4);
    Object.assign(p, umb(p.Cb, vmul(dH, -1), t.thB, [1.5, 1.52, 1.52], ['Cpb1', 'Mb1', 'Mb2'], [0, 0, 1]));
    phenyl(p, 'Cpa1', 'Ca', 'Cpa', 'Hpa', [0, 0, 1]);
    phenyl(p, 'Cpb1', 'Cb', 'Cpb', 'Hpb', vsub(p.Mb1, p.Cb));
    return addH(p, [['Ca', 'Ma1'], ['Ca', 'Ma2'], ['Cb', 'Mb1'], ['Cb', 'Mb2']], { Ma1: ['Ha1', 'Ha2', 'Ha3'], Ma2: ['Ha4', 'Ha5', 'Ha6'], Mb1: ['Hb1', 'Hb2', 'Hb3'], Mb2: ['Hb4', 'Hb5', 'Hb6'] }, memo);
  });
}

const F = build();
const PH = (pre: string, hpre: string): BondDef[] => [
  { a: pre + 1, b: pre + 2, o: 2, ref: '@' + pre }, { a: pre + 2, b: pre + 3, o: 1 }, { a: pre + 3, b: pre + 4, o: 2, ref: '@' + pre }, { a: pre + 4, b: pre + 5, o: 1 }, { a: pre + 5, b: pre + 6, o: 2, ref: '@' + pre }, { a: pre + 6, b: pre + 1, o: 1 },
  ...[2, 3, 4, 5, 6].map((j) => ({ a: pre + j, b: hpre + j, o: 1 })),
];
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const atoms: AtomDef[] = [
  ...['Ca', 'Ma1', 'Ma2', 'Cb', 'Mb1', 'Mb2'].map((id) => ({ id, el: 'C' })), { id: 'Oa', el: 'O' }, { id: 'Ob', el: 'O' },
  ...[1, 2, 3, 4, 5, 6].flatMap((j) => [{ id: 'Cpa' + j, el: 'C' }, { id: 'Cpb' + j, el: 'C' }]),
  ...['Hb', 'Ha1', 'Ha2', 'Ha3', 'Ha4', 'Ha5', 'Ha6', 'Hb1', 'Hb2', 'Hb3', 'Hb4', 'Hb5', 'Hb6', ...[2, 3, 4, 5, 6].flatMap((j) => ['Hpa' + j, 'Hpb' + j])].map((id) => ({ id, el: 'H' })),
];
const bonds: BondDef[] = [
  { a: 'Ca', b: 'Cpa1', o: 1 }, { a: 'Ca', b: 'Ma1', o: 1 }, { a: 'Ca', b: 'Ma2', o: 1 }, ...hb('Ma1', ['Ha1', 'Ha2', 'Ha3']), ...hb('Ma2', ['Ha4', 'Ha5', 'Ha6']),
  { a: 'Cb', b: 'Cpb1', o: 1 }, { a: 'Cb', b: 'Mb1', o: 1 }, { a: 'Cb', b: 'Mb2', o: 1 }, ...hb('Mb1', ['Hb1', 'Hb2', 'Hb3']), ...hb('Mb2', ['Hb4', 'Hb5', 'Hb6']),
  { a: 'Cb', b: 'Hb', o: 1 }, { a: 'Ob', b: 'Hb', o: 0 }, { a: 'Oa', b: 'Ob', o: 1 }, { a: 'Ca', b: 'Oa', o: 0 },
  ...PH('Cpa', 'Hpa'), ...PH('Cpb', 'Hpb'),
];
const lps: LpDef[] = [
  { id: 'a1', atom: 'Oa', away: 'Ob', ang: 70.5, az: 120, ref: 'Ca' }, { id: 'a2', atom: 'Oa', away: 'Ob', ang: 70.5, az: 240, ref: 'Ca' },
  { id: 'ar', atom: 'Oa', e: 1, toward: 'Ca' },
  { id: 'b1', atom: 'Ob', away: 'Oa', ang: 70.5, az: 120, ref: 'Hb' }, { id: 'b2', atom: 'Ob', away: 'Oa', ang: 70.5, az: 240, ref: 'Hb' },
  { id: 'br', atom: 'Ob', e: 1, toward: 'Hb' },
  { id: 'car', atom: 'Ca', e: 1, toward: 'Oa' },
  { id: 'cbr', atom: 'Cb', e: 1, toward: 'Hb', on: 0 },
];
const B2 = (a: string, b: string) => [a, b] as [string, string];
const keyframes: Keyframe[] = [
  {
    title: '枯基自由基 + O₂（三线态）', pos: F[0], radicals: ['Ca', 'Oa', 'Ob'], exceptions: { Ca: 'radical', Oa: 'radical', Ob: 'radical' }, arrows: ['f1', 'f2'], orbs: ['o2'], ep: 0,
    text: '链引发（少量引发剂或光）产生枯基自由基（叔、苄位，很稳定）。基态 O₂ 是三线态双自由基（•O–O•），与碳自由基结合几乎没有能垒，速率接近扩散控制。',
    orb: '碳自由基的 SOMO 与 O₂ 的半充满 π* 轨道（定性示意）配对成 C–O 键。',
  },
  { title: '过渡态 TS1‡（C–O 键形成）', ts: true, pos: F[1], bonds: { 'Ca-Oa': 0.5 }, lp: { car: 0.5, ar: 0.5 }, radicals: ['Ob'], exceptions: { Ob: 'radical' }, arrows: ['f1', 'f2'], orbs: ['o2'], ep: 0.25, text: '两个单电子配对。' },
  {
    title: '过氧自由基 ROO•', pos: F[2], bonds: { 'Ca-Oa': 1 }, lp: { car: 0, ar: 0 }, lpSpec: { a1: { tet: ['Ca', 'Ob'], k: 0 }, a2: { tet: ['Ca', 'Ob'], k: 1 } }, radicals: ['Ob'], exceptions: { Ob: 'radical' }, arrows: ['h1', 'h2', 'h3'], orbs: ['hat'], ep: 0.5,
    text: '过氧自由基比烷基自由基稳定得多、活性低，只能夺取较弱的 C–H（叔、苄位、烯丙位）。',
    orb: 'ROO• 的 SOMO 与另一分子枯烯 C–H 的 σ*（H 端）作用（定性示意），夺取 H 原子。',
  },
  { title: '过渡态 TS2‡（夺取 H 原子，决速步）', ts: true, pos: F[3], bonds: { 'Ob-Hb': 0.5, 'Cb-Hb': 0.5 }, lp: { br: 0.5, cbr: 0.5 }, radicals: [], arrows: ['h1', 'h2', 'h3'], orbs: ['hat'], ep: 0.75, text: 'O–O–H 的 O–H 键（约 88 kcal/mol，示意）只比苄位叔 C–H 略强，这一步较慢，是链传递的决速步。' },
  {
    title: '枯基过氧化氢 + 新的枯基自由基', pos: F[4], bonds: { 'Ob-Hb': 1, 'Cb-Hb': 0 }, lp: { br: 0, cbr: 1 }, lpSpec: { b1: { tet: ['Oa', 'Hb'], k: 0 }, b2: { tet: ['Oa', 'Hb'], k: 1 } }, radicals: ['Cb'], exceptions: { Cb: 'radical' }, ep: 1,
    text: '新的枯基自由基继续与 O₂ 反应（链传递）。枯基过氧化氢在酸中发生 Hock 重排，生成苯酚与丙酮（异丙苯法）。',
  },
];
const rx: Reaction = {
  id: 'autoxidation',
  module: 'radical',
  equation: 'PhCH(CH₃)₂ + O₂ →（引发剂，加热）PhC(CH₃)₂OOH（枯基过氧化氢；图中只画链传递）',
  netCharge: 0,
  atoms, bonds, lps, keyframes,
  centers: { Cpa: ['Cpa1', 'Cpa2', 'Cpa3', 'Cpa4', 'Cpa5', 'Cpa6'], Cpb: ['Cpb1', 'Cpb2', 'Cpb3', 'Cpb4', 'Cpb5', 'Cpb6'] },
  view: { target: [-1.1, 1.4, 0.8], dir: [0.82, 0.45, 0.35], dist: 22 },
  orbitals: [
    {
      id: 'o2',
      lobes: [
        { at: 'Ca', toward: 'Oa', len: 0.9, w: 0.52, ph: 1 }, { at: 'Ca', away: 'Oa', len: 0.7, w: 0.46, ph: -1 },
        { at: 'Oa', toward: 'Ca', len: 0.6, w: 0.42, ph: 1 }, { at: 'Ob', par: ['Ca', 'Oa'], len: 0.55, w: 0.38, ph: -1 },
      ],
    },
    {
      id: 'hat',
      lobes: [
        { at: 'Ob', toward: 'Hb', len: 0.8, w: 0.48, ph: 1 }, { at: 'Ob', away: 'Hb', len: 0.5, w: 0.36, ph: -1 },
        { at: 'Hb', toward: 'Ob', len: 0.45, w: 0.32, ph: 1 }, { at: 'Cb', toward: 'Hb', len: 0.55, w: 0.38, ph: -1 },
      ],
    },
  ],
  arrows: [
    { id: 'f1', half: true, from: { lp: 'car' }, to: { bond: B2('Ca', 'Oa') }, bend: 0.4 },
    { id: 'f2', half: true, from: { lp: 'ar' }, to: { bond: B2('Ca', 'Oa') }, bend: -0.4 },
    { id: 'h1', half: true, from: { lp: 'br' }, to: { bond: B2('Ob', 'Hb') }, bend: 0.4 },
    { id: 'h2', half: true, from: { bond: B2('Cb', 'Hb') }, to: { bond: B2('Ob', 'Hb') }, bend: 0.5 },
    { id: 'h3', half: true, from: { bond: B2('Cb', 'Hb') }, to: { atom: 'Cb' }, bend: 0.6 },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.6, type: 'R', label: 'R• + O₂' },
      { id: 'TS1', x: 0.25, E: 0.62, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.5, E: 0.3, type: 'I', label: 'ROO•' },
      { id: 'TS2', x: 0.75, E: 0.5, type: 'TS', label: 'TS2‡（夺 H）' },
      { id: 'P', x: 1, E: 0.26, type: 'P', label: 'ROOH + R•' },
    ],
  },
  caveats: ['只画链传递两步；引发（引发剂分解）与链终止（两个自由基结合）在说明中描述。', '键能数值为示意。'],
  factors: [
    {
      id: 'ch', label: 'C–H 键的类型', def: 0,
      options: [
        { label: '叔、苄位 C–H（枯烯，本例）', text: '生成的自由基稳定，C–H 弱，自动氧化容易发生。' },
        { label: '伯 C–H（如乙烷）', dE: { TS2: 0.18, P: 0.16 }, text: 'C–H 强，ROO• 无法有效夺取，链传递停止。' },
        { label: '烯丙位 C–H（油脂中的亚油酸）', dE: { TS2: -0.04 }, text: '双烯丙位 C–H 很弱：油脂酸败、干性油固化都是自动氧化。' },
      ],
    },
    {
      id: 'inh', label: '抑制剂（Inhibitor）', def: 0,
      options: [
        { label: '无', text: '链反应持续进行。' },
        { label: 'BHT / 维生素 E（酚类）', dE: { TS2: 0.1 }, text: '酚的 O–H 比底物的 C–H 更容易被 ROO• 夺取，生成稳定、不再传递链的酚氧自由基——抗氧化剂的原理。' },
      ],
    },
    {
      id: 'next', label: '后续：Hock 重排', def: 0,
      options: [
        { label: '分离过氧化氢', text: '枯基过氧化氢。' },
        { label: 'H₃O⁺ → 苯酚 + 丙酮', text: '苯基迁移到缺电子氧上（异丙苯法生产苯酚）。', jump: 'hock' },
      ],
    },
  ],
};
export default rx;
