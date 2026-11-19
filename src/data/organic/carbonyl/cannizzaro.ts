import type { AtomDef, BondDef, Keyframe, LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Cannizzaro reaction: 2 PhCHO + HO⁻ → PhCO2⁻ + PhCH2OH (Na⁺ omitted).
 * Frames: R, TS1 (HO⁻ adds to aldehyde A), I1 (tetrahedral alkoxide), TS2 (hydride transfer Ha: Ca → Cb of aldehyde B),
 * I2 (PhCOOH + PhCH2O⁻), TS3 (proton transfer Hw: Ow → Ob), P (PhCO2⁻ + PhCH2OH).
 * A's carbonyl plane is the yz plane; HO⁻ comes from +x; Ha points along −z toward B, which sits on that side of A.
 */
const dirYZ = (deg: number, tilt: number): Vec3 => [-Math.sin(tilt * D2R), Math.cos(tilt * D2R) * Math.sin(deg * D2R), Math.cos(tilt * D2R) * Math.cos(deg * D2R)];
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

function build(): Pos[] {
  /* per frame: tilt of A's substituents away from +x (0 = sp2, 19.5 = sp3), C–O lengths, Ca–Ow, Ca–Ha, Ca···Cb, B tilt */
  const T = [
    { tA: 0, oa: 1.22, ow: 3.0, ha: 1.1, cb: 3.7, tB: 0, ob: 1.22, hcb: 0 },
    { tA: 10, oa: 1.28, ow: 1.95, ha: 1.1, cb: 3.7, tB: 0, ob: 1.22, hcb: 0 },
    { tA: 19.5, oa: 1.36, ow: 1.45, ha: 1.12, cb: 3.4, tB: 0, ob: 1.22, hcb: 0 },
    { tA: 8, oa: 1.29, ow: 1.4, ha: 1.36, cb: 2.72, tB: 10, ob: 1.29, hcb: 1.36 },
    { tA: 0, oa: 1.22, ow: 1.35, ha: 2.3, cb: 3.4, tB: 19.5, ob: 1.42, hcb: 1.1 },
    { tA: 0, oa: 1.24, ow: 1.3, ha: 2.3, cb: 3.4, tB: 19.5, ob: 1.42, hcb: 1.1 },
    { tA: 0, oa: 1.26, ow: 1.27, ha: 2.3, cb: 3.4, tB: 19.5, ob: 1.43, hcb: 1.1 },
  ];
  const memo: Record<string, Vec3> = {};
  return T.map((t, s) => {
    const p: Pos = { Ca: [0, 0, 0] };
    /* A: Ha at −y, Oa and Ph in the upper half of the yz plane; all tilt toward −x as Ca pyramidalises */
    const dH = dirYZ(180, t.tA);
    p.Oa = vfrom(p.Ca, dirYZ(60, t.tA), t.oa);
    p.Cpa1 = vfrom(p.Ca, dirYZ(-60, t.tA), 1.48);
    p.Ow = vfrom(p.Ca, [1, 0, 0], t.ow);
    /* B below A along the Ha direction of the tetrahedral intermediate */
    const uh = vnorm(dirYZ(180, 19.5));
    if (s >= 3) {
      /* from TS2 on, A flattens as an umbrella about the C–H axis (tetrahedral → planar carboxylic acid ⟂ uh) */
      const v = vmul(uh, -1);
      const th = (s === 3 ? 80 : 90) * D2R;
      const um = (d0: Vec3) => {
        const a = vnorm(vsub(d0, vmul(v, vdot(d0, v))));
        return vnorm(vadd(vmul(v, Math.cos(th)), vmul(a, Math.sin(th))));
      };
      p.Oa = vfrom(p.Ca, um(dirYZ(60, 19.5)), t.oa);
      p.Cpa1 = vfrom(p.Ca, um(dirYZ(-60, 19.5)), 1.48);
      p.Ow = vfrom(p.Ca, um([1, 0, 0]), t.ow);
    }
    p.Cb = vfrom(p.Ca, uh, t.cb);
    p.Ha = s <= 2 ? vfrom(p.Ca, dH, t.ha) : vfrom(p.Cb, vmul(uh, -1), t.hcb);
    /* B: trigonal plane ⟂ uh, Ob toward +x (the Ow side), pyramidalising away from Ha */
    const e1: Vec3 = vnorm(vsub([1, 0, 0], vmul(uh, vdot([1, 0, 0], uh))));
    const e2 = vcross(uh, e1);
    const dB = (deg0: number, deg = deg0 + 40) => vnorm(vadd(vmul(uh, Math.sin(t.tB * D2R)), vmul(vadd(vmul(e1, Math.cos(deg * D2R)), vmul(e2, Math.sin(deg * D2R))), Math.cos(t.tB * D2R))));
    const dB0 = dB;
    void dB0;
    p.Ob = vfrom(p.Cb, dB(0), t.ob);
    p.Hb = vfrom(p.Cb, dB(120), 1.1);
    p.Cpb1 = vfrom(p.Cb, dB(-120), 1.49);
    /* after the hydride transfer the planar acid turns (rigidly, about Ca) so that its O–H points at the alkoxide O */
    if (s >= 4) {
      const ax = vnorm(vcross(vsub(p.Ow, p.Ca), uh));
      const phi = 28 * D2R;
      const rot = (q: Vec3) => {
        const r = vsub(q, p.Ca);
        return vadd(p.Ca, vadd(vadd(vmul(r, Math.cos(phi)), vmul(vcross(ax, r), Math.sin(phi))), vmul(ax, vdot(ax, r) * (1 - Math.cos(phi)))));
      };
      for (const k of ['Oa', 'Cpa1', 'Ow']) p[k] = rot(p[k]);
      /* the benzyl alkoxide turns about Cb as well: Ob up toward the acid O–H, the new C–H away from it */
      const psi = -25 * D2R;
      const rotB = (q: Vec3) => {
        const r = vsub(q, p.Cb);
        return vadd(p.Cb, vadd(vadd(vmul(r, Math.cos(psi)), vmul(vcross(ax, r), Math.sin(psi))), vmul(ax, vdot(ax, r) * (1 - Math.cos(psi)))));
      };
      for (const k of ['Ob', 'Hb', 'Cpb1', 'Ha']) p[k] = rotB(p[k]);
    }
    /* Hw: on Ow until TS3 (pointing toward Ob from I1 on), then on Ob */
    const toOb = vnorm(vsub(p.Ob, p.Ow));
    if (s === 0) p.Hw = vfrom(p.Ow, [0.3, 0.95, 0], 0.97);
    else if (s <= 4) p.Hw = vfrom(p.Ow, s <= 3 ? bent(vnorm(vsub(p.Ca, p.Ow)), [0, 0, 1], 108) : toOb, 0.98);
    else p.Hw = s === 5 ? vlerp(p.Ow, p.Ob, 0.5) : vfrom(p.Ob, vmul(toOb, -1), 0.98);
    phenyl(p, 'Cpa1', 'Ca', 'Cpa', 'Hpa', [1, 0, 0]);
    phenyl(p, 'Cpb1', 'Cb', 'Cpb', 'Hpb', uh);
    return addH(p, [], {}, memo);
  });
}

const F = build();
const PH = (pre: string, hpre: string): BondDef[] => [
  { a: pre + 1, b: pre + 2, o: 2, ref: '@' + pre }, { a: pre + 2, b: pre + 3, o: 1 }, { a: pre + 3, b: pre + 4, o: 2, ref: '@' + pre }, { a: pre + 4, b: pre + 5, o: 1 }, { a: pre + 5, b: pre + 6, o: 2, ref: '@' + pre }, { a: pre + 6, b: pre + 1, o: 1 },
  ...[2, 3, 4, 5, 6].map((j) => ({ a: pre + j, b: hpre + j, o: 1 })),
];
const atoms: AtomDef[] = [
  ...['Ca', 'Cb'].map((id) => ({ id, el: 'C' })), ...['Oa', 'Ob', 'Ow'].map((id) => ({ id, el: 'O' })), ...['Ha', 'Hb', 'Hw'].map((id) => ({ id, el: 'H' })),
  ...[1, 2, 3, 4, 5, 6].flatMap((j) => [{ id: 'Cpa' + j, el: 'C' }, { id: 'Cpb' + j, el: 'C' }]),
  ...[2, 3, 4, 5, 6].flatMap((j) => [{ id: 'Hpa' + j, el: 'H' }, { id: 'Hpb' + j, el: 'H' }]),
];
const bonds: BondDef[] = [
  { a: 'Ca', b: 'Oa', o: 2 }, { a: 'Ca', b: 'Ha', o: 1 }, { a: 'Ca', b: 'Cpa1', o: 1 }, { a: 'Ca', b: 'Ow', o: 0 }, { a: 'Ow', b: 'Hw', o: 1 },
  { a: 'Cb', b: 'Ob', o: 2 }, { a: 'Cb', b: 'Hb', o: 1 }, { a: 'Cb', b: 'Cpb1', o: 1 }, { a: 'Cb', b: 'Ha', o: 0 }, { a: 'Ob', b: 'Hw', o: 0 },
  ...PH('Cpa', 'Hpa'), ...PH('Cpb', 'Hpb'),
];
const lps: LpDef[] = [
  { id: 'a1', atom: 'Oa', away: 'Ca', ang: 60, az: 0, ref: 'Ha' }, { id: 'a2', atom: 'Oa', away: 'Ca', ang: 60, az: 180, ref: 'Ha' }, { id: 'a3', atom: 'Oa', away: 'Ca', ang: 90, az: 90, ref: 'Ha', on: 0 },
  { id: 'b1', atom: 'Ob', away: 'Cb', ang: 60, az: 0, ref: 'Hb' }, { id: 'b2', atom: 'Ob', away: 'Cb', ang: 60, az: 180, ref: 'Hb' }, { id: 'b3', atom: 'Ob', toward: 'Hw', on: 0 },
  { id: 'w1', atom: 'Ow', toward: 'Ca' }, { id: 'w2', atom: 'Ow', away: 'Hw', ang: 70.5, az: 120, ref: 'Ca' }, { id: 'w3', atom: 'Ow', away: 'Hw', ang: 70.5, az: 240, ref: 'Ca' },
];
const B2 = (a: string, b: string) => [a, b] as [string, string];
const cone = (from: string, ref: string, ids: string[]) => Object.fromEntries(ids.map((id, i) => [id, { away: from, ang: 70.5, az: 120 * i, ref }]));
const keyframes: Keyframe[] = [
  {
    title: '2 PhCHO + HO⁻（浓 NaOH）', pos: F[0], q: { Ow: '−' }, arrows: ['n1', 'n2'], ep: 0,
    text: '苯甲醛没有 α-H，不能烯醇化，在浓碱中发生歧化：一分子被氧化成羧酸根，另一分子被还原成醇。',
  },
  { title: '过渡态 TS1‡（HO⁻ 加成）', ts: true, pos: F[1], bonds: { 'Ca-Ow': 0.5, 'Ca-Oa': 1.5 }, lp: { w1: 0.5, a3: 0.5 }, q: { Ow: 'δ−', Oa: 'δ−' }, arrows: ['n1', 'n2'], ep: 0.17, text: 'HO⁻ 进攻羰基碳（可逆）。' },
  {
    title: '四面体中间体（烷氧负离子）', pos: F[2], bonds: { 'Ca-Ow': 1, 'Ca-Oa': 1 }, lp: { w1: 0, a3: 1 }, lpSpec: { a1: { away: 'Ca', ang: 70.5, az: 0, ref: 'Ha' }, a2: { away: 'Ca', ang: 70.5, az: 120, ref: 'Ha' }, a3: { away: 'Ca', ang: 70.5, az: 240, ref: 'Ha' }, w2: { tet: ['Ca', 'Hw'], k: 0 }, w3: { tet: ['Ca', 'Hw'], k: 1 } },
    q: { Oa: '−' }, arrows: ['h1', 'h2', 'h3'], orbs: ['hyd'], ep: 0.33,
    text: '带负电的四面体中间体是很强的负氢给体：O⁻ 的电子推动 C–H 键的电子对离开。',
    orb: 'C–H 的 σ 轨道（被 O⁻ 推高）与另一分子醛 C=O 的 π*（碳上系数大）同相重叠（定性示意），负氢从一个碳直接转移到另一个碳。',
  },
  {
    title: '过渡态 TS2‡（负氢转移，决速步）', ts: true, pos: F[3], bonds: { 'Ca-Ha': 0.5, 'Cb-Ha': 0.5, 'Ca-Oa': 1.5, 'Cb-Ob': 1.5 }, lp: { a3: 0.5, b3: 0.5 }, lpSpec: { b3: { away: 'Cb', ang: 70.5, az: 0, ref: 'Hb' } },
    q: { Oa: 'δ−', Ob: 'δ−' }, arrows: ['h1', 'h2', 'h3'], orbs: ['hyd'], ep: 0.5,
    text: '负氢直接在两个羰基碳之间转移（用 PhCDO 做实验，D 出现在醇的碳上而不在溶剂中，支持分子间负氢转移）。这一步是决速步。',
  },
  {
    title: '苯甲酸 + 苄氧负离子', pos: F[4], bonds: { 'Ca-Ha': 0, 'Cb-Ha': 1, 'Ca-Oa': 2, 'Cb-Ob': 1 }, lp: { a3: 0, b3: 1 },
    lpSpec: { a1: { away: 'Ca', ang: 60, az: 0, ref: 'Ow' }, a2: { away: 'Ca', ang: 60, az: 180, ref: 'Ow' }, b1: { away: 'Cb', ang: 70.5, az: 120, ref: 'Hw' }, b2: { away: 'Cb', ang: 70.5, az: 240, ref: 'Hw' }, b3: { toward: 'Hw' } },
    q: { Ob: '−' }, arrows: ['p1', 'p2'], ep: 0.67, text: '负氢转移后得到羧酸和醇负离子；二者之间的质子转移极快。',
  },
  { title: '过渡态 TS3‡（质子转移）', ts: true, pos: F[5], bonds: { 'Ow-Hw': 0.5, 'Ob-Hw': 0.5 }, lp: { b3: 0.5, w1: 0.5 }, lpSpec: { w1: { away: 'Ca', ang: 0 } }, q: { Ob: 'δ−', Ow: 'δ−' }, arrows: ['p1', 'p2'], ep: 0.83, text: '羧酸（pKa ≈ 4）把质子交给醇负离子（共轭酸 pKa ≈ 15），不可逆。' },
  {
    title: '苯甲酸根 + 苯甲醇', pos: F[6], bonds: { 'Ow-Hw': 0, 'Ob-Hw': 1 }, lp: { b3: 0, w1: 1 },
    lpSpec: { ...cone('Ca', 'Oa', ['w1', 'w2', 'w3']), b1: { tet: ['Cb', 'Hw'], k: 0 }, b2: { tet: ['Cb', 'Hw'], k: 1 } }, q: { Ow: '−' }, ep: 1,
    text: '总反应：2 PhCHO + HO⁻ → PhCO₂⁻ + PhCH₂OH。酸化后得到苯甲酸。另一种观点（存在争议）：部分体系经单电子转移（自由基负离子）进行；在很浓的碱中还有双负离子路径（速率与 [HO⁻]² 成正比）。',
  },
];
const rx: Reaction = {
  id: 'cannizzaro',
  module: 'carbonyl',
  equation: '2 PhCHO + NaOH（浓）→ PhCO₂Na + PhCH₂OH（Na⁺ 未画出）',
  netCharge: -1,
  atoms, bonds, lps, keyframes,
  centers: { Cpa: ['Cpa1', 'Cpa2', 'Cpa3', 'Cpa4', 'Cpa5', 'Cpa6'], Cpb: ['Cpb1', 'Cpb2', 'Cpb3', 'Cpb4', 'Cpb5', 'Cpb6'] },
  view: { target: [-0.4, 0, -1.6], dir: [0.85, 0.45, 0.25], dist: 20 },
  orbitals: [
    {
      id: 'hyd',
      lobes: [
        { between: ['Ca', 'Ha'], w: 0.42, ph: 1 },
        { at: 'Cb', toward: 'Ha', len: 0.85, w: 0.5, ph: 1 }, { at: 'Cb', away: 'Ha', len: 0.65, w: 0.44, ph: -1 },
        { at: 'Ob', par: ['Cb', 'Ha'], len: 0.5, w: 0.36, ph: -1 }, { at: 'Ob', par: ['Ha', 'Cb'], len: 0.5, w: 0.36, ph: 1 },
      ],
      nodes: [{ between: ['Cb', 'Ob'], f: 0.45, r: 0.42 }],
    },
  ],
  arrows: [
    { id: 'n1', from: { lp: 'w1' }, to: { atom: 'Ca' } },
    { id: 'n2', from: { bond: B2('Ca', 'Oa') }, to: { atom: 'Oa' }, bend: 0.45 },
    { id: 'h1', from: { lp: 'a3' }, to: { bond: B2('Ca', 'Oa') } },
    { id: 'h2', from: { bond: B2('Ca', 'Ha') }, to: { bond: B2('Cb', 'Ha') }, bend: 0.45 },
    { id: 'h3', from: { bond: B2('Cb', 'Ob') }, to: { atom: 'Ob' }, bend: 0.45 },
    { id: 'p1', from: { lp: 'b3' }, to: { atom: 'Hw' } },
    { id: 'p2', from: { bond: B2('Ow', 'Hw') }, to: { atom: 'Ow' }, bend: 0.45 },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '2 PhCHO + HO⁻' },
      { id: 'TS1', x: 0.17, E: 0.6, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.33, E: 0.52, type: 'I', label: '四面体中间体' },
      { id: 'TS2', x: 0.5, E: 0.82, type: 'TS', label: 'TS2‡（负氢转移）' },
      { id: 'I2', x: 0.67, E: 0.36, type: 'I', label: 'PhCOOH + PhCH₂O⁻' },
      { id: 'TS3', x: 0.83, E: 0.4, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.08, type: 'P', label: 'PhCO₂⁻ + PhCH₂OH' },
    ],
  },
  caveats: ['Na⁺ 与水未画出（实际上 Na⁺ 可能桥连两个氧，协助负氢转移）。', '机理存在争议：负氢转移（本页）vs 单电子转移。'],
  factors: [
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '无 α-H 的醛（PhCHO、HCHO，本例）', text: '不能烯醇化，只能发生 Cannizzaro 歧化。' },
        { label: '有 α-H 的醛（CH₃CHO）', dE: { TS2: 0.12 }, text: '在碱中先发生羟醛反应（快得多），Cannizzaro 不是主要途径。', jump: 'aldol' },
      ],
    },
    {
      id: 'cross', label: '交叉 Cannizzaro', def: 0,
      options: [
        { label: '同一种醛（本例）', text: '一半被氧化、一半被还原。' },
        { label: 'ArCHO + HCHO', dE: { TS2: -0.05 }, text: 'HCHO 位阻最小、最容易被 HO⁻ 加成，因此优先作为负氢给体被氧化成甲酸根，芳醛几乎全部被还原成醇。' },
      ],
    },
    {
      id: 'base', label: '碱浓度（[HO⁻]）', def: 0,
      options: [
        { label: '浓 NaOH（本例）', text: '速率 ∝ [醛]²[HO⁻]。' },
        { label: '极浓碱', dE: { TS2: -0.08 }, text: '四面体中间体再被去质子化成双负离子，负氢给出能力更强，速率 ∝ [醛]²[HO⁻]²。' },
      ],
    },
  ],
};
export default rx;
