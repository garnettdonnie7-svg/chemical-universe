import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { tet3, vadd, vfrom, vlerp, vnorm } from '../../../engine/geom.ts';
import { alkenePair, lp3, lp3Spec } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const DN: Vec3 = [0, -1, 0];
const XL: Vec3 = [-1, 0, 0];
const XR: Vec3 = [1, 0, 0];
/**
 * 1,2-dibromopropane on the alkenePair core: C1 (CH2Br, left), C2 (CHBr, origin), methyl C3 on C2 (front).
 * Step 1 (m: 1 → 0): H2 (C2, down) and Br1 (C1, up) anti → 2-bromopropene.
 * Step 2 (t: 0 → 1): H1b (front on C1) and Br2 (back on C2), trans on the C=C → propyne (linear along x).
 */
function skel(m: number, t: number): Pos {
  const g = alkenePair(1.34 + 0.19 * m - 0.14 * t, m, 1, m, -1);
  const p: Pos = { C1: g.Ca, C2: g.Cb };
  p.H1a = vfrom(g.Ca, vnorm(vlerp(g.a1, XL, t)), 1.08);
  p.H1b = vfrom(g.Ca, g.a2, 1.09);
  p.Br2 = vfrom(g.Cb, g.b1, 1.94);
  const d3 = vnorm(vlerp(g.b2, XR, t));
  p.C3 = vfrom(g.Cb, d3, 1.5 - 0.04 * t);
  tet3(d3, Y, 60).forEach((h, k) => (p['H3' + 'abc'[k]] = vfrom(p.C3, h, 1.09)));
  p.Br1 = vfrom(g.Ca, g.aX, 1.97);
  p.H2 = vfrom(g.Cb, g.bX, 1.09);
  return { ...p, _aX: g.aX, _bX: g.bX, _a2: g.a2, _b1: g.b1 };
}
/** amide ion / ammonia: N with two H pointing away from the H it takes */
const amide = (N: Vec3, toward: Vec3, ids: [string, string, string]): Pos => {
  const t = tet3(vnorm([N[0] - toward[0], N[1] - toward[1], N[2] - toward[2]]), [0, 0, 1], 0);
  return { [ids[0]]: N, [ids[1]]: vfrom(N, t[0], 1.01), [ids[2]]: vfrom(N, t[1], 1.01) };
};
const clean = (p: Pos): Pos => {
  const o: Pos = {};
  for (const k in p) if (k[0] !== '_') o[k] = p[k];
  return o;
};
const s0 = skel(1, 0);
const s1 = skel(0.5, 0);
const s2 = skel(0, 0);
const s3 = skel(0, 0.5);
const s4 = skel(0, 1);
const H2_0 = s0.H2;
const H1b0 = s2.H1b;
const a2 = s2._a2;
const b1 = s2._b1;
const H1aP = s4.H1a;
/* parked bases */
const NaR = vfrom(H2_0, DN, 1.75);
const NbR = vfrom(H1b0, a2, 2.6);
const NcR = vfrom(H1aP, XL, 2.9);
const Abase = (N: Vec3, tgt: Vec3) => amide(N, tgt, ['Na', 'Ha1', 'Ha2']);
const Bbase = (N: Vec3, tgt: Vec3) => amide(N, tgt, ['Nb', 'Hb1', 'Hb2']);
const Cbase = (N: Vec3, tgt: Vec3) => amide(N, tgt, ['Nc', 'Hc1', 'Hc2']);
const P: Pos[] = [
  { ...clean(s0), ...Abase(NaR, H2_0), ...Bbase(NbR, H1b0), ...Cbase(NcR, H1aP) },
  { ...clean(s1), Br1: vfrom(s1.C1, s1._aX, 2.4), H2: vfrom(H2_0, DN, 0.27), ...Abase(vfrom(H2_0, DN, 1.55), H2_0), ...Bbase(NbR, H1b0), ...Cbase(NcR, H1aP) },
  { ...clean(s2), Br1: vfrom(s2.C1, s2._aX, 3.6), H2: vfrom(H2_0, DN, 1.0), ...Abase(vfrom(H2_0, DN, 2.0), H2_0), ...Bbase(vfrom(H1b0, a2, 2.0), H1b0), ...Cbase(NcR, H1aP) },
  { ...clean(s3), Br1: vfrom(s2.C1, s2._aX, 3.6), H2: vfrom(H2_0, DN, 1.0), ...Abase(vfrom(H2_0, DN, 2.0), H2_0), Br2: vfrom(s3.C2, b1, 2.4), H1b: vfrom(H1b0, a2, 0.3), ...Bbase(vfrom(H1b0, a2, 1.6), H1b0), ...Cbase(NcR, H1aP) },
  { ...clean(s4), Br1: vfrom(s2.C1, s2._aX, 3.6), H2: vfrom(H2_0, DN, 1.0), ...Abase(vfrom(H2_0, DN, 2.0), H2_0), Br2: vfrom(s4.C2, b1, 3.6), H1b: vfrom(H1b0, a2, 1.25), ...Bbase(vfrom(H1b0, a2, 2.25), H1b0), ...Cbase(vfrom(H1aP, XL, 2.0), H1aP) },
  { ...clean(s4), Br1: vfrom(s2.C1, s2._aX, 3.6), H2: vfrom(H2_0, DN, 1.0), ...Abase(vfrom(H2_0, DN, 2.0), H2_0), Br2: vfrom(s4.C2, b1, 3.6), H1b: vfrom(H1b0, a2, 1.25), ...Bbase(vfrom(H1b0, a2, 2.25), H1b0), H1a: vfrom(H1aP, XL, 0.3), ...Cbase(vfrom(H1aP, XL, 1.55), H1aP) },
  { ...clean(s4), Br1: vfrom(s2.C1, s2._aX, 3.6), H2: vfrom(H2_0, DN, 1.0), ...Abase(vfrom(H2_0, DN, 2.0), H2_0), Br2: vfrom(s4.C2, b1, 3.6), H1b: vfrom(H1b0, a2, 1.25), ...Bbase(vfrom(H1b0, a2, 2.25), H1b0), H1a: vfrom(H1aP, XL, 1.0), ...Cbase(vfrom(H1aP, XL, 2.0), H1aP) },
];
void vadd;
const BR_OFF = (B: string, C: string) => ({ [B + 'L4']: { away: C }, ...lp3Spec(B, C, [1, 0, 0]) });

const rx: Reaction = {
  id: 'alkyne-formation',
  module: 'elimination',
  netCharge: -3,
  equation: 'CH₂BrCHBrCH₃ + 3 NaNH₂ —液 NH₃→ HC≡C⁻ CH₃（丙炔负离子）+ 2 Br⁻ + 3 NH₃；H₂O 后处理得丙炔',
  view: { target: [-0.6, 0, 0.4], dir: [0.35, 0.45, 1], dist: 20 },
  atoms: [
    { id: 'C1', el: 'C' }, { id: 'C2', el: 'C' }, { id: 'C3', el: 'C' }, ...['H1a', 'H1b', 'H2', 'H3a', 'H3b', 'H3c'].map((id) => ({ id, el: 'H' })),
    { id: 'Br1', el: 'Br' }, { id: 'Br2', el: 'Br' },
    ...(['a', 'b', 'c'] as const).flatMap((x) => [{ id: 'N' + x, el: 'N' }, { id: 'H' + x + '1', el: 'H' }, { id: 'H' + x + '2', el: 'H' }]),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
    { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 }, { a: 'C3', b: 'H3c', o: 1 }, { a: 'C1', b: 'Br1', o: 1 }, { a: 'C2', b: 'Br2', o: 1 },
    ...(['a', 'b', 'c'] as const).flatMap((x) => [{ a: 'N' + x, b: 'H' + x + '1', o: 1 }, { a: 'N' + x, b: 'H' + x + '2', o: 1 }]),
    { a: 'Na', b: 'H2', o: 0 }, { a: 'Nb', b: 'H1b', o: 0 }, { a: 'Nc', b: 'H1a', o: 0 },
  ],
  lps: [
    ...lp3('Br1', 'C1', [1, 0, 0]), { id: 'Br1L4', atom: 'Br1', toward: 'C1', on: 0 },
    ...lp3('Br2', 'C2', [1, 0, 0]), { id: 'Br2L4', atom: 'Br2', toward: 'C2', on: 0 },
    { id: 'naA', atom: 'Na', toward: 'H2' }, { id: 'naB', atom: 'Na', opp: ['Ha1', 'Ha2', 'H2'] },
    { id: 'nbA', atom: 'Nb', toward: 'H1b' }, { id: 'nbB', atom: 'Nb', opp: ['Hb1', 'Hb2', 'H1b'] },
    { id: 'ncA', atom: 'Nc', toward: 'H1a' }, { id: 'ncB', atom: 'Nc', opp: ['Hc1', 'Hc2', 'H1a'] },
    { id: 'c1N', atom: 'C1', toward: 'H1a', on: 0 },
  ],
  orbitals: [
    { id: 'anti1', lobes: [{ between: ['C2', 'H2'], w: 0.45, ph: 1 }, { at: 'C1', away: 'Br1', len: 0.75, w: 0.48, ph: 1 }, { at: 'Br1', away: 'C1', len: 0.6, w: 0.45, ph: -1 }], nodes: [{ between: ['C1', 'Br1'], f: 0.45, r: 0.7 }] },
    { id: 'anti2', lobes: [{ between: ['C1', 'H1b'], w: 0.45, ph: 1 }, { at: 'C2', away: 'Br2', len: 0.75, w: 0.48, ph: 1 }, { at: 'Br2', away: 'C2', len: 0.6, w: 0.45, ph: -1 }], nodes: [{ between: ['C2', 'Br2'], f: 0.45, r: 0.7 }] },
    { id: 'sp', lobes: [{ between: ['C1', 'H1a'], w: 0.45, ph: 1 }, { at: 'Nc', toward: 'H1a', len: 0.8, w: 0.5, ph: 1 }] },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'naA' }, to: { atom: 'H2' }, side: [1, 0, 0] },
    { id: 'a2', from: { bond: ['C2', 'H2'] }, to: { bond: ['C1', 'C2'] }, side: [0, 0, 1], bend: 0.5 },
    { id: 'a3', from: { bond: ['C1', 'Br1'] }, to: { atom: 'Br1' }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'b1', from: { lp: 'nbA' }, to: { atom: 'H1b' }, side: [0, 1, 0] },
    { id: 'b2', from: { bond: ['C1', 'H1b'] }, to: { bond: ['C1', 'C2'] }, side: [0, 1, 0], bend: 0.5 },
    { id: 'b3', from: { bond: ['C2', 'Br2'] }, to: { atom: 'Br2' }, side: [0, 1, 0], bend: 0.4 },
    { id: 'c1', from: { lp: 'ncA' }, to: { atom: 'H1a' }, side: [0, 1, 0] },
    { id: 'c2', from: { bond: ['C1', 'H1a'] }, to: { atom: 'C1' }, side: [0, 1, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '1,2-二溴丙烷 + 3 NH₂⁻（Reactants）', pos: P[0], q: { Na: '−', Nb: '−', Nc: '−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['anti1'], ep: 0,
      text: '邻二溴化物（由烯烃加溴得到）在液氨中用 NaNH₂ 处理。第一次 E2：NH₂⁻ 夺取 C2–H，与之反式共平面的 C1–Br 离去。',
      orb: 'C2–H σ 与 C1–Br σ* 反式共平面、同相重叠。',
    },
    {
      title: '过渡态 1（第一次 E2‡）', ts: true, pos: P[1], bonds: { 'Na-H2': 0.5, 'C2-H2': 0.5, 'C1-C2': 1.5, 'C1-Br1': 0.5 }, lp: { naA: 0.5, Br1L4: 0.5 }, q: { Na: 'δ−', Br1: 'δ−', Nb: '−', Nc: '−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['anti1'], ep: 0.15,
      text: '与普通 E2 相同。',
    },
    {
      title: '2-溴丙烯（乙烯基溴）', pos: P[2], bonds: { 'Na-H2': 1, 'C2-H2': 0, 'C1-C2': 2, 'C1-Br1': 0 }, lp: { naA: 0, Br1L4: 1 }, lpSpec: BR_OFF('Br1', 'C1'), q: { Br1: '−', Nb: '−', Nc: '−' }, arrows: ['b1', 'b2', 'b3'], orbs: ['anti2'], ep: 0.32,
      text: '得到 2-溴丙烯。乙烯基卤代物的第二次消除难得多，需要强碱 NH₂⁻：被夺取的 H 必须与 Br 在双键两侧反式（同一平面内反式共平面）。',
      orb: '平面内的 C1–H σ 与 C2–Br σ* 反式共平面；形成的是与原 π 键垂直的第二个 π 键。',
    },
    {
      title: '过渡态 2（第二次 E2‡）', ts: true, pos: P[3], bonds: { 'Nb-H1b': 0.5, 'C1-H1b': 0.5, 'C1-C2': 2.5, 'C2-Br2': 0.5 }, lp: { nbA: 0.5, Br2L4: 0.5 }, lpSpec: BR_OFF('Br1', 'C1'), q: { Nb: 'δ−', Br2: 'δ−', Br1: '−', Nc: '−' }, arrows: ['b1', 'b2', 'b3'], orbs: ['anti2'], ep: 0.5,
      text: '两个碳由 sp² 变为 sp，取代基逐渐转成直线排列。',
    },
    {
      title: '丙炔（Propyne）', pos: P[4], bonds: { 'Nb-H1b': 1, 'C1-H1b': 0, 'C1-C2': 3, 'C2-Br2': 0 }, lp: { nbA: 0, Br2L4: 1 }, lpSpec: { ...BR_OFF('Br1', 'C1'), ...BR_OFF('Br2', 'C2') }, q: { Br1: '−', Br2: '−', Nc: '−' }, arrows: ['c1', 'c2'], orbs: ['sp'], ep: 0.68,
      text: '得到丙炔。末端炔的 ≡C–H 酸性（pKa ≈ 25）强于 NH₃（pKa ≈ 38），第三当量的 NH₂⁻ 立即把它去质子化——所以末端炔需要 3 当量 NaNH₂。',
      orb: 'sp 杂化碳上的 C–H 键 s 成分 50%，电子对离核近，形成的负离子较稳定，所以酸性较强。',
    },
    {
      title: '过渡态 3（去质子‡）', ts: true, pos: P[5], bonds: { 'Nc-H1a': 0.5, 'C1-H1a': 0.5 }, lp: { ncA: 0.5, c1N: 0.5 }, lpSpec: { ...BR_OFF('Br1', 'C1'), ...BR_OFF('Br2', 'C2') }, q: { Nc: 'δ−', C1: 'δ−', Br1: '−', Br2: '−' }, arrows: ['c1', 'c2'], orbs: ['sp'], ep: 0.8,
      text: '质子转移。',
    },
    {
      title: '丙炔负离子（Propynide）', pos: P[6], bonds: { 'Nc-H1a': 1, 'C1-H1a': 0 }, lp: { ncA: 0, c1N: 1 }, lpSpec: { ...BR_OFF('Br1', 'C1'), ...BR_OFF('Br2', 'C2'), c1N: { dir: [-1, 0, 0] } }, q: { C1: '−', Br1: '−', Br2: '−' }, ep: 1,
      text: '得到炔基钠。加水（或 NH₄Cl）后处理即得丙炔；也可直接与卤代烷反应延长碳链。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.65, type: 'R', label: '二溴化物' },
      { id: 'TS1', x: 0.15, E: 0.78, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.32, E: 0.45, type: 'I', label: '乙烯基溴' },
      { id: 'TS2', x: 0.5, E: 0.75, type: 'TS', label: 'TS2‡（较难）' },
      { id: 'I2', x: 0.68, E: 0.3, type: 'I', label: '丙炔' },
      { id: 'TS3', x: 0.8, E: 0.36, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '丙炔负离子' },
    ],
  },
  factors: [
    {
      id: 'base', label: '碱（Base）', def: 0,
      options: [
        { label: 'NaNH₂ / 液 NH₃（本例）', text: '足以完成两次消除，并把末端炔转为炔负离子（防止异构化）。' },
        { label: 'KOH / 乙醇，加热', dE: { TS2: 0.2 }, text: '第二次消除很慢（示意）；对更长的碳链，高温下 KOH 还会使末端炔经丙二烯中间体异构化为更稳定的内部炔（如 1-丁炔 → 2-丁炔）。NaNH₂ 则把末端炔“锁”成炔负离子，阻止这种迁移（待核实）。' },
      ],
    },
    {
      id: 'order', label: '第一次消除的方向（Regiochemistry）', def: 0,
      options: [
        { label: '先得 2-溴丙烯（本例）', text: '图中按夺取 C2–H、失去 C1–Br 画出。' },
        { label: '先得 1-溴丙烯', text: '若先夺取 C1–H、失去 C2–Br，得到 1-溴丙烯；第二次消除后同样得到丙炔（待核实两条路径的比例）。' },
      ],
    },
  ],
  caveats: [
    'Na⁺ 抗衡离子与溶剂 NH₃ 未画出；三个 NH₂⁻ 只是表示需要的当量。',
    '第一次消除先失去哪一个 HBr 的比例未作定量（待核实）。',
  ],
};
export default rx;
