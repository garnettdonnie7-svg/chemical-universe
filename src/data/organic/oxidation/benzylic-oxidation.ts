import type { LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { fill2, tet3, vadd, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { RING } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Toluene in the xz plane (ring normal +y, C1 = ipso on +x, C7 = methyl carbon further out on +x).
 * MnO4− (drawn Mn(=O)3–O−) approaches the methyl H that points up (+y, aligned with the ring π system).
 * (1) Hydrogen-atom transfer: C7–H → O–H, benzyl radical + HO–Mn(VI)O3−.
 * (2) Rebound: the benzyl radical bonds to the OH oxygen, Mn(VI) → Mn(V) → benzyl alcohol + MnO3−.
 * Further oxidation (alcohol → aldehyde → benzoate) repeats similar steps and is described in the text.
 */
const ring: Pos = {};
for (let k = 1; k <= 6; k++) ring['C' + k] = RING.Cp(k);
for (let k = 2; k <= 6; k++) ring['H' + k] = vfrom(RING.Cp(k), RING.rh(k), 1.08);
const C7: Vec3 = vfrom(ring.C1, [1, 0, 0], 1.51);
const X: Vec3 = [1, 0, 0];
const tMe = tet3(X, [0, 1, 0], 0); /* tMe[0] points up (+y) */
const up = tMe[0];
/* MnO4−: Oa on the line C7–H7a extended, Mn beyond it, the other three O tetrahedral around Mn */
function mno4(Oa: Vec3, axis: Vec3): Pos {
  const Mn = vfrom(Oa, axis, 1.63);
  const t = tet3(axis, [0, 0, 1], 0);
  return { Oa, Mn, Ob: vfrom(Mn, t[0], 1.62), Oc: vfrom(Mn, t[1], 1.62), Od: vfrom(Mn, t[2], 1.62) };
}
const ax0 = vnorm(vadd(up, [0.25, 0.1, 0.25]));
const F: Pos[] = [];
/* k0 */
{
  const H7a = vfrom(C7, up, 1.09);
  F[0] = { ...ring, C7, H7a, H7b: vfrom(C7, tMe[1], 1.09), H7c: vfrom(C7, tMe[2], 1.09), ...mno4(vfrom(H7a, up, 2.3), ax0) };
}
/* k2: benzyl radical (planar C7) + HO–MnO3− */
const OaR = vfrom(C7, vnorm(vadd(up, [0.35, 0, 0])), 2.95);
{
  const zb = Math.sign(tMe[1][2]) || 1;
  const hb = vfrom(C7, [0.5, 0, 0.866 * zb], 1.08);
  const hc = vfrom(C7, [0.5, 0, -0.866 * zb], 1.08);
  const axR = vnorm(vadd(up, [0.45, 0.1, 0.4]));
  F[2] = { ...ring, C7, H7a: vfrom(OaR, vsub(C7, OaR), 0.97), H7b: hb, H7c: hc, ...mno4(OaR, axR) };
}
/* k4: benzyl alcohol (O above C7) + MnO3− leaving upward */
{
  const dO = up;
  const Oa = vfrom(C7, dO, 1.43);
  const [f1, f2] = fill2(C7, ring.C1, Oa);
  const others = f1[2] * tMe[1][2] > 0 ? [f1, f2] : [f2, f1];
  const H7a = vfrom(Oa, vnorm(vadd(vmul(dO, -0.33), [0.6, 0.3, 0.75])), 0.97);
  const Mn = vfrom(Oa, vnorm(vadd(up, [0.3, 0.2, -0.6])), 3.1);
  const axP = vnorm(vsub(Mn, Oa));
  const tt = tet3(axP, [0, 0, 1], 0);
  F[4] = {
    ...ring, C7, H7a, H7b: vfrom(C7, others[0], 1.09), H7c: vfrom(C7, others[1], 1.09),
    Oa, Mn, Ob: vfrom(Mn, tt[0], 1.62), Oc: vfrom(Mn, tt[1], 1.62), Od: vfrom(Mn, tt[2], 1.62),
  };
}
/* transition states */
F[1] = { ...F[0], ...mno4(vfrom(C7, up, 2.62), vnorm(vlerp(ax0, vnorm(vadd(up, [0.45, 0.1, 0.4])), 0.5))) };
F[1].H7a = vfrom(C7, up, 1.36);
F[1].H7b = vlerp(F[0].H7b, F[2].H7b, 0.5);
F[1].H7c = vlerp(F[0].H7c, F[2].H7c, 0.5);
F[3] = Object.fromEntries(Object.keys(F[2]).map((k) => [k, vlerp(F[2][k], F[4][k], 0.5)]));
F[3].Oa = vfrom(C7, vnorm(vlerp(vsub(F[2].Oa, C7), vsub(F[4].Oa, C7), 0.5)), 2.2);
F[3].H7a = vfrom(F[3].Oa, vnorm(vlerp(vnorm(vsub(F[2].H7a, F[2].Oa)), vnorm(vsub(F[4].H7a, F[4].Oa)), 0.5)), 0.97);

const LP_OH: Record<string, LpMode> = { oa1: { tet: ['Mn', 'H7a'], k: 0 }, oa2: { tet: ['Mn', 'H7a'], k: 1 } };
const LP_ALC: Record<string, LpMode> = { oa1: { tet: ['C7', 'H7a'], k: 0 }, oa2: { tet: ['C7', 'H7a'], k: 1 } };

const rx: Reaction = {
  id: 'benzylic-oxidation',
  module: 'oxidation',
  netCharge: -1,
  equation: '甲苯 + KMnO₄ →（OH⁻，加热；再酸化）苯甲酸；图中画出决速的第一次苄位 C–H 氧化：甲苯 + MnO₄⁻ → 苄醇 + MnO₃⁻',
  view: { target: [1.6, 1.6, 0], dir: [0.15, 0.35, 1], dist: 16 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7'].map((id) => ({ id, el: 'C' })),
    ...['H2', 'H3', 'H4', 'H5', 'H6', 'H7a', 'H7b', 'H7c'].map((id) => ({ id, el: 'H' })),
    { id: 'Mn', el: 'Mn' }, ...['Oa', 'Ob', 'Oc', 'Od'].map((id) => ({ id, el: 'O' })),
  ],
  bonds: [
    ...RING.ringBonds([2, 1, 2, 1, 2, 1]), ...[2, 3, 4, 5, 6].map((k) => ({ a: 'C' + k, b: 'H' + k, o: 1 })),
    { a: 'C1', b: 'C7', o: 1 }, { a: 'C7', b: 'H7a', o: 1 }, { a: 'C7', b: 'H7b', o: 1 }, { a: 'C7', b: 'H7c', o: 1 },
    { a: 'Mn', b: 'Oa', o: 2 }, { a: 'Mn', b: 'Ob', o: 2 }, { a: 'Mn', b: 'Oc', o: 2 }, { a: 'Mn', b: 'Od', o: 1 },
    { a: 'Oa', b: 'H7a', o: 0 }, { a: 'C7', b: 'Oa', o: 0 },
  ],
  centers: { ring: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'] },
  lps: [
    { id: 'oa1', atom: 'Oa', away: 'Mn', ang: 60, az: 90, ref: 'Ob' }, { id: 'oa2', atom: 'Oa', away: 'Mn', ang: 60, az: 270, ref: 'Ob' },
    ...['Ob', 'Oc'].flatMap((o) => [{ id: o.toLowerCase() + '1', atom: o, away: 'Mn', ang: 60, az: 90, ref: 'Oa' }, { id: o.toLowerCase() + '2', atom: o, away: 'Mn', ang: 60, az: 270, ref: 'Oa' }]),
    ...[0, 120, 240].map((az, i) => ({ id: 'od' + (i + 1), atom: 'Od', away: 'Mn', ang: 70.5, az, ref: 'Oa' })),
    { id: 'c7R', atom: 'C7', perp: ['H7b', 'H7c'], e: 1, on: 0 },
    { id: 'mnR', atom: 'Mn', opp: ['Oa', 'Ob', 'Oc', 'Od'], e: 1, on: 0 },
    { id: 'mnP', atom: 'Mn', opp: ['Ob', 'Oc', 'Od'], on: 0 },
  ],
  orbitals: [
    {
      /* HAT: the benzylic C–H σ, parallel to the ring π system, meets the Mn=O oxygen */
      id: 'hat',
      lobes: [
        { between: ['C7', 'H7a'], w: 0.48, ph: 1 }, { at: 'Oa', toward: 'H7a', len: 0.8, w: 0.5, ph: 1 }, { at: 'Oa', away: 'H7a', len: 0.55, w: 0.38, ph: -1 },
        { at: 'C1', dir: [0, 1, 0], len: 0.75, w: 0.45, ph: 1 }, { at: 'C1', dir: [0, -1, 0], len: 0.75, w: 0.45, ph: -1 },
      ],
      nodes: [{ between: ['Mn', 'Oa'], f: 0.5, r: 0.45 }],
    },
    {
      /* benzyl SOMO (non-bonding): CH2 large, ortho/para smaller, meta and ipso zero; ortho opposite in phase to CH2 */
      id: 'somo',
      lobes: [
        { at: 'C7', dir: [0, 1, 0], len: 1.05, w: 0.6, ph: 1 }, { at: 'C7', dir: [0, -1, 0], len: 1.05, w: 0.6, ph: -1 },
        { at: 'C2', dir: [0, 1, 0], len: 0.72, w: 0.44, ph: -1 }, { at: 'C2', dir: [0, -1, 0], len: 0.72, w: 0.44, ph: 1 },
        { at: 'C6', dir: [0, 1, 0], len: 0.72, w: 0.44, ph: -1 }, { at: 'C6', dir: [0, -1, 0], len: 0.72, w: 0.44, ph: 1 },
        { at: 'C4', dir: [0, 1, 0], len: 0.72, w: 0.44, ph: 1 }, { at: 'C4', dir: [0, -1, 0], len: 0.72, w: 0.44, ph: -1 },
      ],
    },
  ],
  arrows: [
    { id: 'h1', from: { bond: ['C7', 'H7a'] }, to: { bond: ['Oa', 'H7a'] }, side: [1, 0, 0], bend: 0.45, half: true },
    { id: 'h2', from: { bond: ['C7', 'H7a'] }, to: { atom: 'C7' }, side: [-1, 0, 0], bend: 0.45, half: true },
    { id: 'h3', from: { bond: ['Mn', 'Oa'] }, to: { bond: ['Oa', 'H7a'] }, side: [-1, 0, 0], bend: 0.45, half: true },
    { id: 'h4', from: { bond: ['Mn', 'Oa'] }, to: { atom: 'Mn' }, side: [1, 0, 0], bend: 0.45, half: true },
    { id: 'r1', from: { lp: 'c7R' }, to: { bond: ['C7', 'Oa'] }, side: [-1, 0, 0], half: true },
    { id: 'r2', from: { bond: ['Mn', 'Oa'] }, to: { bond: ['C7', 'Oa'] }, side: [1, 0, 0], bend: 0.45, half: true },
    { id: 'r3', from: { bond: ['Mn', 'Oa'] }, to: { atom: 'Mn' }, side: [0, 0, 1], bend: 0.45, half: true },
  ],
  keyframes: [
    {
      title: '甲苯 + MnO₄⁻', pos: F[0], q: { Od: '−' }, arrows: ['h1', 'h2', 'h3', 'h4'], orbs: ['hat'], ep: 0,
      text: '苄位 C–H 键较弱：断裂后得到的苄基自由基与苯环共轭而稳定。Mn(VII)=O 的氧夺取一个苄位 H 原子（氢原子转移，HAT）。',
      orb: '与 π 体系平行的那根 C–H σ 键在断裂时能与苯环 π 共轭（定性示意），所以 MnO₄⁻ 夺取的是这个方向上的 H；Mn=O 的 O 接受 H 和一个电子。',
    },
    {
      title: '过渡态 1（TS1‡，氢原子转移，决速）', ts: true, pos: F[1], bonds: { 'C7-H7a': 0.5, 'Oa-H7a': 0.5, 'Mn-Oa': 1.5 }, lp: { c7R: 0.5, mnR: 0.5 }, q: { Od: '−' }, arrows: ['h1', 'h2', 'h3', 'h4'], orbs: ['hat'], ep: 0.25,
      text: 'C···H···O 接近直线。存在争议：也有人认为是负氢转移或先电子转移再质子转移；对甲苯，HAT 是目前的主流解释（见影响因素）。',
    },
    {
      title: '苄基自由基 + HO–Mn(VI)O₃⁻', pos: F[2], bonds: { 'C7-H7a': 0, 'Oa-H7a': 1, 'Mn-Oa': 1 }, lp: { c7R: 1, mnR: 1 }, lpSpec: LP_OH, q: { Od: '−' }, radicals: ['C7', 'Mn'], exceptions: { C7: 'radical' }, arrows: ['r1', 'r2', 'r3'], orbs: ['somo'], ep: 0.55,
      text: '得到一对自由基：平面的苄基自由基和 Mn(VI)（d¹）。两者在溶剂笼中立即反应。',
      orb: '苄基 SOMO（非键 π 轨道，定性示意）：单电子主要在 CH₂ 上，也分布在邻位和对位（与 CH₂ 反相 / 同相交替），间位和本位为零。',
    },
    {
      title: '过渡态 2（TS2‡，自由基回弹）', ts: true, pos: F[3], bonds: { 'C7-Oa': 0.5, 'Mn-Oa': 0.5 }, lp: { c7R: 0.5, mnR: 0.5, mnP: 0.5 }, lpSpec: LP_OH, q: { Od: '−' }, arrows: ['r1', 'r2', 'r3'], ep: 0.68,
      text: '苄基自由基与 Mn–OH 的 O 成键（“氧回弹”），Mn–O 键断裂，电子留给 Mn。',
    },
    {
      title: '苄醇 + Mn(V)O₃⁻', pos: F[4], bonds: { 'C7-Oa': 1, 'Mn-Oa': 0 }, lp: { c7R: 0, mnR: 0, mnP: 1 }, lpSpec: LP_ALC, q: { Od: '−' }, ep: 1,
      text: '第一次 C–H 氧化完成。苄醇随后被继续氧化为苯甲醛、再到苯甲酸（碱性条件下为苯甲酸根，酸化后得到苯甲酸）；Mn 最终变为 MnO₂。每一步都氧化苄位碳，所以只要苄位上有 H，整条烷基链都被切到只剩 COOH。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '甲苯 + MnO₄⁻' },
      { id: 'TS1', x: 0.25, E: 0.86, type: 'TS', label: 'TS1‡（HAT，决速）' },
      { id: 'I1', x: 0.55, E: 0.58, type: 'I', label: '自由基对' },
      { id: 'TS2', x: 0.68, E: 0.62, type: 'TS', label: 'TS2‡（回弹）' },
      { id: 'P', x: 1, E: 0.15, type: 'P', label: '苄醇 + MnO₃⁻' },
    ],
  },
  factors: [
    {
      id: 'mode', label: 'C–H 断裂方式（存在争议）', def: 0,
      options: [
        { label: '氢原子转移 HAT（本例）', text: '一步转移 H 原子（质子 + 电子），生成苄基自由基。速率与 C–H 键能相关。' },
        { label: '负氢转移', dE: { TS1: 0.1 }, text: '另一种观点：直接转移 H⁻ 生成苄基正离子。对甲苯一般认为不是主要途径（示意）。' },
      ],
    },
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '甲苯（本例）', text: '最终得到苯甲酸。' },
        { label: '乙苯、丙苯', text: '同样得到苯甲酸：苄位碳被氧化后 C–C 键断裂，侧链只剩一个羧基碳。' },
        { label: '叔丁基苯', dE: { TS1: 0.4 }, text: '苄位没有 H，不能被氧化，侧链保留（示意）。' },
        { label: '对二甲苯', text: '两个甲基都被氧化，得到对苯二甲酸（工业上用 Co/Mn 催化空气氧化）。' },
      ],
    },
    {
      id: 'ox', label: '其他苄位反应', def: 0,
      options: [
        { label: 'KMnO₄（本例）', text: '碱性、加热，强氧化。' },
        { label: 'Na₂Cr₂O₇ / H₂SO₄', text: '同样把苄位侧链氧化成羧酸。' },
        { label: 'NBS / 光照', text: '苄位溴代：同样利用苄基自由基的稳定性，但只取代一个 H。', jump: 'nbs' },
      ],
    },
  ],
  caveats: [
    '只画出决速的第一次 C–H 氧化（得到苄醇）；苄醇 → 苯甲醛 → 苯甲酸的后续氧化只在说明中描述。',
    'MnO₄⁻ 的负电荷画在一个 O 上；Mn 的单电子和孤对电子只表示电子数，不表示具体 d 轨道。',
  ],
};
export default rx;
