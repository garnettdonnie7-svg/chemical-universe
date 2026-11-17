import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, fill2, tet3, vadd, vfrom, vlerp, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
/*
 * Pinacol: Cb at the origin (keeps its OH, gives up the migrating methyl Mb1 which points down), Ca at −x
 * (loses its OH, which points up-left, anti-periplanar to Cb–Mb1).
 * sa / sb: pyramidalisation of Ca / Cb (+1 = tetrahedral as in pinacol, 0 = planar, −1 = inverted after migration).
 */
const CA: Vec3 = [-1.54, 0, 0];
const dOa = vnorm([-0.33, 0.943, 0]);
const maDir = (s: number, side: number): Vec3 => vnorm([-((1 / 3) * Math.abs(s) + 0.5 * (1 - Math.abs(s))), -0.47 * s, side * (0.82 * Math.abs(s) + 0.866 * (1 - Math.abs(s)))]);
const mbDir = (s: number, side: number): Vec3 => vnorm([(1 / 3) * Math.abs(s) + 0.5 * (1 - Math.abs(s)), 0.47 * s, side * (0.82 * Math.abs(s) + 0.866 * (1 - Math.abs(s)))]);
const methyl = (C: Vec3, d: Vec3, pre: string): Pos => {
  const o: Pos = {};
  tet3(d, Y, 60).forEach((h, k) => (o[pre + (k + 1)] = vfrom(C, h, 1.09)));
  return o;
};
/** t = migration progress of Mb1 (Cb → Ca) */
function skel(sa: number, sb: number, t: number, dCO: number): Pos {
  const p: Pos = { Ca: CA, Cb: [0, 0, 0] };
  const M1 = vfrom(CA, maDir(sa, 1), 1.53);
  const M2 = vfrom(CA, maDir(sa, -1), 1.53);
  p.Ma1 = M1;
  p.Ma2 = M2;
  Object.assign(p, methyl(M1, maDir(sa, 1), 'Ha1'), methyl(M2, maDir(sa, -1), 'Ha2'));
  const onB = vfrom([0, 0, 0], [1 / 3, -0.943, 0], 1.53);
  const onA = vfrom(CA, [-1 / 3, -0.943, 0], 1.53);
  const bridge = vadd(vlerp(CA, [0, 0, 0], 0.5), [0, -1.6, 0]);
  p.Mb1 = t <= 0.5 ? vlerp(onB, bridge, t * 2) : vlerp(bridge, onA, (t - 0.5) * 2);
  tet3(vnorm(vsub(p.Mb1, vlerp([0, 0, 0], CA, t))), Z, 60).forEach((h, k) => (p['Hm' + (k + 1)] = vfrom(p.Mb1, h, 1.09)));
  p.Ob = vfrom([0, 0, 0], mbDir(sb, 1), dCO);
  p.Mb2 = vfrom([0, 0, 0], mbDir(sb, -1), 1.53);
  Object.assign(p, methyl(p.Mb2, mbDir(sb, -1), 'Hb2'));
  return p;
}
const HobAt = (p: Pos): Vec3 => vfrom(p.Ob, bent(vnorm(vsub(p.Cb, p.Ob)), [1, 0.4, 0], 112), 0.97);
/* hydroxyl on Ca: H points up-front; its free lone pair toward the back (protonation site) */
const OaR = vfrom(CA, dOa, 1.43);
const HaR = vfrom(OaR, bent(vnorm(vsub(CA, OaR)), Z, 108), 0.97);
const [l1, l2] = fill2(OaR, CA, HaR);
const lpA = l1[2] < l2[2] ? l1 : l2;
const h3o = (O: Vec3, toward: Vec3): Pos => {
  const u = vnorm(vsub(toward, O));
  const t = tet3(vnorm(vsub(O, toward)), Y, 0);
  return { O1: O, J1: vfrom(O, u, 0.98), J2: vfrom(O, t[0], 0.98), J3: vfrom(O, t[1], 0.98) };
};
const O1R = vfrom(OaR, lpA, 3.0);
const H3O = h3o(O1R, OaR);
const W1after = { O1: O1R, J2: H3O.J2, J3: H3O.J3 };
/* the departing water (Oa, Ha, J1) */
const waterOa = (O: Vec3): Pos => ({ Oa: O, Ha: vadd(O, vsub(HaR, OaR)), J1: vfrom(O, lpA, 0.98) });
const p0 = skel(1, 1, 0, 1.43);
const p3 = skel(0, 1, 0, 1.43);
const p5 = skel(-1, 0, 1, 1.28);
const p7 = skel(-1, 0, 1, 1.22);
const HobR = HobAt(p0);
const HobI3 = HobAt(p5);
const dHob = vnorm(vsub(HobI3, p5.Ob));
const OaNear = vfrom(HobI3, dHob, 1.72);
const OaUp: Vec3 = [-0.6, 3.3, 1.7];
const F: Pos[] = [
  { ...p0, Oa: OaR, Ha: HaR, Hob: HobR, ...H3O, J1: vfrom(O1R, vnorm(vsub(OaR, O1R)), 0.98) },
  { ...p0, Oa: OaR, Ha: HaR, Hob: HobR, ...W1after, J1: vfrom(OaR, lpA, 1.25) },
  { ...p0, ...waterOa(OaR), Hob: HobR, ...W1after },
  { ...skel(0.45, 1, 0, 1.43), ...waterOa(vfrom(CA, dOa, 2.1)), Hob: HobR, ...W1after },
  { ...p3, ...waterOa(OaUp), Hob: HobAt(p3), ...W1after },
  { ...skel(-0.2, 0.5, 0.5, 1.35), ...waterOa(OaUp), Hob: HobAt(skel(-0.2, 0.5, 0.5, 1.35)), ...W1after },
  { ...p5, ...waterOa(OaUp), Hob: HobI3, ...W1after },
  { ...p5, ...waterOa(OaNear), Hob: HobI3, ...W1after },
  { ...p5, ...waterOa(vfrom(HobI3, dHob, 1.47)), Hob: vfrom(p5.Ob, dHob, 1.25), ...W1after },
  { ...p7, ...waterOa(vfrom(HobI3, dHob, 2.0)), Hob: vfrom(p5.Ob, dHob, 2.0), ...W1after },
];

const rx: Reaction = {
  id: 'pinacol',
  module: 'rearrangement',
  netCharge: 1,
  equation: '(CH₃)₂C(OH)C(OH)(CH₃)₂ —H₂SO₄→ (CH₃)₃C–CO–CH₃（频哪酮）+ H₂O',
  view: { target: [-0.8, 0.6, 0], dir: [0.3, 0.3, 1], dist: 18 },
  atoms: [
    { id: 'Ca', el: 'C' }, { id: 'Cb', el: 'C' }, ...['Ma1', 'Ma2', 'Mb1', 'Mb2'].map((id) => ({ id, el: 'C' })),
    ...['Ha1', 'Ha2', 'Hm', 'Hb2'].flatMap((pre) => [1, 2, 3].map((k) => ({ id: pre + k, el: 'H' }))),
    { id: 'Oa', el: 'O' }, { id: 'Ha', el: 'H' }, { id: 'Ob', el: 'O' }, { id: 'Hob', el: 'H' },
    { id: 'O1', el: 'O' }, { id: 'J1', el: 'H' }, { id: 'J2', el: 'H' }, { id: 'J3', el: 'H' },
  ],
  bonds: [
    { a: 'Ca', b: 'Cb', o: 1 }, { a: 'Ca', b: 'Ma1', o: 1 }, { a: 'Ca', b: 'Ma2', o: 1 }, { a: 'Cb', b: 'Mb1', o: 1 }, { a: 'Cb', b: 'Mb2', o: 1 }, { a: 'Ca', b: 'Mb1', o: 0 },
    ...[1, 2, 3].flatMap((k) => [{ a: 'Ma1', b: 'Ha1' + k, o: 1 }, { a: 'Ma2', b: 'Ha2' + k, o: 1 }, { a: 'Mb1', b: 'Hm' + k, o: 1 }, { a: 'Mb2', b: 'Hb2' + k, o: 1 }]),
    { a: 'Ca', b: 'Oa', o: 1 }, { a: 'Oa', b: 'Ha', o: 1 }, { a: 'Cb', b: 'Ob', o: 1 }, { a: 'Ob', b: 'Hob', o: 1 },
    { a: 'O1', b: 'J1', o: 1 }, { a: 'O1', b: 'J2', o: 1 }, { a: 'O1', b: 'J3', o: 1 }, { a: 'Oa', b: 'J1', o: 0 }, { a: 'Oa', b: 'Hob', o: 0 },
  ],
  lps: [
    { id: 'oa1', atom: 'Oa', toward: 'J1' }, { id: 'oa2', atom: 'Oa', tet: ['Ca', 'Ha'], k: 0 }, { id: 'oaC', atom: 'Oa', toward: 'Ca', on: 0 },
    { id: 'ob1', atom: 'Ob', tet: ['Cb', 'Hob'], k: 0 }, { id: 'ob2', atom: 'Ob', tet: ['Cb', 'Hob'], k: 1 }, { id: 'obH', atom: 'Ob', toward: 'Hob', on: 0 },
    { id: 'o1a', atom: 'O1', opp: ['J1', 'J2', 'J3'] }, { id: 'o1b', atom: 'O1', toward: 'J1', on: 0 },
  ],
  orbitals: [
    {
      id: 'mig',
      lobes: [
        { at: 'Ca', dir: [0, 1, 0], len: 1.05, w: 0.64, ph: -1 }, { at: 'Ca', dir: [0, -1, 0], len: 1.05, w: 0.64, ph: 1 },
        { between: ['Cb', 'Mb1'], w: 0.48, ph: 1 }, { at: 'Ob', dir: [0, -1, 0], len: 0.6, w: 0.42, ph: 1 }, { at: 'Ob', dir: [0, 1, 0], len: 0.6, w: 0.42, ph: -1 },
      ],
    },
  ],
  arrows: [
    { id: 'p1', from: { lp: 'oa1' }, to: { atom: 'J1' } },
    { id: 'p2', from: { bond: ['O1', 'J1'] }, to: { atom: 'O1' }, bend: 0.4 },
    { id: 'l1', from: { bond: ['Ca', 'Oa'] }, to: { atom: 'Oa' }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'm1', from: { bond: ['Cb', 'Mb1'] }, to: { bond: ['Ca', 'Mb1'] }, side: [0, 0, 1], bend: 0.5 },
    { id: 'm2', from: { lp: 'ob2' }, to: { bond: ['Cb', 'Ob'] }, side: [1, 0, 0], bend: 0.4 },
    { id: 'd1', from: { lp: 'oa2' }, to: { atom: 'Hob' } },
    { id: 'd2', from: { bond: ['Ob', 'Hob'] }, to: { atom: 'Ob' }, bend: 0.4 },
  ],
  keyframes: [
    {
      title: '频哪醇 + H₃O⁺（Reactants）', pos: F[0], q: { O1: '+' }, arrows: ['p1', 'p2'], ep: 0,
      text: '频哪醇（2,3-二甲基-2,3-丁二醇）在酸中先把一个 OH 质子化（两个 OH 等价）。',
    },
    {
      title: '过渡态 1（TS1‡）', ts: true, pos: F[1], bonds: { 'Oa-J1': 0.5, 'O1-J1': 0.5 }, lp: { oa1: 0.5, o1b: 0.5 }, q: { Oa: 'δ+', O1: 'δ+' }, arrows: ['p1', 'p2'], ep: 0.08,
      text: '质子转移。',
    },
    {
      title: '质子化的二醇（–OH₂⁺）', pos: F[2], bonds: { 'Oa-J1': 1, 'O1-J1': 0 }, lp: { oa1: 0, o1b: 1 }, lpSpec: { o1a: { tet: ['J2', 'J3'], k: 0 }, o1b: { tet: ['J2', 'J3'], k: 1 } }, q: { Oa: '+' }, arrows: ['l1'], ep: 0.16,
      text: 'H₂O 离去，生成叔碳正离子。',
    },
    {
      title: '过渡态 2（TS2‡，失水，决速步）', ts: true, pos: F[3], bonds: { 'Ca-Oa': 0.5 }, lp: { oaC: 0.5 }, lpSpec: { o1a: { tet: ['J2', 'J3'], k: 0 }, o1b: { tet: ['J2', 'J3'], k: 1 } }, q: { Ca: 'δ+', Oa: 'δ+' }, arrows: ['l1'], ep: 0.28,
      text: '一般认为失水生成碳正离子是决速步。',
    },
    {
      title: '叔碳正离子（3° carbocation）', pos: F[4], bonds: { 'Ca-Oa': 0 }, lp: { oaC: 1 }, lpSpec: { o1a: { tet: ['J2', 'J3'], k: 0 }, o1b: { tet: ['J2', 'J3'], k: 1 }, oaC: { away: 'Ha' } }, q: { Ca: '+' }, exceptions: { Ca: 'carbocation' }, arrows: ['m1', 'm2'], orbs: ['mig'], ep: 0.42,
      text: '相邻碳上的甲基带着电子对迁移到正电荷中心；推动力是迁移后正电荷落到连着 OH 的碳上，被 O 的孤对电子稳定（氧鎓离子，C=O⁺H）。',
      orb: '空 p 轨道与相邻的 Cb–CH₃ σ 键平行，甲基沿 σ 键电子对迁移；随后 O 的孤对电子与 Cb 上新出现的空 p 轨道重叠成 C=O π 键。',
    },
    {
      title: '过渡态 3（TS3‡，1,2-甲基迁移）', ts: true, pos: F[5], bonds: { 'Cb-Mb1': 0.5, 'Ca-Mb1': 0.5, 'Cb-Ob': 1.5 }, lp: { ob2: 0.5 }, lpSpec: { o1a: { tet: ['J2', 'J3'], k: 0 }, o1b: { tet: ['J2', 'J3'], k: 1 }, oaC: { away: 'Ha' } }, q: { Ca: 'δ+', Ob: 'δ+' }, arrows: ['m1', 'm2'], orbs: ['mig'], ep: 0.55,
      text: '甲基桥连两个碳（三中心两电子），构型保持。',
    },
    {
      title: '质子化的酮（Oxocarbenium）', pos: F[6], bonds: { 'Cb-Mb1': 0, 'Ca-Mb1': 1, 'Cb-Ob': 2 }, lp: { ob2: 0 }, lpSpec: { o1a: { tet: ['J2', 'J3'], k: 0 }, o1b: { tet: ['J2', 'J3'], k: 1 }, oaC: { away: 'Ha' }, ob1: { away: 'Cb', ang: 60, az: 0, ref: 'Mb2' } }, q: { Ob: '+' }, ep: 0.66,
      text: '得到质子化的频哪酮。离去的那分子水（或其他碱）夺取 O–H 质子。',
    },
    {
      title: '水接近 O–H', pos: F[7], lpSpec: { o1a: { tet: ['J2', 'J3'], k: 0 }, o1b: { tet: ['J2', 'J3'], k: 1 }, oaC: { opp: ['Ha', 'J1', 'Hob'] }, oa2: { toward: 'Hob' }, ob1: { away: 'Cb', ang: 60, az: 0, ref: 'Mb2' } }, q: { Ob: '+' }, arrows: ['d1', 'd2'], ep: 0.74,
      text: '质子转移。',
    },
    {
      title: '过渡态 4（TS4‡）', ts: true, pos: F[8], bonds: { 'Ob-Hob': 0.5, 'Oa-Hob': 0.5 }, lp: { oa2: 0.5, obH: 0.5 }, lpSpec: { o1a: { tet: ['J2', 'J3'], k: 0 }, o1b: { tet: ['J2', 'J3'], k: 1 }, oaC: { opp: ['Ha', 'J1', 'Hob'] }, oa2: { toward: 'Hob' }, ob1: { away: 'Cb', ang: 60, az: 0, ref: 'Mb2' } }, q: { Ob: 'δ+', Oa: 'δ+' }, arrows: ['d1', 'd2'], ep: 0.84,
      text: '质子从羰基氧转移给水。',
    },
    {
      title: '频哪酮 + H₃O⁺（Pinacolone）', pos: F[9], bonds: { 'Ob-Hob': 0, 'Oa-Hob': 1 }, lp: { oa2: 0, obH: 1 }, lpSpec: { o1a: { tet: ['J2', 'J3'], k: 0 }, o1b: { tet: ['J2', 'J3'], k: 1 }, oaC: { opp: ['Ha', 'J1', 'Hob'] }, ob1: { away: 'Cb', ang: 60, az: 0, ref: 'Mb2' }, obH: { away: 'Cb', ang: 60, az: 180, ref: 'Mb2' } }, q: { Oa: '+' }, ep: 1,
      text: '得到频哪酮（3,3-二甲基-2-丁酮）：一个甲基从一个碳迁移到另一个碳，骨架重排；H⁺ 再生。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.35, type: 'R', label: '频哪醇' },
      { id: 'TS1', x: 0.08, E: 0.45, type: 'TS', label: '‡' },
      { id: 'I1', x: 0.16, E: 0.42, type: 'I', label: '–OH₂⁺' },
      { id: 'TS2', x: 0.28, E: 0.85, type: 'TS', label: 'TS2‡（决速）' },
      { id: 'I2', x: 0.42, E: 0.66, type: 'I', label: '碳正离子' },
      { id: 'TS3', x: 0.55, E: 0.72, type: 'TS', label: 'TS3‡（迁移）' },
      { id: 'I3', x: 0.66, E: 0.35, type: 'I', label: 'C=OH⁺' },
      { id: 'TS4', x: 0.84, E: 0.42, type: 'TS', label: '‡' },
      { id: 'P', x: 1, E: 0.15, type: 'P', label: '频哪酮' },
    ],
  },
  factors: [
    {
      id: 'mig', label: '迁移能力（Migratory aptitude）', def: 0,
      options: [
        { label: 'CH₃（本例）', text: '对称的频哪醇只有甲基可迁移。' },
        { label: '不对称二醇（芳基 / 烷基 / H）', dE: { TS3: -0.08 }, text: '先离去的是能形成更稳定碳正离子的那个 OH；迁移能力大致为 H ≈ 芳基 > 烷基（随体系变化，待核实）（示意）。' },
      ],
    },
    {
      id: 'variant', label: '相关反应（Related）', def: 0,
      options: [
        { label: '频哪醇重排（本例）', text: '二醇 → 酮。' },
        { label: '半频哪醇重排（Tiffeneau–Demjanov）', text: '用重氮离子代替 OH₂⁺ 作离去基团，可在温和条件下扩环。', jump: 'tiffeneau-demjanov' },
        { label: 'Wagner–Meerwein 重排', text: '同样的 1,2-迁移，但推动力只来自碳正离子级数提高。', jump: 'wagner-meerwein' },
      ],
    },
  ],
  caveats: ['离去的水作为碱夺取 O–H 质子只是一种表示；实际可以是溶剂中任何碱（H₂O、HSO₄⁻）。'],
};
export default rx;
