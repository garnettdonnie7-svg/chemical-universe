import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, fill1, fill2, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { beckmannRing } from './beckmann.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
/* tunables (found by clash scans) */
const ACYL_PERP: Vec3 = [0, 1, 0];
const HP_UP = 1;
const AC_DIST = 2.6;
/*
 * Cyclohexanone (ring in the xz plane, C1 at +x) + peracetic acid (stands in for mCPBA).
 * Ring coordinates and hydrogens are shared with the Beckmann rearrangement: ring(0) = six-membered ring,
 * ring(1) = seven-membered ring with the inserted atom (here the peroxide O, Oa) between C1 and C2.
 */
const R6 = beckmannRing(0);
const R7 = beckmannRing(1);
const R7_OA = R7.N;
const strip = (p: Pos): Pos => {
  const o = { ...p };
  delete o.N;
  return o;
};
const C1 = R6.C1;
/* Criegee intermediate: OOAc axial (up), OH equatorial (down / out) */
const [f1, f2] = fill2(C1, R6.C2, R6.C6);
const dUp = f1[1] > f2[1] ? f1 : f2;
const dDn = f1[1] > f2[1] ? f2 : f1;
const OaC = vfrom(C1, dUp, 1.43);
/* Ob anti-periplanar to C1–C2 */
const back = vnorm(vsub(C1, OaC));
const c2 = vsub(R6.C2, C1);
const awayC2 = vnorm(vmul(vsub(c2, vmul(back, vdot(c2, back))), -1));
const ObC = vfrom(OaC, bent(back, awayC2, 107), 1.47);
const CpC = vfrom(ObC, bent(vnorm(vsub(OaC, ObC)), ACYL_PERP, 112), 1.36);
const OcC = vfrom(CpC, bent(vnorm(vsub(ObC, CpC)), vsub(OaC, ObC), 123), 1.21);
const dCq = fill1(CpC, ObC, OcC);
const CqC = vfrom(CpC, dCq, 1.5);
const tq = tet3(dCq, Y, 0);
const ACYL: Pos = { Ob: ObC, Cp: CpC, Oc: OcC, Cq: CqC, Hq1: vfrom(CqC, tq[0], 1.09), Hq2: vfrom(CqC, tq[1], 1.09), Hq3: vfrom(CqC, tq[2], 1.09) };
const shift = (p: Pos, d: Vec3): Pos => {
  const o: Pos = {};
  for (const k in p) o[k] = vadd(p[k], d);
  return o;
};
/* ketone O in the ring plane; in the Criegee intermediate it is the equatorial OH */
const OkR = vfrom(C1, [1, 0, 0], 1.22);
const OkC = vfrom(C1, dDn, 1.41);
const dHpC = bent(vnorm(vsub(C1, OkC)), [0, 0, 1], 108);
const F: Pos[] = [];
/* peracid above C1, its O–H pointing at the carbonyl O */
const up = (r: number) => shift(ACYL, vmul(dUp, r - 1.43));
const OaAt = (r: number) => vfrom(C1, dUp, r);
const toOk = (r: number) => vnorm(vsub(OkR, OaAt(r)));
F.push({ ...strip(R6), Ok: OkR, Oa: OaAt(3.0), Hp: vfrom(OaAt(3.0), toOk(3.0), 0.98), ...up(3.0) });
F.push({ ...strip(R6), Ok: OkR, Oa: OaAt(3.0), Hp: vlerp(OaAt(3.0), OkR, 0.5), ...up(3.0) });
/* ion pair: protonated ketone + peroxyacetate */
const dHpR = bent(vnorm(vsub(C1, OkR)), [0, HP_UP, 0.3], 115);
F.push({ ...strip(R6), Ok: OkR, Oa: OaAt(2.85), Hp: vfrom(OkR, dHpR, 0.98), ...up(2.85) });
/* TS2 addition */
const OkT2 = vfrom(C1, vnorm(vlerp([1, 0, 0], dDn, 0.4)), 1.3);
F.push({ ...strip(R6), Ok: OkT2, Oa: OaAt(2.0), Hp: vfrom(OkT2, vnorm(vlerp(dHpR, dHpC, 0.4)), 0.98), ...up(2.0) });
/* Criegee intermediate */
F.push({ ...strip(R6), Ok: OkC, Oa: OaC, Hp: vfrom(OkC, dHpC, 0.98), ...ACYL });
/* protonated lactone + acetate (H-bonded to the O–H) */
const out7 = fill1(R7.C1, R7_OA, R7.C6);
const Ok3 = vfrom(R7.C1, out7, 1.27);
const dHp3 = bent(vnorm(vsub(R7.C1, Ok3)), [0, HP_UP, 0.3], 115);
const Hp3 = vfrom(Ok3, dHp3, 0.99);
const Ob3 = vfrom(Ok3, dHp3, AC_DIST);
const AC3 = shift(ACYL, vsub(Ob3, ObC));
/* TS3 migration: ring half-way, C2 (with its H) pulled toward the C1–Oa midpoint */
const T = beckmannRing(0.5);
const OaT = vlerp(OaC, R7_OA, 0.5);
const pull = vmul(vsub(vlerp(T.C1, OaT, 0.5), T.C2), 0.3);
const T3: Pos = { ...strip(T), C2: vadd(T.C2, pull), H2a: vadd(T.H2a, pull), H2b: vadd(T.H2b, pull) };
const OkT3 = vlerp(OkC, Ok3, 0.5);
F.push({ ...T3, Oa: OaT, Ok: OkT3, Hp: vfrom(OkT3, vnorm(vlerp(dHpC, dHp3, 0.5)), 0.98), ...shift(ACYL, vmul(vsub(Ob3, ObC), 0.5)) });
F.push({ ...strip(R7), Oa: R7_OA, Ok: Ok3, Hp: Hp3, ...AC3 });
/* TS4 / product: acetate takes the proton */
const Ok5 = vfrom(R7.C1, out7, 1.23);
F.push({ ...strip(R7), Oa: R7_OA, Ok: Ok5, Hp: vlerp(Ok5, Ob3, 0.5), ...AC3 });
F.push({ ...strip(R7), Oa: R7_OA, Ok: Ok5, Hp: vfrom(Ob3, vnorm(vsub(Ok5, Ob3)), 0.98), ...shift(AC3, vmul(dHp3, 0.5)) });
F[8].Hp = vfrom(F[8].Ob, vnorm(vsub(Ok5, F[8].Ob)), 0.98);

const rx: Reaction = {
  id: 'baeyer-villiger',
  module: 'rearrangement',
  netCharge: 0,
  equation: '环己酮 + RCO₃H → ε-己内酯 + RCO₂H（图中用过乙酸代替 mCPBA）',
  view: { target: [1.5, 0.8, 0.4], dir: [0.35, 0.6, 1], dist: 20 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6'].map((id) => ({ id, el: 'C' })),
    ...['H2a', 'H2b', 'H3a', 'H3b', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b'].map((id) => ({ id, el: 'H' })),
    { id: 'Ok', el: 'O' }, { id: 'Hp', el: 'H' }, { id: 'Oa', el: 'O' }, { id: 'Ob', el: 'O' }, { id: 'Cp', el: 'C' }, { id: 'Oc', el: 'O' },
    { id: 'Cq', el: 'C' }, { id: 'Hq1', el: 'H' }, { id: 'Hq2', el: 'H' }, { id: 'Hq3', el: 'H' },
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
    ...['2', '3', '4', '5', '6'].flatMap((k) => [{ a: 'C' + k, b: 'H' + k + 'a', o: 1 }, { a: 'C' + k, b: 'H' + k + 'b', o: 1 }]),
    { a: 'C1', b: 'Ok', o: 2 }, { a: 'Oa', b: 'Hp', o: 1 }, { a: 'Ok', b: 'Hp', o: 0 }, { a: 'Ob', b: 'Hp', o: 0 },
    { a: 'C1', b: 'Oa', o: 0 }, { a: 'Oa', b: 'C2', o: 0 }, { a: 'Oa', b: 'Ob', o: 1 }, { a: 'Ob', b: 'Cp', o: 1 }, { a: 'Cp', b: 'Oc', o: 2 }, { a: 'Cp', b: 'Cq', o: 1 },
    { a: 'Cq', b: 'Hq1', o: 1 }, { a: 'Cq', b: 'Hq2', o: 1 }, { a: 'Cq', b: 'Hq3', o: 1 },
  ],
  lps: [
    { id: 'ok1', atom: 'Ok', away: 'C1', ang: 60, az: 180, ref: 'Hp' }, { id: 'okH', atom: 'Ok', toward: 'Hp' }, { id: 'okP', atom: 'Ok', dir: [0, -1, 0], on: 0 },
    { id: 'oa1', atom: 'Oa', tet: ['Ob', 'Hp'], k: 0 }, { id: 'oa2', atom: 'Oa', tet: ['Ob', 'Hp'], k: 1 }, { id: 'oaH', atom: 'Oa', toward: 'C1', on: 0 },
    { id: 'ob1', atom: 'Ob', tet: ['Oa', 'Cp'], k: 0 }, { id: 'ob2', atom: 'Ob', tet: ['Oa', 'Cp'], k: 1 }, { id: 'obL', atom: 'Ob', toward: 'Hp', on: 0 },
    { id: 'oc1', atom: 'Oc', away: 'Cp', ang: 60, az: 0, ref: 'Ob' }, { id: 'oc2', atom: 'Oc', away: 'Cp', ang: 60, az: 180, ref: 'Ob' },
  ],
  orbitals: [
    {
      id: 'add',
      lobes: [
        { at: 'Oa', toward: 'C1', len: 0.85, w: 0.52, ph: 1 }, { at: 'C1', dir: [0, 1, 0], len: 1.0, w: 0.6, ph: 1 }, { at: 'C1', dir: [0, -1, 0], len: 1.0, w: 0.6, ph: -1 },
        { at: 'Ok', dir: [0, 1, 0], len: 0.55, w: 0.42, ph: -1 }, { at: 'Ok', dir: [0, -1, 0], len: 0.55, w: 0.42, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'Ok'], f: 0.55, r: 0.6 }],
    },
    {
      id: 'mig',
      lobes: [{ between: ['C1', 'C2'], w: 0.5, ph: 1 }, { at: 'Oa', away: 'Ob', len: 0.8, w: 0.5, ph: 1 }, { at: 'Ob', away: 'Oa', len: 0.55, w: 0.42, ph: -1 }],
      nodes: [{ between: ['Oa', 'Ob'], f: 0.5, r: 0.55 }],
    },
  ],
  arrows: [
    { id: 's1', from: { lp: 'okH' }, to: { atom: 'Hp' } },
    { id: 's2', from: { bond: ['Oa', 'Hp'] }, to: { atom: 'Oa' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'a1', from: { lp: 'oaH' }, to: { atom: 'C1' } },
    { id: 'a2', from: { bond: ['C1', 'Ok'] }, to: { atom: 'Ok' }, side: [0, -1, 0], bend: 0.4 },
    { id: 'm0', from: { lp: 'okP' }, to: { bond: ['C1', 'Ok'] }, side: [0, -1, 0], bend: 0.4 },
    { id: 'm1', from: { bond: ['C1', 'C2'] }, to: { bond: ['Oa', 'C2'] }, side: [-1, 0, 0], bend: 0.5 },
    { id: 'm2', from: { bond: ['Oa', 'Ob'] }, to: { atom: 'Ob' }, side: [0, 1, 0], bend: 0.4 },
    { id: 'd1', from: { lp: 'obL' }, to: { atom: 'Hp' } },
    { id: 'd2', from: { bond: ['Ok', 'Hp'] }, to: { atom: 'Ok' }, side: [1, 0, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '环己酮 + 过氧酸（Reactants）', pos: F[0], arrows: ['s1', 's2'], ep: 0,
      text: '过氧酸先把质子交给羰基 O（酸催化活化 C=O），随后过氧酸根进攻羰基碳。实际中常由体系中的羧酸催化，加成与质子转移也可能协同（细节待核实）。',
    },
    {
      title: '过渡态 1（TS1‡，质子转移）', ts: true, pos: F[1], bonds: { 'Oa-Hp': 0.5, 'Ok-Hp': 0.5 }, lp: { okH: 0.5, oaH: 0.5 }, q: { Ok: 'δ+', Oa: 'δ−' }, arrows: ['s1', 's2'], ep: 0.1,
      text: '质子转移。',
    },
    {
      title: '质子化的酮 + 过氧乙酸根', pos: F[2], bonds: { 'Oa-Hp': 0, 'Ok-Hp': 1 }, lp: { okH: 0, oaH: 1 }, lpSpec: { oa1: { away: 'Ob', ang: 70.5, az: 120, ref: 'C1' }, oa2: { away: 'Ob', ang: 70.5, az: 240, ref: 'C1' } }, q: { Ok: '+', Oa: '−' }, arrows: ['a1', 'a2'], orbs: ['add'], ep: 0.2,
      text: '过氧酸根的末端 O 进攻活化的羰基碳。',
      orb: '过氧酸根 O 的孤对电子（HOMO）与 C=O⁺H 的 π*（LUMO）在碳上的大叶同相重叠，从环的上方进攻。',
    },
    {
      title: '过渡态 2（TS2‡，加成）', ts: true, pos: F[3], bonds: { 'C1-Oa': 0.5, 'C1-Ok': 1.5 }, lp: { oaH: 0.5, okP: 0.5 }, lpSpec: { oa1: { away: 'Ob', ang: 70.5, az: 120, ref: 'C1' }, oa2: { away: 'Ob', ang: 70.5, az: 240, ref: 'C1' } }, q: { Ok: 'δ+', Oa: 'δ−' }, arrows: ['a1', 'a2'], orbs: ['add'], ep: 0.3,
      text: '亲核加成。',
    },
    {
      title: 'Criegee 中间体', pos: F[4], bonds: { 'C1-Oa': 1, 'C1-Ok': 1 }, lp: { oaH: 0, okP: 1 }, lpSpec: { oa1: { tet: ['C1', 'Ob'], k: 0 }, oa2: { tet: ['C1', 'Ob'], k: 1 }, ok1: { tet: ['C1', 'Hp'], k: 0 }, okP: { tet: ['C1', 'Hp'], k: 1 } }, arrows: ['m0', 'm1', 'm2'], orbs: ['mig'], ep: 0.42,
      text: '四面体的 Criegee 中间体。与 O–O 键反式共平面的 C1–C2 键迁移到 Oa 上，同时羧酸根离去；OH 的孤对电子推动形成 C=O⁺H。',
      orb: 'C1–C2 σ 键与 O–O σ*（弱键，LUMO 低）反式共平面：C2 带着电子对从背面进入 Oa，O–O 键断裂。',
    },
    {
      title: '过渡态 3（TS3‡，迁移，决速步）', ts: true, pos: F[5], bonds: { 'C1-C2': 0.5, 'Oa-C2': 0.5, 'Oa-Ob': 0.5, 'C1-Ok': 1.5 }, lp: { okP: 0.5, obL: 0.5 }, lpSpec: { oa1: { tet: ['C1', 'Ob'], k: 0 }, oa2: { tet: ['C1', 'Ob'], k: 1 }, ok1: { tet: ['C1', 'Hp'], k: 0 }, okP: { tet: ['C1', 'Hp'], k: 1 } }, q: { Ok: 'δ+', Ob: 'δ−' }, arrows: ['m0', 'm1', 'm2'], orbs: ['mig'], ep: 0.55,
      text: '迁移碳的构型保持。迁移能力：叔烷基 > 仲烷基 ≈ 环己基 ≈ 苯基 > 伯烷基 > 甲基——能更好地稳定迁移过渡态正电荷的基团优先迁移。',
    },
    {
      title: '质子化的内酯 + 乙酸根', pos: F[6], bonds: { 'C1-C2': 0, 'Oa-C2': 1, 'Oa-Ob': 0, 'C1-Ok': 2 }, lp: { okP: 0, obL: 1 }, lpSpec: { oa1: { tet: ['C1', 'C2'], k: 0 }, oa2: { tet: ['C1', 'C2'], k: 1 }, ok1: { away: 'C1', ang: 60, az: 180, ref: 'Hp' }, ob1: { away: 'Cp', ang: 70.5, az: 120, ref: 'Hp' }, ob2: { away: 'Cp', ang: 70.5, az: 240, ref: 'Hp' } }, q: { Ok: '+', Ob: '−' }, arrows: ['d1', 'd2'], ep: 0.7,
      text: 'O 插入 C1 与 C2 之间：六元环酮变成七元环内酯。乙酸根夺回 O–H 质子（也可能与迁移同步发生）。',
    },
    {
      title: '过渡态 4（TS4‡，去质子）', ts: true, pos: F[7], bonds: { 'Ok-Hp': 0.5, 'Ob-Hp': 0.5 }, lp: { obL: 0.5, okH: 0.5 }, lpSpec: { oa1: { tet: ['C1', 'C2'], k: 0 }, oa2: { tet: ['C1', 'C2'], k: 1 }, ok1: { away: 'C1', ang: 60, az: 180, ref: 'Hp' }, ob1: { away: 'Cp', ang: 70.5, az: 120, ref: 'Hp' }, ob2: { away: 'Cp', ang: 70.5, az: 240, ref: 'Hp' } }, q: { Ok: 'δ+', Ob: 'δ−' }, arrows: ['d1', 'd2'], ep: 0.82,
      text: '质子转移。',
    },
    {
      title: 'ε-己内酯 + 乙酸（Product）', pos: F[8], bonds: { 'Ok-Hp': 0, 'Ob-Hp': 1 }, lp: { obL: 0, okH: 1 }, lpSpec: { oa1: { tet: ['C1', 'C2'], k: 0 }, oa2: { tet: ['C1', 'C2'], k: 1 }, ok1: { away: 'C1', ang: 60, az: 0, ref: 'C6' }, okH: { away: 'C1', ang: 60, az: 180, ref: 'C6' }, ob1: { tet: ['Cp', 'Hp'], k: 0 }, ob2: { tet: ['Cp', 'Hp'], k: 1 } }, ep: 1,
      text: '得到 ε-己内酯（七元环内酯）。整个过程相当于在 C1 与迁移碳之间插入一个氧原子，迁移碳构型保持。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '酮 + 过氧酸' },
      { id: 'TS1', x: 0.1, E: 0.66, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.2, E: 0.62, type: 'I', label: '离子对' },
      { id: 'TS2', x: 0.3, E: 0.7, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.42, E: 0.45, type: 'I', label: 'Criegee 中间体' },
      { id: 'TS3', x: 0.55, E: 0.88, type: 'TS', label: 'TS3‡（迁移，决速）' },
      { id: 'I3', x: 0.7, E: 0.25, type: 'I', label: '质子化内酯' },
      { id: 'TS4', x: 0.82, E: 0.3, type: 'TS', label: 'TS4‡' },
      { id: 'P', x: 1, E: 0.05, type: 'P', label: '内酯 + 乙酸' },
    ],
  },
  factors: [
    {
      id: 'apt', label: '迁移能力（Migratory aptitude）', def: 0,
      options: [
        { label: '对称环酮（本例）', text: '两个 α-碳等价。' },
        { label: '不对称酮（如 2-甲基环己酮）', dE: { TS3: -0.06 }, text: '取代较多的那个 α-碳迁移：O 插入到羰基碳与取代较多的碳之间，得到 7-甲基-2-氧杂环庚酮（取代基在与 O 相连的碳上，示意）。' },
        { label: '甲基酮（如苯乙酮）', text: '苯基比甲基更易迁移：得到乙酸苯酯。' },
        { label: '醛', text: 'H 迁移能力最强，一般得到羧酸。' },
      ],
    },
    {
      id: 'ox', label: '氧化剂（Oxidant）', def: 0,
      options: [
        { label: 'mCPBA / 过乙酸（本例）', text: '常用的过氧酸。' },
        { label: 'CF₃CO₃H', dE: { TS3: -0.1 }, text: '离去基团 CF₃CO₂⁻ 更好，反应更快（示意）。' },
        { label: 'H₂O₂ + Lewis 酸 / 酶（BVMO）', text: '也可实现 Baeyer–Villiger 氧化；酶催化可用于不对称合成。' },
      ],
    },
    {
      id: 'stereo', label: '立体化学（Stereochemistry）', def: 0,
      options: [
        { label: '迁移碳构型保持', text: '手性的迁移碳迁移后构型不变：迁移在同一面完成，没有游离碳正离子。' },
      ],
    },
  ],
  caveats: [
    '用过乙酸代替 mCPBA，原子更少，机理相同。',
    '前两步画成“先质子转移、再加成”；常见写法还有酸催化加成、加成与质子转移协同等（待核实）。七元环几何与 Beckmann 重排共用，键角为示意。',
  ],
};
export default rx;
