import type { Keyframe, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { lerp, rotZ, tet3, vdot, vfrom, vlerp, vnorm, vsub } from '../../../engine/geom.ts';
import { ALLYL, lp3, lp3Spec } from '../helpers.ts';

/*
 * Atom ids follow the ALLYL kit (C1=C2–C3–C4 zigzag in the xy plane, π normal z). Butadiene numbering used in
 * the text: butadiene C1 = id C4 (protonated), C2 = id C3, C3 = id C2, C4 = id C1. The proton from HBr is H41.
 */
type Pos = Record<string, Vec3>;
const A = ALLYL;
const Z: Vec3 = [0, 0, 1];

/** butadiene / its protonation: C4 (id) goes from sp2 (m = 0) to a methyl (m = 1); H41 adds from +z */
function diene(L34: number, m: number, L12: number, L23: number): Pos {
  const G = A.build({ L1: L12, L3: L23, f1: 1, m1: 0, f3: 1, m3: 0 });
  const p = { ...G.p };
  const b = A.subs(A.dr, 1, 0, A.s3); // C3 substituent directions (C3 stays sp2)
  p.C4 = vfrom(p.C3, b.a, L34);
  const u = vnorm(vsub(p.C3, p.C4));
  const sp2 = [rotZ(u, 120), rotZ(u, -120)];
  // ALLYL.build puts H42 / H43 on tet3(b.a, z)[1] / [2]; pair each with the nearer sp2 direction
  const t = tet3(b.a, Z, 0);
  const [s42, s43] = vdot(t[1], sp2[0]) > vdot(t[1], sp2[1]) ? [sp2[0], sp2[1]] : [sp2[1], sp2[0]];
  p.H42 = vfrom(p.C4, vnorm(vlerp(s42, t[1], m)), 1.09);
  p.H43 = vfrom(p.C4, vnorm(vlerp(s43, t[2], m)), 1.09);
  return p;
}
const d0 = diene(1.34, 0, 1.34, 1.47);
const d1 = diene(1.42, 0.45, 1.36, 1.43);
const G2 = A.build({ L1: 1.39, L3: 1.39, f1: 1, m1: 0, f3: 1, m3: 0 });
const dH = vnorm([0.15, 0.1, 1]);
const allylCat: Pos = { ...G2.p };
const BrI: Vec3 = [0.3, 0.6, 3.6];
const P0: Pos = { ...d0, H41: vfrom(d0.C4, dH, 2.5), Br: vfrom(d0.C4, dH, 3.91) };
const P1: Pos = { ...d1, H41: vfrom(d1.C4, dH, 1.5), Br: vfrom(d1.C4, dH, 3.25) };
const P2: Pos = { ...allylCat, Br: BrI };
const ALLYL_CAT = { C1: 'carbocation' as const, C3: 'carbocation' as const };

/** v = 'k12' (Br⁻ attacks butadiene C2 = id C3: 1,2-adduct) or 't14' (attacks butadiene C4 = id C1: 1,4-adduct) */
function frames(v: 'k12' | 't14'): Keyframe[] {
  const k12 = v === 'k12';
  const T = k12 ? 'C3' : 'C1';
  const gT = (m: number) =>
    k12
      ? A.build({ L1: lerp(1.39, 1.34, m), L3: lerp(1.39, 1.5, m), f1: 1, m1: 0, f3: 1, m3: m })
      : A.build({ L1: lerp(1.39, 1.5, m), L3: lerp(1.39, 1.34, m), f1: 1, m1: m, f3: 1, m3: 0 });
  const G3 = gT(0.45);
  const G4 = gT(1);
  const X3 = k12 ? G3.X3 : G3.X1;
  const X4 = k12 ? G4.X3 : G4.X1;
  const P3: Pos = { ...G3.p, Br: vfrom(G3.p[T], X3, 2.55) };
  const P4: Pos = { ...G4.p, Br: vfrom(G4.p[T], X4, 1.97) };
  const bT: Record<string, number> = k12 ? { 'C3-Br': 0.5, 'C1-C2': 1.75, 'C2-C3': 1.25 } : { 'C1-Br': 0.5, 'C1-C2': 1.25, 'C2-C3': 1.75 };
  const bP: Record<string, number> = k12 ? { 'C3-Br': 1, 'C1-C2': 2, 'C2-C3': 1 } : { 'C1-Br': 1, 'C1-C2': 1, 'C2-C3': 2 };
  return [
    {
      title: '反应物（Reactants）', pos: P0, arrows: ['a1', 'a2'], orbs: ['psi2', 'sHBr'], ep: 0,
      text: '1,3-丁二烯（s-反式构象）与 HBr。质子加到末端碳 C1 上。',
      orb: '丁二烯的 HOMO（ψ₂）在两端碳 C1、C4 上系数最大，C2–C3 之间有一个节面；质子加到末端，σ*(H–Br) 的 H 端与 C1 的大叶同相重叠。',
    },
    {
      title: '过渡态 1（TS1‡，决速步）', ts: true, pos: P1, bonds: { 'C3-C4': 1.5, 'C4-H41': 0.5, 'H41-Br': 0.5 }, lp: { BrL4: 0.5 }, q: { '@allyl': 'δ+', Br: 'δ−' }, arrows: ['a1', 'a2'], orbs: ['psi2', 'sHBr'], ep: 0.2,
      text: '质子化末端碳，正电荷出现在 C2 上并立即与 C3=C4 共轭。这一步生成离子，是决速步。',
    },
    {
      title: '烯丙基正离子（Allyl cation）', pos: P2, bonds: { 'C3-C4': 1, 'C4-H41': 1, 'H41-Br': 0, 'C1-C2': 1.5, 'C2-C3': 1.5 }, lp: { BrL4: 1 }, lpSpec: { BrL4: { toward: T }, ...lp3Spec('Br', T, [1, 0, 0]) },
      q: { '@allyl': '+', C1: 'δ+', C3: 'δ+', Br: '−' }, exceptions: ALLYL_CAT, orbs: ['lumo'], arrows: [k12 ? 'n12' : 'n14'], ep: 0.4,
      text: '得到共振稳定的烯丙基正离子：CH₃–C⁺H–CH=CH₂ ↔ CH₃–CH=CH–C⁺H₂。正电荷分布在丁二烯的 C2 与 C4 上（图中两个 δ+），Br⁻ 可进攻任一端。',
      orb: '烯丙基正离子的 LUMO（ψ₂）在两端碳上有系数，中心碳处是节点，所以 Br⁻ 只进攻 C2 或 C4。',
    },
    {
      title: k12 ? '过渡态 2（TS2‡，进攻 C2）' : '过渡态 2（TS2‡，进攻 C4）', ts: true, pos: P3, bonds: bT, lp: { BrL4: 0.5 }, lpSpec: { BrL4: { toward: T }, ...lp3Spec('Br', T, [1, 0, 0]) },
      q: { '@allyl': 'δ+', Br: 'δ−' }, orbs: ['lumo'], arrows: [k12 ? 'n12' : 'n14'], ep: 0.55,
      text: k12
        ? 'Br⁻ 进攻 C2：C2 是仲碳，分到的正电荷较多，而且质子刚加在 C1 上时 Br⁻ 就在附近（离子对），所以这条路能垒较低、较快。'
        : 'Br⁻ 进攻 C4：伯碳一端正电荷较少、离 Br⁻ 也较远，能垒略高，但得到的产物更稳定。',
    },
    {
      title: k12 ? '1,2-加成产物（3-溴-1-丁烯）' : '1,4-加成产物（(E)-1-溴-2-丁烯）', pos: P4, bonds: bP, lp: { BrL4: 0 }, lpSpec: lp3Spec('Br', T, [1, 0, 0]), ep: 1,
      text: k12
        ? '3-溴-1-丁烯：末端单取代烯烃，热力学上较不稳定。低温下进攻不可逆，产物比例由能垒决定（动力学控制），以它为主。C2 为手性中心，产物外消旋。'
        : '1-溴-2-丁烯：内部二取代烯烃，更稳定。加热时 C–Br 键可重新离解成烯丙基正离子，两种产物互相转化，最终比例由产物稳定性决定（热力学控制），以它为主。',
    },
  ];
}
const profile = (v: 'k12' | 't14') => ({
  points: [
    { id: 'R', x: 0, E: 0.4, type: 'R' as const, label: '反应物' },
    { id: 'TS1', x: 0.2, E: 0.85, type: 'TS' as const, label: 'TS1‡（决速）' },
    { id: 'I', x: 0.4, E: 0.55, type: 'I' as const, label: '烯丙基正离子' },
    { id: 'TS2', x: 0.55, E: v === 'k12' ? 0.6 : 0.65, type: 'TS' as const, label: v === 'k12' ? 'TS2‡（1,2）' : 'TS2‡（1,4）' },
    { id: 'P', x: 1, E: v === 'k12' ? 0.18 : 0.08, type: 'P' as const, label: v === 'k12' ? '1,2-产物' : '1,4-产物' },
  ],
});
const body = (v: 'k12' | 't14'): Partial<ReactionBody> => ({ keyframes: frames(v), profile: profile(v) });

const atoms = [...A.atoms, { id: 'Br', el: 'Br' }];
const bonds = A.bonds(2, 1).map((b) => (b.a === 'C4' && b.b === 'H41' ? { ...b, o: 0 } : b));
bonds.push({ a: 'H41', b: 'Br', o: 1 }, { a: 'C3', b: 'Br', o: 0 }, { a: 'C1', b: 'Br', o: 0 });
// the diene starts with C1=C2 and C3=C4 double, C2–C3 single
const bonds0 = bonds.concat([{ a: 'C3', b: 'C4', o: 2, ref: 'C2' }]).filter((b) => !(b.a === 'C3' && b.b === 'C4' && b.o === 1));

const rx: Reaction = {
  id: 'diene-hx',
  module: 'addition',
  netCharge: 0,
  equation: 'CH₂=CH–CH=CH₂ + HBr → CH₂=CH–CHBr–CH₃（1,2）或 BrCH₂–CH=CH–CH₃（1,4）',
  view: { target: [0, -0.3, 0.8], dir: [0.45, 0.8, 0.75], dist: 16 },
  atoms,
  bonds: bonds0,
  centers: { allyl: ['C1', 'C2', 'C3'] },
  lps: [...lp3('Br', 'H41', [1, 0, 0]), { id: 'BrL4', atom: 'Br', toward: 'H41', on: 0 }],
  orbitals: [
    {
      id: 'psi2',
      lobes: [
        { at: 'C4', dir: [0, 0, 1], len: 1.1, w: 0.66, ph: 1 }, { at: 'C4', dir: [0, 0, -1], len: 1.1, w: 0.66, ph: -1 },
        { at: 'C3', dir: [0, 0, 1], len: 0.8, w: 0.5, ph: 1 }, { at: 'C3', dir: [0, 0, -1], len: 0.8, w: 0.5, ph: -1 },
        { at: 'C2', dir: [0, 0, 1], len: 0.8, w: 0.5, ph: -1 }, { at: 'C2', dir: [0, 0, -1], len: 0.8, w: 0.5, ph: 1 },
        { at: 'C1', dir: [0, 0, 1], len: 1.1, w: 0.66, ph: -1 }, { at: 'C1', dir: [0, 0, -1], len: 1.1, w: 0.66, ph: 1 },
      ],
      nodes: [{ between: ['C2', 'C3'], f: 0.5, r: 1.0 }],
    },
    {
      id: 'sHBr',
      lobes: [{ at: 'H41', away: 'Br', len: 1.0, w: 0.55, ph: 1 }, { at: 'Br', away: 'H41', len: 0.9, w: 0.6, ph: -1 }],
      nodes: [{ between: ['H41', 'Br'], f: 0.45, r: 0.8 }],
    },
    {
      id: 'lumo',
      lobes: [
        { at: 'C1', dir: [0, 0, 1], len: 1.15, w: 0.7, ph: -1 }, { at: 'C1', dir: [0, 0, -1], len: 1.15, w: 0.7, ph: 1 },
        { at: 'C3', dir: [0, 0, 1], len: 1.15, w: 0.7, ph: 1 }, { at: 'C3', dir: [0, 0, -1], len: 1.15, w: 0.7, ph: -1 },
      ],
      nodes: [{ between: ['C1', 'C3'], f: 0.46, r: 1.1 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { bond: ['C3', 'C4'] }, to: { atom: 'H41' }, side: [1, 0, 0], bend: 0.5 },
    { id: 'a2', from: { bond: ['H41', 'Br'] }, to: { atom: 'Br' }, side: [1, 0, 0], bend: 0.5 },
    { id: 'n12', from: { lp: 'BrL4' }, to: { atom: 'C3' }, side: [1, 0, 0] },
    { id: 'n14', from: { lp: 'BrL4' }, to: { atom: 'C1' }, side: [-1, 0, 0] },
  ],
  keyframes: frames('k12'),
  profile: profile('k12'),
  variantFactor: 'ctrl',
  variants: { k12: body('k12'), t14: body('t14') },
  factors: [
    {
      id: 'ctrl', label: '温度（Kinetic vs thermodynamic control）', def: 0,
      options: [
        { label: '−80 °C（动力学控制）', variant: 'k12', text: '低温下两种产物都不能重新离解，比例由 TS2 的相对高低决定：1,2-产物为主（约 80:20，示意，待核实）。' },
        { label: '40 °C（热力学控制）', variant: 't14', text: '加热时产物可经烯丙基正离子相互转化，达到平衡，比例由产物稳定性决定：1,4-产物为主（约 15:85，示意，待核实）。把低温得到的 1,2-产物加热，也会转变为同样的平衡混合物。' },
      ],
    },
    {
      id: 'site', label: '质子化位置（Site of protonation）', def: 0,
      options: [
        { label: '末端 C1（本例）', text: '得到共轭的烯丙基正离子。' },
        { label: '内部 C2', dE: { TS1: 0.3, I: 0.38, TS2: 0.36 }, text: '质子加到 C2 会得到不共轭的伯碳正离子，能量高得多（示意），不发生。' },
      ],
    },
    {
      id: 'hx', label: '亲电试剂（Electrophile）', def: 1,
      options: [
        { label: 'HCl', dE: { TS1: 0.08 }, text: '酸性较弱，质子化较慢；1,2/1,4 选择性规律相同。' },
        { label: 'HBr（本例）', text: '经烯丙基正离子。' },
        { label: 'Br₂', text: '溴与共轭二烯同样给出 1,2- 和 1,4-二溴化物；1,4-加成产物主要为 E 构型。', jump: 'halogen-addition' },
      ],
    },
  ],
  caveats: [
    '“1,2-产物动力学上更快”的原因通常解释为离子对中 Br⁻ 靠近刚质子化的一端，以及仲碳分到更多正电荷；两种因素的相对重要性教材说法不一（待核实）。',
    '图中二烯为 s-反式构象，得到 (E)-1,4-产物；少量 s-顺式构象会给出 (Z)-异构体。',
  ],
};
export default rx;
