import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { tet3, vfrom, vnorm, vsub } from '../../../engine/geom.ts';
import { alkenePair, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];

/** 2-methylpropene: C1 (=CH2, left) = C2 (origin) with methyls C3 (front) and C4 (back); H and O add from +y */
function skel(L: number, m1: number, m2: number) {
  const g = alkenePair(L, m1, 1, m2, 1);
  const p: Pos = { C1: g.Ca, C2: g.Cb };
  p.H1a = vfrom(g.Ca, g.a1, 1.09);
  p.H1b = vfrom(g.Ca, g.a2, 1.09);
  p.C3 = vfrom(g.Cb, g.b2, 1.5);
  p.C4 = vfrom(g.Cb, g.b1, 1.5);
  tet3(g.b2, Y, 0).forEach((d, k) => (p['H3' + 'abc'[k]] = vfrom(p.C3, d, 1.09)));
  tet3(g.b1, Y, 0).forEach((d, k) => (p['H4' + 'abc'[k]] = vfrom(p.C4, d, 1.09)));
  return { p, g };
}
/** water (Oa, Ha2, Ha3) whose lone pair points at T */
const water = (O: Vec3, T: Vec3, roll: number): Pos => {
  const t = tet3(vnorm(vsub(O, T)), [1, 0, 0], roll);
  return { Oa: O, Ha2: vfrom(O, t[0], 0.97), Ha3: vfrom(O, t[1], 0.97) };
};

const s0 = skel(1.34, 0, 0);
const s1 = skel(1.41, 0.45, 0);
const s2 = skel(1.49, 1, 0);
const s3 = skel(1.5, 1, 0.45);
const s4 = skel(1.53, 1, 1);
const dH = s1.g.aX;
/* hydronium: Ha1 points at C1, Ha2/Ha3 away from it */
const hyd = (C1: Vec3, dHa: number): Pos => {
  const O = vfrom(C1, dH, dHa + (dHa > 2 ? 1.0 : 1.25));
  const t = tet3(dH, [1, 0, 0], 0);
  return { Ha1: vfrom(C1, dH, dHa), Oa: O, Ha2: vfrom(O, t[0], 0.97), Ha3: vfrom(O, t[1], 0.97) };
};
/* after C–O formation: proton Ha2 leaves along t0, picked up by the second water Ow */
const OaP = vfrom(s4.p.C2, s4.g.bX, 1.5);
const tO = tet3(s4.g.bX, [1, 0, 0], 0);
const t0 = tO[0];
const tx = tet3(t0, Z, 0);
const W2 = (O: Vec3): Pos => ({ Ow: O, Hw1: vfrom(O, tx[0], 0.97), Hw2: vfrom(O, tx[1], 0.97) });
const park = W2(vfrom(OaP, t0, 4.6));
const oxonium: Pos = { Oa: OaP, Ha2: vfrom(OaP, t0, 0.98), Ha3: vfrom(OaP, tO[1], 0.98) };
const Ha1on = (s: { p: Pos; g: { aX: Vec3 } }) => vfrom(s.p.C1, s.g.aX, 1.09);
const P: Pos[] = [
  { ...s0.p, ...hyd(s0.p.C1, 2.55), ...park },
  { ...s1.p, ...hyd(s1.p.C1, 1.45), ...park },
  { ...s2.p, Ha1: Ha1on(s2), ...water([-0.2, 3.1, 0], s2.p.C2, 0), ...park },
  { ...s3.p, Ha1: Ha1on(s3), ...water(vfrom(s3.p.C2, s3.g.bX, 2.0), s3.p.C2, 0), ...park },
  { ...s4.p, Ha1: Ha1on(s4), ...oxonium, ...W2(vfrom(OaP, t0, 2.72)) },
  { ...s4.p, Ha1: Ha1on(s4), ...oxonium, ...W2(vfrom(OaP, t0, 2.45)), Ha2: vfrom(OaP, t0, 1.25) },
  { ...s4.p, Ha1: Ha1on(s4), ...oxonium, ...W2(vfrom(OaP, t0, 3.9)), Ha2: vfrom(OaP, t0, 2.93) },
];
const CAT = { C2: 'carbocation' as const };

const rx: Reaction = {
  id: 'acid-hydration',
  module: 'addition',
  netCharge: 1,
  equation: '(CH₃)₂C=CH₂ + H₂O —H₃O⁺→ (CH₃)₃COH（叔丁醇）',
  view: { target: [-0.5, 1.2, 0], dir: [0.35, 0.55, 1], dist: 15 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4'].map((id) => ({ id, el: 'C' })),
    ...['H1a', 'H1b', 'H3a', 'H3b', 'H3c', 'H4a', 'H4b', 'H4c'].map((id) => ({ id, el: 'H' })),
    { id: 'Oa', el: 'O' }, { id: 'Ha1', el: 'H' }, { id: 'Ha2', el: 'H' }, { id: 'Ha3', el: 'H' },
    { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' },
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2, ref: 'C3' }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C2', b: 'C4', o: 1 }, { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 },
    ...['a', 'b', 'c'].flatMap((x) => [{ a: 'C3', b: 'H3' + x, o: 1 }, { a: 'C4', b: 'H4' + x, o: 1 }]),
    { a: 'Oa', b: 'Ha1', o: 1 }, { a: 'Oa', b: 'Ha2', o: 1 }, { a: 'Oa', b: 'Ha3', o: 1 }, { a: 'C1', b: 'Ha1', o: 0 }, { a: 'C2', b: 'Oa', o: 0 },
    { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'Ow', b: 'Ha2', o: 0 },
  ],
  lps: [
    { id: 'oaA', atom: 'Oa', opp: ['Ha1', 'Ha2', 'Ha3'] },
    { id: 'oaN', atom: 'Oa', toward: 'Ha1', on: 0 },
    { id: 'oaH', atom: 'Oa', toward: 'Ha2', on: 0 },
    { id: 'owA', atom: 'Ow', toward: 'Ha2' },
    { id: 'owB', atom: 'Ow', opp: ['Hw1', 'Hw2', 'Ha2'] },
  ],
  orbitals: [
    { id: 'pi', lobes: [...pz('C1', 1, 0.95, 0.62), ...pz('C2', 1, 0.95, 0.62)] },
    {
      id: 'sOH',
      lobes: [{ at: 'Ha1', away: 'Oa', len: 1.0, w: 0.55, ph: 1 }, { at: 'Oa', away: 'Ha1', len: 0.75, w: 0.5, ph: -1 }],
      nodes: [{ between: ['Ha1', 'Oa'], f: 0.45, r: 0.7 }],
    },
    {
      id: 'cat',
      lobes: [...pz('C2', 1, 1.15, 0.7), { between: ['C3', 'H3a'], w: 0.42, ph: 1 }, { between: ['C4', 'H4a'], w: 0.42, ph: 1 }, { between: ['C1', 'Ha1'], w: 0.42, ph: 1 }],
    },
    { id: 'nO', lobes: [...pz('C2', 1, 1.1, 0.66), { at: 'Oa', toward: 'C2', len: 0.95, w: 0.56, ph: 1 }] },
  ],
  arrows: [
    { id: 'p1', from: { bond: ['C1', 'C2'] }, to: { atom: 'Ha1' }, side: [-1, 0, 0], bend: 0.5 },
    { id: 'p2', from: { bond: ['Ha1', 'Oa'] }, to: { atom: 'Oa' }, side: [1, 0, 0], bend: 0.5 },
    { id: 'n1', from: { lp: 'oaN' }, to: { atom: 'C2' }, side: [1, 0, 0] },
    { id: 'd1', from: { lp: 'owA' }, to: { atom: 'Ha2' }, side: [0, 1, 0] },
    { id: 'd2', from: { bond: ['Oa', 'Ha2'] }, to: { atom: 'Oa' }, side: [0, 1, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], q: { Oa: '+' }, arrows: ['p1', 'p2'], orbs: ['pi', 'sOH'], ep: 0,
      text: '稀硫酸中真正的酸是 H₃O⁺（HSO₄⁻ 为抗衡离子，图中略去）。2-甲基丙烯的 π 电子进攻 H₃O⁺ 的质子。',
      orb: 'π 键（HOMO）的上叶与 σ*(O–H)（LUMO）的 H 端同相重叠；电子流入 σ* 使 O–H 键断裂。',
    },
    {
      title: '过渡态 1（TS1‡，决速步）', ts: true, pos: P[1], bonds: { 'C1-C2': 1.5, 'C1-Ha1': 0.5, 'Oa-Ha1': 0.5 }, lp: { oaN: 0.5 }, q: { C2: 'δ+', Oa: 'δ+' }, arrows: ['p1', 'p2'], orbs: ['pi', 'sOH'], ep: 0.2,
      text: '质子加到末端 C1，C2 上逐渐出现正电荷。质子化是决速步；对很多烯烃，测得的同位素效应等证据支持这一点（待核实）。',
    },
    {
      title: '叔碳正离子（3° carbocation）', pos: P[2], bonds: { 'C1-C2': 1, 'C1-Ha1': 1, 'Oa-Ha1': 0 }, lp: { oaN: 1 }, lpSpec: { oaN: { toward: 'C2' }, oaA: { opp: ['Ha2', 'Ha3', 'C2'] } }, q: { C2: '+' },
      exceptions: CAT, orbs: ['cat'], arrows: ['n1'], ep: 0.36,
      text: '得到叔丁基正离子：C2 为平面 sp²，带空 p 轨道。质子加到 C1 而不是 C2，因为这样得到的是 3° 而不是 1° 碳正离子（Markovnikov 区域选择性）。',
      orb: '三个 C–H/C–C 方向上的 σ 键（图中画出与空 p 轨道平行的三个 C–H σ 键）向空 p 轨道超共轭供电，这是叔碳正离子稳定的主要原因。',
    },
    {
      title: '过渡态 2（TS2‡）', ts: true, pos: P[3], bonds: { 'C2-Oa': 0.5 }, lp: { oaN: 0.5 }, lpSpec: { oaN: { toward: 'C2' }, oaA: { opp: ['Ha2', 'Ha3', 'C2'] } }, q: { C2: 'δ+', Oa: 'δ+' }, orbs: ['nO'], arrows: ['n1'], ep: 0.5,
      text: '水作为亲核试剂，用孤对电子进攻碳正离子。水大量过量，所以它比 HSO₄⁻ 更常与碳正离子结合。',
      orb: '水氧的孤对电子（HOMO）与 C2 的空 p 轨道（LUMO）同相重叠。',
    },
    {
      title: '质子化的醇（Oxonium ion）', pos: P[4], bonds: { 'C2-Oa': 1 }, lp: { oaN: 0 }, lpSpec: { oaA: { opp: ['Ha2', 'Ha3', 'C2'] } }, q: { Oa: '+' }, arrows: ['d1', 'd2'], ep: 0.64,
      text: '生成叔丁基氧鎓离子。另一分子水作为碱夺取 O 上的质子。',
    },
    {
      title: '过渡态 3（TS3‡，质子转移）', ts: true, pos: P[5], bonds: { 'Oa-Ha2': 0.5, 'Ow-Ha2': 0.5 }, lp: { owA: 0.5, oaH: 0.5 }, lpSpec: { oaA: { opp: ['Ha2', 'Ha3', 'C2'] } }, q: { Oa: 'δ+', Ow: 'δ+' }, arrows: ['d1', 'd2'], ep: 0.78,
      text: '质子在两个氧之间转移，能垒很低。',
    },
    {
      title: '产物（Products）', pos: P[6], bonds: { 'Oa-Ha2': 0, 'Ow-Ha2': 1 }, lp: { owA: 0, oaH: 1 }, lpSpec: { oaA: { tet: ['C2', 'Ha3'], k: 0 }, oaH: { tet: ['C2', 'Ha3'], k: 1 } }, q: { Ow: '+' }, ep: 1,
      text: '得到叔丁醇，H₃O⁺ 重新生成：酸只起催化作用。OH 加在取代较多的碳上（Markovnikov 产物）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.3, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.2, E: 0.85, type: 'TS', label: 'TS1‡（决速）' },
      { id: 'I1', x: 0.36, E: 0.6, type: 'I', label: '3° 碳正离子' },
      { id: 'TS2', x: 0.5, E: 0.64, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.64, E: 0.32, type: 'I', label: '氧鎓离子' },
      { id: 'TS3', x: 0.78, E: 0.4, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.22, type: 'P', label: '叔丁醇' },
    ],
  },
  factors: [
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '2-甲基丙烯（3° 碳正离子，本例）', text: '经叔碳正离子，水合较快。' },
        { label: '丙烯（2° 碳正离子）', dE: { TS1: 0.14, I1: 0.16, TS2: 0.15 }, text: '经仲碳正离子，水合明显变慢，产物为 2-丙醇（仍是 Markovnikov 产物）。' },
        { label: '3,3-二甲基-1-丁烯（会重排）', text: '先生成的仲碳正离子经甲基迁移变为叔碳正离子，主要得到重排的 2,3-二甲基-2-丁醇。需要避免重排时改用羟汞化–脱汞。', jump: 'wagner-meerwein' },
      ],
    },
    {
      id: 'cond', label: '反应条件（Conditions）', def: 0,
      options: [
        { label: '稀酸、大量水、较低温度（本例）', text: '平衡偏向醇（水合）。' },
        { label: '浓 H₂SO₄、加热、蒸出烯烃', dE: { P: 0.25 }, text: '同一组中间体逆向走：醇质子化、失水生成碳正离子、再失 H⁺ 得烯烃（E1 脱水）。高温时熵项（一分子变两分子）使平衡偏向烯烃。水合与脱水是同一平衡的两个方向（微观可逆性）。', jump: 'e1' },
      ],
    },
    {
      id: 'alt', label: '其他水合方法（Alternatives）', def: 0,
      options: [
        { label: '酸催化水合（本例）', text: 'Markovnikov 产物；经游离碳正离子，可能重排。' },
        { label: '羟汞化–脱汞', text: '同样得到 Markovnikov 醇，但经汞鎓离子而不是游离碳正离子，一般不重排。', jump: 'oxymercuration' },
        { label: '硼氢化–氧化', text: '得到反 Markovnikov 醇（OH 在取代较少的碳上），顺式加成，不重排。', jump: 'hydroboration' },
      ],
    },
  ],
  caveats: [
    '酸性介质中的质子通常写成 H₃O⁺；实际上它与周围的水分子以氢键网络相连，图中只画出参与反应的分子。',
    '碳正离子也可能被 HSO₄⁻ 捕获生成硫酸氢酯，后者在水中再水解为醇；稀酸、大量水时以直接被水捕获为主。',
  ],
};
export default rx;
