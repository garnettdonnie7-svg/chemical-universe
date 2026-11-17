import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { tet3, vfrom } from '../../../engine/geom.ts';
import { alkenePair, lp3, lp3Spec } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
/**
 * meso-2,3-dibromobutane in the conformation with the two Br anti-periplanar: Br on C2 up (+y), Br on C3 down (−y).
 * In this conformer of the meso isomer the two methyls are also anti (C2's methyl at the back, C3's in front),
 * so the alkene formed is (E)-2-butene. m = sp3 character (1 → 0 as the C=C forms).
 */
function skel(m: number, dA: number, dB: number): Pos {
  const g = alkenePair(1.34 + 0.2 * m, m, 1, m, -1);
  const p: Pos = { C2: g.Ca, C3: g.Cb };
  p.Ba = vfrom(g.Ca, g.aX, dA);
  p.Bb = vfrom(g.Cb, g.bX, dB);
  p.M2 = vfrom(g.Ca, g.a1, 1.52);
  p.H2 = vfrom(g.Ca, g.a2, 1.09);
  p.M3 = vfrom(g.Cb, g.b2, 1.52);
  p.H3 = vfrom(g.Cb, g.b1, 1.09);
  tet3(g.a1, Y, 60).forEach((h, k) => (p['HM2' + (k + 1)] = vfrom(p.M2, h, 1.09)));
  tet3(g.b2, Y, 60).forEach((h, k) => (p['HM3' + (k + 1)] = vfrom(p.M3, h, 1.09)));
  return p;
}
const s0 = skel(1, 1.97, 1.97);
const s1 = skel(0.5, 2.35, 2.4);
const s2 = skel(0, 3.3, 3.6);
const F: Pos[] = [
  { ...s0, I: vfrom(s0.Ba, Y, 3.3) },
  { ...s1, I: vfrom(s1.Ba, Y, 2.85) },
  { ...s2, I: vfrom(s2.Ba, Y, 2.48) },
];

const rx: Reaction = {
  id: 'dehalogenation',
  module: 'elimination',
  netCharge: -1,
  equation: 'meso-CH₃CHBrCHBrCH₃ + I⁻ —丙酮→ (E)-CH₃CH=CHCH₃ + IBr + Br⁻',
  view: { target: [-0.7, 0.8, 0], dir: [0.4, 0.3, 1], dist: 16 },
  atoms: [
    { id: 'C2', el: 'C' }, { id: 'C3', el: 'C' }, { id: 'M2', el: 'C' }, { id: 'M3', el: 'C' }, { id: 'H2', el: 'H' }, { id: 'H3', el: 'H' },
    ...[1, 2, 3].flatMap((k) => [{ id: 'HM2' + k, el: 'H' }, { id: 'HM3' + k, el: 'H' }]),
    { id: 'Ba', el: 'Br' }, { id: 'Bb', el: 'Br' }, { id: 'I', el: 'I' },
  ],
  bonds: [
    { a: 'C2', b: 'C3', o: 1 }, { a: 'C2', b: 'M2', o: 1 }, { a: 'C3', b: 'M3', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C3', b: 'H3', o: 1 },
    ...[1, 2, 3].flatMap((k) => [{ a: 'M2', b: 'HM2' + k, o: 1 }, { a: 'M3', b: 'HM3' + k, o: 1 }]),
    { a: 'C2', b: 'Ba', o: 1 }, { a: 'C3', b: 'Bb', o: 1 }, { a: 'I', b: 'Ba', o: 0 },
  ],
  lps: [
    ...lp3('Ba', 'C2', [1, 0, 0]), ...lp3('Bb', 'C3', [1, 0, 0]), { id: 'BbL4', atom: 'Bb', toward: 'C3', on: 0 },
    { id: 'iA', atom: 'I', toward: 'Ba' }, ...lp3('I', 'Ba', [1, 0, 0]),
  ],
  orbitals: [
    {
      id: 'anti',
      lobes: [
        { at: 'I', toward: 'Ba', len: 0.95, w: 0.6, ph: 1 }, { at: 'Ba', away: 'C2', len: 0.8, w: 0.55, ph: 1 }, { at: 'C2', away: 'Ba', len: 0.5, w: 0.35, ph: -1 },
        { at: 'C3', away: 'Bb', len: 0.75, w: 0.48, ph: -1 }, { at: 'Bb', away: 'C3', len: 0.6, w: 0.45, ph: 1 },
      ],
      nodes: [{ between: ['C3', 'Bb'], f: 0.45, r: 0.7 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'iA' }, to: { atom: 'Ba' }, side: [1, 0, 0] },
    { id: 'a2', from: { bond: ['C2', 'Ba'] }, to: { bond: ['C2', 'C3'] }, side: [0, 0, 1], bend: 0.5 },
    { id: 'a3', from: { bond: ['C3', 'Bb'] }, to: { atom: 'Bb' }, side: [1, 0, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: 'meso-2,3-二溴丁烷 + I⁻（Reactants）', pos: F[0], q: { I: '−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['anti'], ep: 0,
      text: '在丙酮中，I⁻ 进攻一个 Br（亲核进攻卤素原子，而不是碳）。两个 Br 必须处于反式共平面：对 meso 异构体，这一构象中两个甲基也恰好反式。',
      orb: 'I⁻ 的孤对电子进攻 Br 外侧的 σ*(C2–Br)，C2–Br 的电子对流向 C2–C3，形成 π 键并推出另一端的 Br⁻；三个轨道在反式共平面时连续重叠。',
    },
    {
      title: '过渡态（E2 型 TS‡）', ts: true, pos: F[1], bonds: { 'I-Ba': 0.5, 'C2-Ba': 0.5, 'C2-C3': 1.5, 'C3-Bb': 0.5 }, lp: { iA: 0.5, BbL4: 0.5 }, q: { I: 'δ−', Bb: 'δ−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['anti'], ep: 0.45,
      text: '协同的反式消除，与 E2 相同，只是“被夺取的”是 Br⁺ 而不是 H⁺。',
    },
    {
      title: '(E)-2-丁烯 + IBr + Br⁻', pos: F[2], bonds: { 'I-Ba': 1, 'C2-Ba': 0, 'C2-C3': 2, 'C3-Bb': 0 }, lp: { iA: 0, BbL4: 1 }, lpSpec: { ...lp3Spec('Ba', 'I', [1, 0, 0]), ...lp3Spec('Bb', 'C3', [1, 0, 0]), BbL4: { away: 'C3' } }, q: { Bb: '−' }, ep: 1,
      text: 'meso 异构体立体专一地得到 (E)-2-丁烯；外消旋（dl）异构体则得到 (Z)-2-丁烯。IBr 与过量 I⁻ 生成 I₂ + Br⁻（溶液变棕）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: '反应物' },
      { id: 'TS', x: 0.45, E: 0.82, type: 'TS', label: 'TS‡' },
      { id: 'P', x: 1, E: 0.3, type: 'P', label: '(E)-2-丁烯' },
    ],
  },
  factors: [
    {
      id: 'iso', label: '底物立体化学（Stereoisomer）', def: 0,
      options: [
        { label: 'meso-2,3-二溴丁烷（本例）', text: 'Br 反式共平面时甲基反式 → (E)-2-丁烯。' },
        { label: '(±)-2,3-二溴丁烷', dE: { TS: 0.04 }, text: 'Br 反式共平面时两个甲基处于邻位交叉 → (Z)-2-丁烯；该构象中甲基较拥挤，反应稍慢（示意）。' },
      ],
    },
    {
      id: 'reag', label: '还原剂（Reagent）', def: 0,
      options: [
        { label: 'NaI / 丙酮（本例）', text: '协同反式消除。' },
        { label: 'Zn 粉', text: '经单电子转移 / 有机锌中间体，通常也以反式消除为主（具体机理较复杂，待核实）。' },
      ],
    },
    {
      id: 'use', label: '用途：溴化–脱溴（Protection of C=C）', def: 0,
      options: [
        { label: '溴加成 → 脱溴', text: 'Br₂ 反式加成与 I⁻ 反式消除合起来使烯烃构型复原：可用来暂时“保护”C=C。', jump: 'halogen-addition' },
      ],
    },
  ],
  caveats: ['图中只画单个 I⁻ 进攻；IBr 与 I⁻ 的后续平衡未画出。'],
};
export default rx;
