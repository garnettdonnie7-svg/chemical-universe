import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { tet3, vfrom } from '../../../engine/geom.ts';
import { alkenePair, lp3, lp3Spec, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];

/** propene: C1 (=CH2, left) = C2 (origin), methyl C3 on the front slot of C2; Br• adds to C1, H to C2, both from +y */
function skel(L: number, m1: number, m2: number) {
  const g = alkenePair(L, m1, 1, m2, 1);
  const p: Pos = { C1: g.Ca, C2: g.Cb };
  p.H1a = vfrom(g.Ca, g.a1, 1.09);
  p.H1b = vfrom(g.Ca, g.a2, 1.09);
  p.H2 = vfrom(g.Cb, g.b1, 1.09);
  p.C3 = vfrom(g.Cb, g.b2, 1.5);
  tet3(g.b2, Y, 0).forEach((d, k) => (p['H3' + 'abc'[k]] = vfrom(p.C3, d, 1.09)));
  return { p, g };
}
const s0 = skel(1.34, 0, 0);
const s1 = skel(1.41, 0.4, 0);
const s2 = skel(1.49, 1, 0);
const s3 = skel(1.51, 1, 0.45);
const s4 = skel(1.52, 1, 1);
const dBr = s1.g.aX;
const HBr0: Pos = { Hn: [1.0, 3.6, 0.4], Brb: [1.15, 5.0, 0.6] };
const P: Pos[] = [
  { ...s0.p, Bra: vfrom(s0.p.C1, dBr, 2.9), ...HBr0 },
  { ...s1.p, Bra: vfrom(s1.p.C1, dBr, 2.45), ...HBr0 },
  { ...s2.p, Bra: vfrom(s2.p.C1, s2.g.aX, 1.96), Hn: vfrom(s2.p.C2, s2.g.bX, 2.6), Brb: vfrom(s2.p.C2, s2.g.bX, 4.01) },
  { ...s3.p, Bra: vfrom(s3.p.C1, s3.g.aX, 1.96), Hn: vfrom(s3.p.C2, s3.g.bX, 1.45), Brb: vfrom(s3.p.C2, s3.g.bX, 3.05) },
  { ...s4.p, Bra: vfrom(s4.p.C1, s4.g.aX, 1.96), Hn: vfrom(s4.p.C2, s4.g.bX, 1.09), Brb: vfrom(s4.p.C2, s4.g.bX, 3.7) },
];

const rx: Reaction = {
  id: 'radical-hbr',
  module: 'addition',
  netCharge: 0,
  equation: '链增长：Br• + CH₃CH=CH₂ → CH₃C•HCH₂Br；CH₃C•HCH₂Br + HBr → CH₃CH₂CH₂Br + Br•',
  view: { target: [-0.5, 1.2, 0], dir: [-0.45, 0.5, 1], dist: 15 },
  atoms: [
    { id: 'C1', el: 'C' }, { id: 'C2', el: 'C' }, { id: 'C3', el: 'C' },
    ...['H1a', 'H1b', 'H2', 'H3a', 'H3b', 'H3c', 'Hn'].map((id) => ({ id, el: 'H' })),
    { id: 'Bra', el: 'Br' }, { id: 'Brb', el: 'Br' },
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2, ref: 'C3' }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
    { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 }, { a: 'C3', b: 'H3c', o: 1 },
    { a: 'C1', b: 'Bra', o: 0 }, { a: 'Hn', b: 'Brb', o: 1 }, { a: 'C2', b: 'Hn', o: 0 },
  ],
  lps: [
    ...lp3('Bra', 'C1', [1, 0, 0]), { id: 'bRa', atom: 'Bra', e: 1, toward: 'C1' },
    { id: 'c2R', atom: 'C2', e: 1, dir: [0, 1, 0], on: 0 },
    ...lp3('Brb', 'Hn', [1, 0, 0]), { id: 'bRb', atom: 'Brb', e: 1, toward: 'Hn', on: 0 },
  ],
  orbitals: [
    { id: 'add', lobes: [...pz('C1', 1, 0.95, 0.62), ...pz('C2', 1, 0.95, 0.62), { at: 'Bra', toward: 'C1', len: 1.0, w: 0.6, ph: 1 }] },
    {
      id: 'abs',
      lobes: [...pz('C2', 1, 1.05, 0.64), { at: 'Hn', toward: 'C2', len: 0.85, w: 0.5, ph: 1 }, { at: 'Brb', away: 'Hn', len: 0.8, w: 0.55, ph: -1 }],
      nodes: [{ between: ['Hn', 'Brb'], f: 0.45, r: 0.7 }],
    },
  ],
  arrows: [
    { id: 'f1', half: true, from: { lp: 'bRa' }, to: { bond: ['C1', 'Bra'] }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'f2', half: true, from: { bond: ['C1', 'C2'] }, to: { bond: ['C1', 'Bra'] }, side: [1, 0, 0], bend: 0.5 },
    { id: 'f3', half: true, from: { bond: ['C1', 'C2'] }, to: { atom: 'C2' }, side: [0, -1, 0], bend: 0.6 },
    { id: 'g1', half: true, from: { lp: 'c2R' }, to: { bond: ['C2', 'Hn'] }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'g2', half: true, from: { bond: ['Hn', 'Brb'] }, to: { bond: ['C2', 'Hn'] }, side: [1, 0, 0], bend: 0.5 },
    { id: 'g3', half: true, from: { bond: ['Hn', 'Brb'] }, to: { atom: 'Brb' }, side: [1, 0, 0], bend: 0.6 },
  ],
  keyframes: [
    {
      title: 'Br• + 丙烯（链增长第一步）', pos: P[0], radicals: ['Bra'], arrows: ['f1', 'f2', 'f3'], orbs: ['add'], ep: 0,
      text: '过氧化物 ROOR 受热或光照均裂成 RO•，RO• 从 HBr 夺取 H 生成 Br•（链引发，图中略去）。Br• 加到双键的末端碳 C1 上。单电子转移用鱼钩箭头。',
      orb: 'Br• 的单占轨道（SOMO）与 π 轨道作用：π 键的一个电子与 Br 的单电子配对成 C1–Br 键，另一个电子留在 C2 上。',
    },
    {
      title: '过渡态 1（TS1‡）', ts: true, pos: P[1], bonds: { 'C1-C2': 1.5, 'C1-Bra': 0.5 }, lp: { bRa: 0.5, c2R: 0.5 }, arrows: ['f1', 'f2', 'f3'], orbs: ['add'], ep: 0.22,
      text: 'Br• 进攻位阻较小的末端碳，同时生成的是较稳定的仲碳自由基。',
    },
    {
      title: '仲碳自由基（2° radical）', pos: P[2], bonds: { 'C1-C2': 1, 'C1-Bra': 1 }, lp: { bRa: 0, c2R: 1 }, lpSpec: lp3Spec('Bra', 'C1', [1, 0, 0]), radicals: ['C2'], exceptions: { C2: 'radical' },
      arrows: ['g1', 'g2', 'g3'], orbs: ['abs'], ep: 0.45,
      text: '单电子在 C2 上（近平面的 sp² 碳，单电子占据 p 轨道）。3° > 2° > 1° 的自由基稳定性次序同样来自超共轭。',
      orb: 'C2 的 SOMO 与 HBr 的 σ*(H–Br) 在 H 端作用，夺取 H 原子。',
    },
    {
      title: '过渡态 2（TS2‡，夺氢）', ts: true, pos: P[3], bonds: { 'C2-Hn': 0.5, 'Hn-Brb': 0.5 }, lp: { c2R: 0.5, bRb: 0.5 }, lpSpec: lp3Spec('Bra', 'C1', [1, 0, 0]), arrows: ['g1', 'g2', 'g3'], orbs: ['abs'], ep: 0.68,
      text: '碳自由基从 HBr 上夺取 H 原子，H–Br 键均裂。',
    },
    {
      title: '1-溴丙烷 + Br•（链传递）', pos: P[4], bonds: { 'C2-Hn': 1, 'Hn-Brb': 0 }, lp: { c2R: 0, bRb: 1 }, lpSpec: { ...lp3Spec('Bra', 'C1', [1, 0, 0]), bRb: { away: 'C2' } }, radicals: ['Brb'], ep: 1,
      text: '得到 1-溴丙烷（反 Markovnikov 产物），同时再生 Br•，继续链反应。区域选择性由第一步决定：Br 先加到末端，H 后加到 C2。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: 'Br• + 丙烯' },
      { id: 'TS1', x: 0.22, E: 0.55, type: 'TS', label: 'TS1‡' },
      { id: 'I', x: 0.45, E: 0.38, type: 'I', label: '2° 自由基' },
      { id: 'TS2', x: 0.68, E: 0.48, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.2, type: 'P', label: '1-溴丙烷 + Br•' },
    ],
  },
  factors: [
    {
      id: 'regio', label: 'Br• 加到哪个碳（Regiochemistry）', def: 0,
      options: [
        { label: 'C1（得 2° 自由基，本例）', text: '得到 1-溴丙烷。' },
        { label: 'C2（得 1° 自由基）', dE: { TS1: 0.12, I: 0.15, TS2: 0.14 }, text: '生成较不稳定的伯碳自由基，且 C2 位阻较大，过渡态更高（示意），这条路很少发生。' },
      ],
    },
    {
      id: 'hx', label: '卤化氢（HX）', def: 1,
      options: [
        { label: 'HCl', dE: { TS2: 0.3, P: 0.38 }, text: 'H–Cl 键很强，碳自由基夺取 H 的一步吸热（示意），链难以传递；HCl 没有过氧化物效应。' },
        { label: 'HBr（本例）', text: '两步链增长都放热，链能有效传递：只有 HBr 有过氧化物效应。' },
        { label: 'HI', dE: { TS1: 0.3, I: 0.35, TS2: 0.36 }, text: 'C–I 键弱，I• 加到烯烃的一步吸热（示意），加成不能有效进行；HI 也没有过氧化物效应。' },
      ],
    },
    {
      id: 'perox', label: '过氧化物（Peroxides）', def: 0,
      options: [
        { label: '有 ROOR 或光照（本例）', text: '自由基链反应，反 Markovnikov 产物。' },
        { label: '无（并加自由基抑制剂）', text: '按离子机理进行，经碳正离子得到 2-溴丙烷（Markovnikov 产物）。', jump: 'hx-addition' },
      ],
    },
  ],
  caveats: [
    '图中只画链增长两步；链引发（ROOR → 2 RO•，RO• + HBr → ROH + Br•）与链终止（自由基两两结合）未画出。',
    '碳自由基中心接近平面，H 从两面都可加上；Br• 的加成在室温下可逆，这对立体化学有影响。',
  ],
};
export default rx;
