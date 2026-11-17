import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { tet3, vfrom } from '../../../engine/geom.ts';
import { alkenePair, lp3, lp3Spec, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];

/** propene: C1 (=CH2, left) = C2 (CH, origin), methyl C3 on the front slot of C2; H adds to C1 and Br to C2 from +y */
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
const s1 = skel(1.41, 0.45, 0);
const s2 = skel(1.49, 1, 0);
const s3 = skel(1.5, 1, 0.45);
const s4 = skel(1.52, 1, 1);
const dH = s1.g.aX;
const P: Pos[] = [
  { ...s0.p, Hn: vfrom(s0.p.C1, dH, 2.5), Br: vfrom(s0.p.C1, dH, 3.91) },
  { ...s1.p, Hn: vfrom(s1.p.C1, dH, 1.5), Br: vfrom(s1.p.C1, dH, 3.25) },
  { ...s2.p, Hn: vfrom(s2.p.C1, s2.g.aX, 1.09), Br: [0.6, 3.5, 0] },
  { ...s3.p, Hn: vfrom(s3.p.C1, s3.g.aX, 1.09), Br: vfrom(s3.p.C2, s3.g.bX, 2.55) },
  { ...s4.p, Hn: vfrom(s4.p.C1, s4.g.aX, 1.09), Br: vfrom(s4.p.C2, s4.g.bX, 1.96) },
];
const BR_C2 = { BrL4: { toward: 'C2' }, ...lp3Spec('Br', 'C2', [1, 0, 0]) };

const rx: Reaction = {
  id: 'hx-addition',
  module: 'addition',
  netCharge: 0,
  equation: 'CH₃CH=CH₂ + HBr → CH₃CHBrCH₃（2-溴丙烷，Markovnikov 产物）',
  view: { target: [-0.7, 1, 0], dir: [-0.45, 0.5, 1], dist: 14 },
  atoms: [
    { id: 'C1', el: 'C' }, { id: 'C2', el: 'C' }, { id: 'C3', el: 'C' },
    ...['H1a', 'H1b', 'H2', 'H3a', 'H3b', 'H3c', 'Hn'].map((id) => ({ id, el: 'H' })),
    { id: 'Br', el: 'Br' },
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2, ref: 'C3' }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
    { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 }, { a: 'C3', b: 'H3c', o: 1 },
    { a: 'Hn', b: 'Br', o: 1 }, { a: 'C1', b: 'Hn', o: 0 }, { a: 'C2', b: 'Br', o: 0 },
  ],
  lps: [...lp3('Br', 'Hn', [1, 0, 0]), { id: 'BrL4', atom: 'Br', toward: 'Hn', on: 0 }],
  orbitals: [
    { id: 'pi', lobes: [...pz('C1', 1, 0.95, 0.62), ...pz('C2', 1, 0.95, 0.62)] },
    {
      id: 'sHBr',
      lobes: [{ at: 'Hn', away: 'Br', len: 1.0, w: 0.55, ph: 1 }, { at: 'Br', away: 'Hn', len: 0.9, w: 0.6, ph: -1 }],
      nodes: [{ between: ['Hn', 'Br'], f: 0.45, r: 0.8 }],
    },
    {
      id: 'cat',
      lobes: [...pz('C2', 1, 1.15, 0.7), { between: ['C3', 'H3a'], w: 0.42, ph: 1 }, { between: ['C1', 'Hn'], w: 0.42, ph: 1 }],
    },
    { id: 'nBr', lobes: [...pz('C2', 1, 1.1, 0.66), { at: 'Br', toward: 'C2', len: 1.05, w: 0.62, ph: 1 }] },
  ],
  arrows: [
    { id: 'a1', from: { bond: ['C1', 'C2'] }, to: { atom: 'Hn' }, side: [-1, 0, 0], bend: 0.5 },
    { id: 'a2', from: { bond: ['Hn', 'Br'] }, to: { atom: 'Br' }, side: [1, 0, 0], bend: 0.5 },
    { id: 'a3', from: { lp: 'BrL4' }, to: { atom: 'C2' }, side: [1, 0, 0] },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], arrows: ['a1', 'a2'], orbs: ['pi', 'sHBr'], ep: 0,
      text: '丙烯的 C=C π 键是富电子的亲核部位；H–Br 是强酸，H 带部分正电荷。π 电子进攻 H，H–Br 键的电子对留给 Br。',
      orb: 'π 键（HOMO）的上叶与 σ*(H–Br)（LUMO）在 H 端的大叶同相重叠；电子进入 σ* 使 H–Br 键减弱、断裂。',
    },
    {
      title: '过渡态 1（TS1‡，决速步）', ts: true, pos: P[1], bonds: { 'C1-C2': 1.5, 'C1-Hn': 0.5, 'Hn-Br': 0.5 }, lp: { BrL4: 0.5 }, q: { C2: 'δ+', Br: 'δ−' }, arrows: ['a1', 'a2'], orbs: ['pi', 'sHBr'], ep: 0.25,
      text: '质子加到 C1（末端 CH₂），正电荷在 C2 上逐渐形成。这一步破坏了 π 键、生成离子，是决速步。按 Hammond 假说，这个吸热步骤的过渡态接近碳正离子，所以碳正离子越稳定，过渡态越低。',
    },
    {
      title: '仲碳正离子（2° carbocation）', pos: P[2], bonds: { 'C1-C2': 1, 'C1-Hn': 1, 'Hn-Br': 0 }, lp: { BrL4: 1 }, lpSpec: BR_C2, q: { C2: '+', Br: '−' }, exceptions: { C2: 'carbocation' },
      orbs: ['cat'], arrows: ['a3'], ep: 0.5,
      text: 'C2 变为 sp² 平面，带一个空 p 轨道。质子加到 C1 而不是 C2，是因为这样得到的是仲碳正离子；反过来加会得到很不稳定的伯碳正离子（Markovnikov 规则的本质）。',
      orb: '空 p 轨道（LUMO）两侧的 C3–H 和 C1–H σ 键与它几乎平行，σ 电子部分流入空 p 轨道（超共轭）。相连的烷基越多，这种稳定化越强：3° > 2° > 1°。',
    },
    {
      title: '过渡态 2（TS2‡）', ts: true, pos: P[3], bonds: { 'C2-Br': 0.5 }, lp: { BrL4: 0.5 }, lpSpec: BR_C2, q: { C2: 'δ+', Br: 'δ−' }, orbs: ['nBr'], arrows: ['a3'], ep: 0.68,
      text: 'Br⁻ 的孤对电子进攻平面碳正离子。正负离子结合几乎没有能垒。',
      orb: 'Br⁻ 的孤对电子（HOMO）与 C2 的空 p 轨道（LUMO）同相重叠，形成 C–Br σ 键。',
    },
    {
      title: '产物（Product）', pos: P[4], bonds: { 'C2-Br': 1 }, lp: { BrL4: 0 }, lpSpec: lp3Spec('Br', 'C2', [1, 0, 0]), ep: 1,
      text: '得到 2-溴丙烷：H 加到含 H 较多的碳（C1），Br 加到能更好地容纳正电荷的碳（C2）。碳正离子是平面的，Br⁻ 可从两面进攻；本例产物没有手性中心。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.35, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.25, E: 0.85, type: 'TS', label: 'TS1‡（决速）' },
      { id: 'I', x: 0.5, E: 0.55, type: 'I', label: '2° 碳正离子' },
      { id: 'TS2', x: 0.68, E: 0.6, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '2-溴丙烷' },
    ],
  },
  factors: [
    {
      id: 'regio', label: '质子加到哪个碳（Regiochemistry）', def: 0,
      options: [
        { label: 'C1（得 2° 碳正离子，本例）', text: '经仲碳正离子，得到 Markovnikov 产物 2-溴丙烷。' },
        { label: 'C2（得 1° 碳正离子）', dE: { TS1: 0.3, I: 0.38, TS2: 0.36 }, text: '若质子加到 C2，生成伯碳正离子，能量高得多（示意），过渡态也随之升高。所以这条路几乎不发生，1-溴丙烷在离子型条件下不是主产物。' },
      ],
    },
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '丙烯（2° 碳正离子，本例）', text: '仲碳正离子中间体。' },
        { label: '2-甲基丙烯（3° 碳正离子）', dE: { TS1: -0.15, I: -0.17, TS2: -0.15 }, text: '生成叔丁基正离子，更稳定，加成更快，产物为 2-溴-2-甲基丙烷。' },
        { label: '乙烯（1° 碳正离子）', dE: { TS1: 0.2, I: 0.28, TS2: 0.26 }, text: '只能生成伯碳正离子，反应慢得多。对这类底物，加成可能不经自由的碳正离子，而是烯烃与两分子 HX 协同的 AdE3 途径（待核实）。' },
        { label: '3,3-二甲基-1-丁烯（会重排）', text: '先生成的仲碳正离子旁边是季碳，甲基迁移后得到更稳定的叔碳正离子，因此主产物是重排的 2-溴-2,3-二甲基丁烷。', jump: 'wagner-meerwein' },
      ],
    },
    {
      id: 'hx', label: '卤化氢（HX）', def: 1,
      options: [
        { label: 'HCl', dE: { TS1: 0.08 }, text: 'HCl 酸性最弱（pKa 最高），质子化最慢。' },
        { label: 'HBr（本例）', text: '酸性：HI > HBr > HCl > HF，质子化速率按同一顺序。' },
        { label: 'HI', dE: { TS1: -0.06 }, text: 'HI 酸性最强，质子化最快。' },
      ],
    },
    {
      id: 'perox', label: '过氧化物（Peroxides）', def: 0,
      options: [
        { label: '无（离子型加成，本例）', text: '在黑暗、无过氧化物的条件下按极性机理进行，得到 Markovnikov 产物。' },
        { label: '有 ROOR 或光照（仅限 HBr）', text: '会引发自由基链反应：Br• 先加到 C1，生成较稳定的仲碳自由基，最终得到反 Markovnikov 产物 1-溴丙烷。机理完全不同，见 HBr 自由基加成。', jump: 'radical-hbr' },
      ],
    },
  ],
  caveats: [
    '本页按主流教材的两步碳正离子机理绘制。实际体系中常有离子对，部分底物/溶剂中还可能经 AdE3 等协同途径，立体化学结果因此可能偏离“两面等概率”（待核实）。',
    '碳正离子中间体可能失去质子回到烯烃，或在可能时发生重排；本例的仲碳正离子没有能得到更稳定碳正离子的重排途径。',
  ],
};
export default rx;
