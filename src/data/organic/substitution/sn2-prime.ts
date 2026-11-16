import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, merge, vfrom, vnorm, vsub } from '../../../engine/geom.ts';
import { ALLYL, lp3 } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const A = ALLYL;
const g = (L1: number, L3: number, m1: number, m3: number) => A.build({ L1, L3, f1: -1, m1, f3: -1, m3 });
/* G0: CH2=CH–CHCl–CH3 (C3 sp3, Cl on -z); G3: HOCH2–CH=CH–CH3 (C1 sp3, OH on -z: syn to the leaving Cl) */
const G0 = g(1.34, 1.5, 0, 1);
const G2 = g(1.42, 1.42, 0.5, 0.5);
const G3 = g(1.5, 1.34, 1, 0);
const X1 = G3.X1;
const X3 = G0.X3;
const HO = (O: Vec3, C1: Vec3): Pos => ({ O, Ho: vfrom(O, bent(vnorm(vsub(C1, O)), [-1, 0.3, 0], 109), 0.97) });
const P: Pos[] = [
  merge(G0.p, { Cl: vfrom(G0.p.C3, X3, 1.79) }, HO(vfrom(G0.p.C1, X1, 4.2), G0.p.C1)),
  merge(G0.p, { Cl: vfrom(G0.p.C3, X3, 1.79) }, HO(vfrom(G0.p.C1, X1, 3.0), G0.p.C1)),
  merge(G2.p, { Cl: vfrom(G2.p.C3, X3, 2.25) }, HO(vfrom(G2.p.C1, X1, 2.05), G2.p.C1)),
  merge(G3.p, { Cl: vfrom(G3.p.C3, X3, 3.4) }, HO(vfrom(G3.p.C1, X1, 1.43), G3.p.C1)),
  merge(G3.p, { Cl: vfrom(G3.p.C3, X3, 5.2) }, HO(vfrom(G3.p.C1, X1, 1.43), G3.p.C1)),
];

const rx: Reaction = {
  id: 'sn2-prime',
  module: 'substitution',
  netCharge: -1,
  equation: 'HO⁻ + CH₂=CH–CHCl–CH₃ → HOCH₂–CH=CH–CH₃（γ 位进攻）+ Cl⁻',
  view: { target: [0, -0.6, -1.0], dir: [0.35, 0.55, -1], dist: 15 },
  atoms: [...A.atoms, { id: 'Cl', el: 'Cl' }, { id: 'O', el: 'O' }, { id: 'Ho', el: 'H' }],
  bonds: [...A.bonds(2, 1), { a: 'C3', b: 'Cl', o: 1 }, { a: 'C1', b: 'O', o: 0 }, { a: 'O', b: 'Ho', o: 1 }],
  centers: { allyl: ['C1', 'C2', 'C3'] },
  lps: [
    { id: 'oN', atom: 'O', toward: 'C1' },
    { id: 'o2', atom: 'O', tet: ['C1', 'Ho'], k: 0 },
    { id: 'o3', atom: 'O', tet: ['C1', 'Ho'], k: 1 },
    ...lp3('Cl', 'C3', [1, 0, 0]),
    { id: 'ClL4', atom: 'Cl', toward: 'C3', on: 0 },
  ],
  orbitals: [
    { id: 'nu', lobes: [{ at: 'O', toward: 'C1', len: 1.15, w: 0.6, ph: -1 }] },
    {
      id: 'lumo',
      lobes: [
        { at: 'C1', dir: [0, 0, -1], len: 1.1, w: 0.7, ph: -1 }, { at: 'C1', dir: [0, 0, 1], len: 1.1, w: 0.7, ph: 1 },
        { at: 'C2', dir: [0, 0, -1], len: 0.7, w: 0.5, ph: 1 }, { at: 'C2', dir: [0, 0, 1], len: 0.7, w: 0.5, ph: -1 },
        { at: 'C3', toward: 'Cl', len: 0.6, w: 0.4, ph: 1 }, { at: 'C3', away: 'Cl', len: 0.85, w: 0.5, ph: -1 },
        { at: 'Cl', toward: 'C3', len: 0.7, w: 0.48, ph: -1 }, { at: 'Cl', away: 'C3', len: 0.95, w: 0.6, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'C2'], f: 0.5, r: 0.8 }, { between: ['C3', 'Cl'], f: 0.42, r: 0.7 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'oN' }, to: { atom: 'C1' }, side: [-1, 0, 0] },
    { id: 'a2', from: { bond: ['C1', 'C2'], off: [0, 0, -0.35] }, to: { bond: ['C2', 'C3'], off: [0, 0, -0.35] }, side: [0, -0.6, -0.8], bend: 0.5 },
    { id: 'a3', from: { bond: ['C3', 'Cl'] }, to: { atom: 'Cl' }, side: [1, 0, 0], bend: 0.5 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], q: { O: '−' }, ep: 0,
      text: '3-氯-1-丁烯是烯丙基氯：C=C 与 C–Cl 相邻。亲核试剂可以进攻 α 碳（C3，直接 SN2），也可以进攻 γ 碳（C1，SN2′）。本动画演示 γ 位进攻。',
    },
    {
      title: 'γ 位进攻（Attack at the γ-carbon）', pos: P[1], q: { O: '−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['nu', 'lumo'], ep: 0.27,
      text: 'HO⁻ 从烯丙体系下方（与 Cl 同一面，syn）进攻 C1；C1=C2 的 π 电子移向 C2–C3，C3–Cl 键的电子对移向 Cl。三个弯箭头描述同一步中的电子流动。',
      orb: 'C–Cl 键与 π 体系平行时，π*（C=C）与 σ*（C–Cl）混合成能量更低的 LUMO，它在 C1 上系数较大。HO⁻ 的 HOMO 与 C1 下方一叶同相重叠，所以能在 C1 成键的同时断开 C–Cl 键。两组轨道的相对相位为定性示意。',
    },
    {
      title: '过渡态（Transition state, ‡）', ts: true, pos: P[2], bonds: { 'C1-O': 0.5, 'C1-C2': 1.5, 'C2-C3': 1.5, 'C3-Cl': 0.5 }, lp: { oN: 0.4, ClL4: 0.4 }, q: { O: 'δ−', Cl: 'δ−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['nu', 'lumo'], ep: 0.5,
      text: 'C1···O 成键、C3···Cl 断键、双键从 C1=C2 移到 C2=C3 同时发生（协同, concerted），只有一个过渡态，没有中间体。',
    },
    {
      title: '烯丙位重排（Allylic transposition）', pos: P[3], bonds: { 'C1-O': 1, 'C1-C2': 1, 'C2-C3': 2, 'C3-Cl': 0 }, lp: { oN: 0, ClL4: 1 }, q: { Cl: '−' }, ep: 0.74,
      text: '双键迁移到 C2=C3，OH 连在原来的 γ 碳上，得到 (E)-2-丁烯-1-醇。',
    },
    {
      title: '产物（Products）', pos: P[4], q: { Cl: '−' }, ep: 1,
      text: '(E)-CH₃CH=CHCH₂OH + Cl⁻。速率 = k[底物][HO⁻]，与 SN2 一样是二级反应。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.25, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.5, E: 0.82, type: 'TS', label: 'TS‡' },
      { id: 'P', x: 1, E: 0.08, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'g', label: 'γ 碳取代（Substitution at γ-C）', def: 0,
      options: [
        { label: '=CH₂（本例）', text: 'γ 碳为 CH₂，空阻小，SN2′ 可以与 SN2 竞争。' },
        { label: 'γ,γ-二甲基', dE: { TS1: 0.2 }, text: 'γ 碳上有两个甲基，进攻 γ 碳受阻，SN2′ 变慢，直接 SN2 占优。', jump: 'sn2' },
      ],
    },
    {
      id: 'a', label: 'α 碳取代（Substitution at α-C）', def: 1,
      options: [
        { label: '伯（CH₂Cl）', dE: { TS1: 0.04 }, text: 'α 为伯碳时直接 SN2 很快，SN2′ 通常是次要途径。' },
        { label: '仲（本例）', text: 'α 为仲碳，SN2 与 SN2′ 可以竞争。' },
        { label: '叔（α,α-二甲基）', dE: { TS1: -0.03, P: -0.05 }, text: 'α 位为叔碳，背面 SN2 被阻挡，SN2′ 比例显著上升；若溶剂有利于离解，还可能转为经烯丙基正离子的 SN1/SN1′。', jump: 'sn1-prime' },
      ],
    },
    {
      id: 'nu', label: '亲核试剂（Nucleophile）', def: 0,
      options: [
        { label: 'HO⁻', text: 'HO⁻：在本底物上 SN2 与 SN2′ 产物通常混合。' },
        { label: 'R₂CuLi（铜试剂）', dE: { TS1: -0.12 }, text: '有机铜试剂对烯丙基体系有明显的 γ 选择性（SN2′），且多为 anti 进攻（与本动画的 syn 不同）。' },
      ],
    },
  ],
  caveats: [
    '立体化学随体系变化，存在争议：对不少中性或硬亲核试剂，研究观察到 syn 选择性（亲核试剂与离去基团位于烯丙体系同一面）；有机铜试剂则多为 anti。本动画按 syn 进攻绘制，并用 LUMO 的相位关系作定性解释。',
    'SN2′ 是协同的一步反应，没有中间体；SN1′ 则经过烯丙基正离子。',
    '产物 E/Z 比例取决于底物的反应构象，图中只画了生成 E 式产物的一种构象。',
  ],
};
export default rx;
