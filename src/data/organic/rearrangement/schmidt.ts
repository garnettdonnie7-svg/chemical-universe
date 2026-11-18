import type { Keyframe, Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, vadd, vfrom, vnorm, vsub } from '../../../engine/geom.ts';
import bk, { BECKMANN_N6, BECKMANN_POS, beckmannRing } from './beckmann.ts';

type Pos = Record<string, Vec3>;
/*
 * Schmidt reaction of cyclohexanone: drawn from the iminodiazonium ion R₂C=N–N₂⁺ (formed by carbonyl protonation,
 * HN₃ addition and loss of water). The anti ring carbon migrates to N as N₂ leaves, giving the same nitrilium ion as in
 * the Beckmann rearrangement; the remaining frames reuse the Beckmann geometry (water addition, proton relay, deprotonation).
 */
const P0 = beckmannRing(0);
const T = beckmannRing(0.5, 0.25);
const P7 = beckmannRing(1);
/* N2 on the imine N, anti to C2 (C=N–N ≈ 120°) */
const dNN = bent(vnorm(vsub(P0.C1, BECKMANN_N6)), [0, 0, 1], 120);
const dT = vnorm(vsub(T.N, T.C2));
const dAway = vnorm(vsub(P7.N, P7.C2));
const n2 = (A: Vec3, d: Vec3, r: number): Pos => ({ Na: vfrom(A, d, r), Nb: vfrom(A, d, r + 1.1) });
const PARK_DIR: Vec3 = [-0.2, 0.5, -0.85];
const PARK = n2(P7.N, vnorm(PARK_DIR), 3.6);
void dAway;
/* the two waters wait where they are in the Beckmann nitrilium frame */
const W = BECKMANN_POS[4];
/* the attacking water starts below the plane, out of the way of the departing N2 */
const DOWN: Vec3 = [0, -2.6, 0.5];
const waters: Pos = { Oo: W.Oo, Ho: W.Ho, Hw3: W.Hw3, Ow: vadd(W.Ow, DOWN), Hw1: vadd(W.Hw1, DOWN), Hw2: vadd(W.Hw2, DOWN) };
const POS: Pos[] = [{ ...P0, N: BECKMANN_N6, ...n2(BECKMANN_N6, dNN, 1.25), ...waters }, { ...T, ...n2(T.N, dT, 1.95), ...waters }];
for (let k = 4; k <= 10; k++) POS.push({ ...BECKMANN_POS[k], ...PARK });

const EP = [0, 0.15, 0.3, 0.42, 0.55, 0.65, 0.78, 0.88, 1];
const later: Keyframe[] = bk.keyframes.slice(4).map((kf, i) => ({ ...kf, pos: POS[i + 2], ep: EP[i + 2] }));
later[0] = { ...later[0], text: '得到与 Beckmann 重排相同的环状腈鎓离子（七元环中的弯曲为示意）。水进攻缺电子的 C1。' };
later[2] = { ...later[2], text: '另一分子水作中转：它从 O–H₂⁺ 接过一个质子，同时把自己的一个质子交给 N（图中画成一步协同的接力转移）。' };
later[6] = { ...later[6], text: '得到 ε-己内酰胺，与环己酮肟的 Beckmann 重排产物相同。H₃O⁺ 再生。' };

const lps = bk.lps.map((l) => {
  if (l.id === 'nA') return { id: 'nA', atom: 'N', opp: ['C1', 'Na'] };
  if (l.id === 'oo1') return { id: 'oo1', atom: 'Oo', tet: ['Ho', 'Hw3'] as [string, string], k: 0 as const };
  if (l.id === 'ooN') return { id: 'ooN', atom: 'Oo', tet: ['Ho', 'Hw3'] as [string, string], k: 1 as const };
  if (l.id === 'oo2') return { ...l, on: 0 };
  if (l.id === 'owA') return { id: 'owA', atom: 'Ow', tet: ['Hw1', 'Hw2'] as [string, string], k: 0 as const };
  if (l.id === 'owB') return { id: 'owB', atom: 'Ow', tet: ['Hw1', 'Hw2'] as [string, string], k: 1 as const };
  return l;
});

const rx: Reaction = {
  id: 'schmidt',
  module: 'rearrangement',
  netCharge: 1,
  equation: '环己酮 + HN₃ —H₂SO₄→ ε-己内酰胺 + N₂（图中从亚胺重氮离子开始）',
  view: bk.view,
  atoms: [...bk.atoms, { id: 'Na', el: 'N' }, { id: 'Nb', el: 'N' }],
  bonds: [
    ...bk.bonds.map((b) => (b.a === 'Ow' && b.b === 'Hw3' ? { ...b, o: 0 } : b.a === 'Oo' && b.b === 'Hw3' ? { ...b, o: 1 } : b.a === 'N' && b.b === 'Oo' ? { ...b, o: 0 } : b)),
    { a: 'N', b: 'Na', o: 1 }, { a: 'Na', b: 'Nb', o: 3 },
  ],
  lps: [...lps, { id: 'naL', atom: 'Na', toward: 'N', on: 0 }, { id: 'nbL', atom: 'Nb', away: 'Na' }],
  orbitals: [
    {
      id: 'mig',
      lobes: [{ between: ['C1', 'C2'], w: 0.5, ph: 1 }, { at: 'N', away: 'Na', len: 0.85, w: 0.52, ph: 1 }, { at: 'Na', away: 'N', len: 0.55, w: 0.4, ph: -1 }],
      nodes: [{ between: ['N', 'Na'], f: 0.45, r: 0.6 }],
    },
    ...bk.orbitals.filter((o) => o.id === 'add'),
  ],
  arrows: [
    { id: 'm1', from: { bond: ['C1', 'C2'] }, to: { bond: ['N', 'C2'] }, side: [0, 1, 0], bend: 0.5 },
    { id: 'm2', from: { bond: ['N', 'Na'] }, to: { atom: 'Na' }, side: [0, 1, 0], bend: 0.4 },
    { id: 'm3', from: { lp: 'nA' }, to: { bond: ['C1', 'N'] }, side: [0, 1, 0], bend: 0.4 },
    ...bk.arrows.filter((a) => !['p1', 'p2', 'm1', 'm2', 'm3'].includes(a.id)),
  ],
  keyframes: [
    {
      title: '亚胺重氮离子（Iminodiazonium ion）', pos: POS[0], q: { Na: '+' }, arrows: ['m1', 'm2', 'm3'], orbs: ['mig'], ep: 0,
      text: '前几步（C=O 质子化、HN₃ 加成得到质子化的叠氮醇、失水）没有画出。与 N–N₂⁺ 反式的环碳 C2 迁移到 N 上，同时放出 N₂。',
      orb: 'C1–C2 σ 键与 N–N₂⁺ σ* 反式共平面：C2 从背面进入 N，N₂ 离去（与 Beckmann 重排中的反式迁移相同）。',
    },
    {
      title: '过渡态 1（TS1‡，迁移与失去 N₂ 协同，决速步）', ts: true, pos: POS[1], bonds: { 'C1-C2': 0.5, 'N-C2': 0.5, 'N-Na': 0.5, 'C1-N': 2.5 }, lp: { nA: 0.5, naL: 0.5 }, q: { N: 'δ+', Na: 'δ+' }, arrows: ['m1', 'm2', 'm3'], orbs: ['mig'], ep: EP[1],
      text: '六元环扩成含 N 的七元环；N₂ 是极好的离去基团。',
    },
    { ...later[0], bonds: { 'C1-C2': 0, 'N-C2': 1, 'N-Na': 0, 'C1-N': 3 }, lp: { nA: 0, naL: 1 } },
    ...later.slice(1),
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.6, type: 'R', label: '亚胺重氮离子' },
      { id: 'TS1', x: 0.15, E: 0.85, type: 'TS', label: 'TS1‡（迁移，决速）' },
      { id: 'I1', x: 0.3, E: 0.5, type: 'I', label: '腈鎓离子' },
      { id: 'TS2', x: 0.42, E: 0.56, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.55, E: 0.38, type: 'I', label: 'C–OH₂⁺' },
      { id: 'TS3', x: 0.65, E: 0.45, type: 'TS', label: 'TS3‡' },
      { id: 'I3', x: 0.78, E: 0.25, type: 'I', label: 'C=N⁺H' },
      { id: 'TS4', x: 0.88, E: 0.31, type: 'TS', label: 'TS4‡' },
      { id: 'P', x: 1, E: 0.05, type: 'P', label: '己内酰胺 + N₂' },
    ],
  },
  factors: [
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '酮（本例）', text: '扩环 / 插入 NH，得到酰胺（内酰胺）。不对称酮中，体积较大的基团倾向于处在与 N₂⁺ 反式的位置而迁移（待核实）。' },
        { label: '羧酸', text: '酰基正离子与 HN₃ 生成酰基叠氮类中间体，重排后得到少一个碳的胺（与 Curtius 重排相关）。', jump: 'curtius' },
        { label: '醛', text: '常以生成腈为主（待核实）。' },
      ],
    },
    {
      id: 'rel', label: '与 Beckmann 重排比较', def: 0,
      options: [
        { label: 'Schmidt（本例）', text: '离去基团是 N₂，由酮一步得到酰胺，不需要先制备肟。' },
        { label: 'Beckmann', text: '离去基团是 H₂O（或磺酸根），由肟出发；腈鎓离子之后的步骤相同。', jump: 'beckmann' },
      ],
    },
  ],
  caveats: [
    '从亚胺重氮离子开始；C=O 质子化、HN₃ 加成、失水等前置步骤没有画出。HN₃ 有剧毒、易爆。',
    '腈鎓离子之后的几何与 Beckmann 重排（R07）相同：腈鎓离子在七元环中画成弯曲的；亚氨酸→酰胺画成经一个水分子的协同接力质子转移。',
  ],
};
export default rx;
