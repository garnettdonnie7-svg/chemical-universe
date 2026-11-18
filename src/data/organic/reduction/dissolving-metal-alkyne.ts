import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { tet3, vdot, vfrom, vlerp, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
/*
 * 2-Butyne along x in the xy plane (C1 left, C2 right). Na1 / Na2 (in front / behind, ±z) each give one electron;
 * NH3 #1 (upper left) protonates C1, NH3 #2 (lower right) protonates C2. The radical anion and the vinyl radical
 * are trans-bent (C1's methyl down, C2's methyl up), so the second H lands trans to the first: (E)-2-butene.
 */
const C1: Vec3 = [-0.67, 0, 0];
const C2: Vec3 = [0.67, 0, 0];
const D = (x: number, y: number): Vec3 => vnorm([x, y, 0]);
/* methyl hydrogens: continuous roll per methyl */
const last: Record<string, Vec3[]> = {};
function methyl(key: string, C: Vec3, from: Vec3, ids: string[], roll0: number): Pos {
  const d = vnorm(vsub(C, from));
  let best = tet3(d, [0, 0, 1], roll0);
  if (last[key]) {
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const t = tet3(d, [0, 0, 1], r);
      const sc = t.reduce((s, x, i) => s + vdot(x, last[key][i]), 0);
      if (sc > bs) [bs, best] = [sc, t];
    }
  }
  last[key] = best;
  return Object.fromEntries(ids.map((h, i) => [h, vfrom(C, best[i], 1.09)]));
}
/* carbon skeleton: s1 / s2 = bend of C1 / C2 substituents (0 linear … 1 trigonal 120°); L = C–C */
function skeleton(L: number, s1: number, s2: number): Pos {
  const c1: Vec3 = [-L / 2, 0, 0];
  const c2: Vec3 = [L / 2, 0, 0];
  const m1 = vnorm(vlerp([-1, 0, 0], D(-0.5, -0.866), s1));
  const m2 = vnorm(vlerp([1, 0, 0], D(0.5, 0.866), s2));
  const p: Pos = { C1: c1, C2: c2, Cm1: vfrom(c1, m1, 1.48), Cm2: vfrom(c2, m2, 1.48) };
  return { ...p, ...methyl('1', p.Cm1, c1, ['Hm1', 'Hm2', 'Hm3'], 0), ...methyl('2', p.Cm2, c2, ['Hm4', 'Hm5', 'Hm6'], 60) };
}
/* ammonia: N with Ha pointing at `target`, two other H tetrahedral */
function nh3(N: Vec3, target: Vec3, ids: string[], onlyTwo = false): Pos {
  const d = vnorm(vsub(target, N));
  const t = tet3(vnorm(vsub(N, target)), [0, 0, 1], 0);
  const o: Pos = {};
  if (!onlyTwo) o[ids[0]] = vfrom(N, d, 1.01);
  o[ids[1]] = vfrom(N, t[0], 1.01);
  o[ids[2]] = vfrom(N, t[1], 1.01);
  return o;
}
const slot1 = D(-0.5, 0.866); /* C1's free sp2 slot: up-left */
const slot2 = D(0.5, -0.866); /* C2's free sp2 slot: down-right */
const NA1: Vec3 = [-0.9, 2.4, 1.6];
const NA2: Vec3 = [0.9, -2.4, -1.6];
const NA1off: Vec3 = [-0.9, 3.2, 2.3];
const NA2off: Vec3 = [0.9, -3.2, -2.3];

const F: Pos[] = [];
/* ammonia molecules: distance of N from C1 / C2 per frame (3.5 far, 2.6 in the protonation TS, 3.0 after) */
const amm = (d1: number, d2: number, h1: number | null, h2: number | null): Pos => {
  const N1 = vfrom(C1, slot1, d1);
  const N2 = vfrom(C2, slot2, d2);
  const o: Pos = { N1, ...nh3(N1, C1, ['Hn1', 'Hn2', 'Hn3']), N2, ...nh3(N2, C2, ['Hn4', 'Hn5', 'Hn6']) };
  if (h1 !== null) o.Hn1 = vfrom(C1, slot1, h1);
  if (h2 !== null) o.Hn4 = vfrom(C2, slot2, h2);
  return o;
};
F[0] = { ...skeleton(1.2, 0, 0), Na1: NA1, Na2: NA2, ...amm(3.6, 3.6, null, null) };
F[1] = { ...skeleton(1.25, 0.45, 0.45), Na1: vlerp(NA1, NA1off, 0.5), Na2: NA2, ...amm(3.4, 3.6, null, null) };
F[2] = { ...skeleton(1.3, 0.85, 0.85), Na1: NA1off, Na2: NA2, ...amm(3.2, 3.6, null, null) };
F[3] = { ...skeleton(1.31, 0.95, 0.88), Na1: NA1off, Na2: NA2, ...amm(2.75, 3.6, 1.45, null) };
F[4] = { ...skeleton(1.32, 1, 0.9), Na1: NA1off, Na2: NA2, ...amm(3.05, 3.4, 1.09, null) };
F[5] = { ...skeleton(1.33, 1, 0.95), Na1: NA1off, Na2: vlerp(NA2, NA2off, 0.5), ...amm(3.05, 3.3, 1.09, null) };
F[6] = { ...skeleton(1.34, 1, 1), Na1: NA1off, Na2: NA2off, ...amm(3.05, 3.2, 1.09, null) };
F[7] = { ...skeleton(1.34, 1, 1), Na1: NA1off, Na2: NA2off, ...amm(3.05, 2.75, 1.09, 1.45) };
F[8] = { ...skeleton(1.34, 1, 1), Na1: NA1off, Na2: NA2off, ...amm(3.05, 3.05, 1.09, 1.09) };
/* the skeleton puts C1 / C2 at ±L/2; re-attach the transferred H to the actual carbons */
for (const f of F) {
  const r1 = Math.hypot(...vsub(f.Hn1, vfrom(C1, slot1, 0)));
  if (r1 < 1.6) f.Hn1 = vfrom(f.C1, slot1, r1);
  const r2 = Math.hypot(...vsub(f.Hn4, vfrom(C2, slot2, 0)));
  if (r2 < 1.6) f.Hn4 = vfrom(f.C2, slot2, r2);
}

const radicalNa = (on1: boolean, on2: boolean) => [...(on1 ? ['Na1'] : []), ...(on2 ? ['Na2'] : [])];
const rx: Reaction = {
  id: 'dissolving-metal-alkyne',
  module: 'reduction',
  netCharge: 0,
  equation: '2-丁炔 + 2 Na + 2 NH₃ →（液 NH₃，−33 °C）(E)-2-丁烯 + 2 NaNH₂',
  view: { target: [0, 0, 0.3], dir: [0.15, 0.25, 1], dist: 15 },
  atoms: [
    ...['C1', 'C2', 'Cm1', 'Cm2'].map((id) => ({ id, el: 'C' })), ...['Hm1', 'Hm2', 'Hm3', 'Hm4', 'Hm5', 'Hm6'].map((id) => ({ id, el: 'H' })),
    { id: 'Na1', el: 'Na' }, { id: 'Na2', el: 'Na' }, { id: 'N1', el: 'N' }, { id: 'N2', el: 'N' }, ...['Hn1', 'Hn2', 'Hn3', 'Hn4', 'Hn5', 'Hn6'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 3 }, { a: 'C1', b: 'Cm1', o: 1 }, { a: 'C2', b: 'Cm2', o: 1 },
    ...['1', '2', '3'].map((k) => ({ a: 'Cm1', b: 'Hm' + k, o: 1 })), ...['4', '5', '6'].map((k) => ({ a: 'Cm2', b: 'Hm' + k, o: 1 })),
    ...['1', '2', '3'].map((k) => ({ a: 'N1', b: 'Hn' + k, o: 1 })), ...['4', '5', '6'].map((k) => ({ a: 'N2', b: 'Hn' + k, o: 1 })),
    { a: 'C1', b: 'Hn1', o: 0 }, { a: 'C2', b: 'Hn4', o: 0 },
  ],
  lps: [
    { id: 'na1', atom: 'Na1', toward: 'C1', e: 1 }, { id: 'na2', atom: 'Na2', toward: 'C2', e: 1 },
    { id: 'c1L', atom: 'C1', dir: [-0.5, 0.866, 0], on: 0 },
    { id: 'c2R', atom: 'C2', dir: [0.5, -0.866, 0], e: 1, on: 0 }, { id: 'c2L', atom: 'C2', dir: [0.5, -0.866, 0], on: 0 },
    { id: 'n1', atom: 'N1', opp: ['Hn1', 'Hn2', 'Hn3'] }, { id: 'n1b', atom: 'N1', toward: 'C1', on: 0 },
    { id: 'n2', atom: 'N2', opp: ['Hn4', 'Hn5', 'Hn6'] }, { id: 'n2b', atom: 'N2', toward: 'C2', on: 0 },
  ],
  orbitals: [
    {
      /* in-plane π* (LUMO) of the alkyne that receives the electron; occupying it favours trans-bending */
      id: 'pistar',
      lobes: [
        { at: 'C1', dir: [0, 1, 0], len: 0.85, w: 0.5, ph: 1 }, { at: 'C1', dir: [0, -1, 0], len: 0.85, w: 0.5, ph: -1 },
        { at: 'C2', dir: [0, 1, 0], len: 0.85, w: 0.5, ph: -1 }, { at: 'C2', dir: [0, -1, 0], len: 0.85, w: 0.5, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'C2'], f: 0.5, r: 0.5 }],
    },
  ],
  arrows: [
    { id: 's1', from: { lp: 'na1' }, to: { bond: ['C1', 'C2'] }, side: [0, 1, 0], half: true },
    { id: 'p1', from: { lp: 'c1L' }, to: { atom: 'Hn1' }, side: [-1, 0, 0] },
    { id: 'p2', from: { bond: ['N1', 'Hn1'] }, to: { atom: 'N1' }, side: [0, 0, 1], bend: 0.45 },
    { id: 's2', from: { lp: 'na2' }, to: { atom: 'C2' }, side: [0, -1, 0], half: true },
    { id: 'p3', from: { lp: 'c2L' }, to: { atom: 'Hn4' }, side: [1, 0, 0] },
    { id: 'p4', from: { bond: ['N2', 'Hn4'] }, to: { atom: 'N2' }, side: [0, 0, 1], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '2-丁炔 + Na + 液 NH₃', pos: F[0], radicals: radicalNa(true, true), arrows: ['s1'], orbs: ['pistar'], ep: 0,
      text: 'Na 在液氨中放出溶剂化电子（深蓝色溶液）。第一步：一个电子转移到炔烃的 π* 轨道上（单电子转移，鱼钩箭头）。',
      orb: '电子进入面内的 π*（LUMO，两个碳反相，定性示意）。占据 π* 后，C–C 键级降低，两端取代基向相反方向弯曲（反式弯曲）可以降低能量。',
    },
    {
      title: '过渡态 1（TS1‡，单电子转移）', ts: true, pos: F[1], bonds: { 'C1-C2': 2.5 }, lp: { na1: 0.5, c1L: 0.5, c2R: 0.5 }, q: { Na1: 'δ+', C1: 'δ−' }, radicals: ['Na2'], arrows: ['s1'], orbs: ['pistar'], ep: 0.12,
      text: '炔烃开始弯曲。',
    },
    {
      title: '自由基负离子（反式弯曲）', pos: F[2], bonds: { 'C1-C2': 2 }, lp: { na1: 0, c1L: 1, c2R: 1 }, q: { Na1: '+', C1: '−' }, radicals: ['C2', 'Na2'], exceptions: { C2: 'radical' }, arrows: ['p1', 'p2'], ep: 0.25,
      text: '负电荷与单电子分处两个碳，取反式弯曲以减小排斥（两个甲基在双键两侧）。碳负离子端被 NH₃ 质子化。',
    },
    {
      title: '过渡态 2（TS2‡，第一次质子化，决速）', ts: true, pos: F[3], bonds: { 'C1-Hn1': 0.5, 'N1-Hn1': 0.5 }, lp: { c1L: 0.5, n1b: 0.5 }, q: { Na1: '+', C1: 'δ−', N1: 'δ−' }, radicals: ['C2', 'Na2'], arrows: ['p1', 'p2'], ep: 0.38,
      text: 'NH₃ 的酸性很弱，质子化较慢（决速步的判断待核实）。',
    },
    {
      title: '乙烯基自由基（反式）', pos: F[4], bonds: { 'C1-Hn1': 1, 'N1-Hn1': 0 }, lp: { c1L: 0, n1b: 1 }, q: { Na1: '+', N1: '−' }, radicals: ['C2', 'Na2'], exceptions: { C2: 'radical' }, arrows: ['s2'], ep: 0.5,
      text: '乙烯基自由基的反式构型更稳定，且在第二次电子转移之前来得及达到平衡，所以构型由此确定。',
    },
    {
      title: '过渡态 3（TS3‡，第二次单电子转移）', ts: true, pos: F[5], lp: { na2: 0.5, c2R: 0.5, c2L: 0.5 }, q: { Na1: '+', N1: '−', Na2: 'δ+', C2: 'δ−' }, radicals: [], arrows: ['s2'], ep: 0.6,
      text: '第二个 Na 给出电子。',
    },
    {
      title: '乙烯基负离子（反式）', pos: F[6], lp: { na2: 0, c2R: 0, c2L: 1 }, q: { Na1: '+', Na2: '+', N1: '−', C2: '−' }, arrows: ['p3', 'p4'], ep: 0.7,
      text: '乙烯基负离子的孤对电子在 sp² 轨道上，构型稳定，不会翻转。',
    },
    {
      title: '过渡态 4（TS4‡，第二次质子化）', ts: true, pos: F[7], bonds: { 'C2-Hn4': 0.5, 'N2-Hn4': 0.5 }, lp: { c2L: 0.5, n2b: 0.5 }, q: { Na1: '+', Na2: '+', N1: '−', C2: 'δ−', N2: 'δ−' }, arrows: ['p3', 'p4'], ep: 0.82,
      text: '第二个 H 加到与第一个 H 相反的一侧。',
    },
    {
      title: '(E)-2-丁烯 + 2 NaNH₂', pos: F[8], bonds: { 'C2-Hn4': 1, 'N2-Hn4': 0 }, lp: { c2L: 0, n2b: 1 }, q: { Na1: '+', Na2: '+', N1: '−', N2: '−' }, ep: 1,
      text: '净结果是反式加氢：得到 (E)-烯烃，与 Lindlar 部分氢化的 (Z)-烯烃互补。烯烃不再被还原（其 π* 太高，不能接受电子）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.62, type: 'R', label: '炔烃 + Na' },
      { id: 'TS1', x: 0.12, E: 0.72, type: 'TS', label: 'TS1‡（SET）' },
      { id: 'I1', x: 0.25, E: 0.64, type: 'I', label: '自由基负离子' },
      { id: 'TS2', x: 0.38, E: 0.82, type: 'TS', label: 'TS2‡（质子化，决速）' },
      { id: 'I2', x: 0.5, E: 0.46, type: 'I', label: '乙烯基自由基' },
      { id: 'TS3', x: 0.6, E: 0.52, type: 'TS', label: 'TS3‡（SET）' },
      { id: 'I3', x: 0.7, E: 0.4, type: 'I', label: '乙烯基负离子' },
      { id: 'TS4', x: 0.82, E: 0.48, type: 'TS', label: 'TS4‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '(E)-烯烃' },
    ],
  },
  factors: [
    {
      id: 'cmp', label: '立体化学对照（Stereochemistry）', def: 0,
      options: [
        { label: 'Na / 液 NH₃（本例）', text: '反式加氢 → (E)-烯烃。' },
        { label: 'H₂ / Lindlar', text: '顺式加氢 → (Z)-烯烃。', jump: 'lindlar' },
      ],
    },
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '内炔（本例）', text: '顺利还原为反式烯烃。' },
        { label: '端炔', dE: { TS1: 0.3 }, text: 'NaNH₂ 会把端炔去质子化成炔基负离子，它不再接受电子；需加 (NH₄)₂SO₄ 等质子源（示意）。' },
        { label: '芳环', text: '加入醇作质子源时芳环被还原为 1,4-环己二烯。', jump: 'birch' },
      ],
    },
  ],
  caveats: [
    '溶剂化电子画成从 Na 原子直接转移；液氨溶剂只画出两个参与质子化的 NH₃ 分子。',
    'Na⁺ 与 NH₂⁻ 画成分开的离子。',
  ],
};
export default rx;
