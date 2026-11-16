import type { LpDef, LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { merge, tet3, vadd, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { avgPos } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Z: Vec3 = [0, 0, 1];
/* propane in the xy plane, C2 at the origin; Hs (+z, abstracted) and Ht (-z) on C2 */
const d1 = vnorm([-0.829, -0.559, 0]);
const d3 = vnorm([0.829, -0.559, 0]);
const C2: Vec3 = [0, 0, 0];
const hUp = vnorm([0, 0.577, 0.816]);
const hDn = vnorm([0, 0.577, -0.816]);
const hPl: Vec3 = [0, 1, 0];
const base: Pos = { C2, C1: vmul(d1, 1.53), C3: vmul(d3, 1.53) };
tet3(d1, Z, 0).forEach((d, k) => (base['H1' + 'abc'[k]] = vfrom(base.C1, d, 1.09)));
tet3(d3, Z, 0).forEach((d, k) => (base['H3' + 'abc'[k]] = vfrom(base.C3, d, 1.09)));
const zN = vnorm([0, 0.3, -1]);
const cl2Dir = vnorm([0.3, 0.2, -1]);
const P: Pos[] = [
  merge(base, { Hs: vfrom(C2, hUp, 1.09), Ht: vfrom(C2, hDn, 1.09), Cla: [-1.6, 3.4, 2.2], Clb: [-3.59, 3.4, 2.2], Clc: vfrom(C2, cl2Dir, 4.0), Cld: vfrom(C2, cl2Dir, 5.99) }),
  merge(base, { Hs: vfrom(C2, hUp, 1.09), Ht: vfrom(C2, hDn, 1.09), Cla: [-1.0, 3.3, 2.6], Clb: [-4.2, 3.6, 1.8], Clc: vfrom(C2, cl2Dir, 4.0), Cld: vfrom(C2, cl2Dir, 5.99) }),
  merge(base, { Hs: vfrom(C2, hUp, 1.09), Ht: vfrom(C2, hDn, 1.09), Cla: vfrom(C2, hUp, 3.2), Clb: [-4.2, 3.6, 1.8], Clc: vfrom(C2, cl2Dir, 4.0), Cld: vfrom(C2, cl2Dir, 5.99) }),
  merge(base, { Hs: vfrom(C2, hUp, 1.4), Ht: vfrom(C2, vnorm(vlerp(hDn, hPl, 0.5)), 1.09), Cla: vfrom(C2, hUp, 2.85), Clb: [-4.2, 3.6, 1.8], Clc: vfrom(C2, cl2Dir, 4.0), Cld: vfrom(C2, cl2Dir, 5.99) }),
  merge(base, { Hs: vfrom(C2, hUp, 2.93), Ht: vfrom(C2, hPl, 1.08), Cla: vfrom(C2, hUp, 4.2), Clb: [-4.2, 3.6, 1.8], Clc: vfrom(C2, [0, 0, -1], 3.0), Cld: vfrom(C2, [0, 0, -1], 4.99) }),
  merge(base, { Hs: vfrom(C2, hUp, 2.93), Ht: vfrom(C2, vnorm(vlerp(hPl, hUp, 0.5)), 1.09), Cla: vfrom(C2, hUp, 4.2), Clb: [-4.2, 3.6, 1.8], Clc: vfrom(C2, zN, 2.35), Cld: vfrom(C2, zN, 4.65) }),
  merge(base, { Hs: vfrom(C2, hUp, 2.93), Ht: vfrom(C2, hUp, 1.09), Cla: vfrom(C2, hUp, 4.2), Clb: [-3.8, 2.8, -0.8], Clc: vfrom(C2, hDn, 1.8), Cld: [-2.4, 1.2, -2.8] }),
  merge(base, { Hs: vfrom(C2, hUp, 2.93), Ht: vfrom(C2, hUp, 1.09), Cla: vfrom(C2, hUp, 4.2), Clb: [-3.6, 2.5, -1.4], Clc: vfrom(C2, hDn, 1.8), Cld: [-2.4, 1.4, -2.8] }),
];
/* the HCl formed drifts away from the +z face so that the remaining C–H (Ht) can take it in the planar radical */
[5, 6, 7].forEach((k) => {
  const ClaP = vadd(vfrom(C2, hUp, 4.4), [1.8, 0.5, 0]);
  P[k].Cla = ClaP;
  P[k].Hs = vfrom(ClaP, vsub(C2, ClaP), 1.27);
});
/* three lone pairs on a terminal Cl, pointing away from `from` */
const L = (id: string, atom: string, from: string): LpDef[] => [0, 120, 240].map((az, i) => ({ id: id + i, atom, away: from, ang: 70.5, az, hint: Z }));
const S = (id: string, from: string): Record<string, LpMode> => {
  const o: Record<string, LpMode> = {};
  [0, 120, 240].forEach((az, i) => (o[id + i] = { away: from, ang: 70.5, az, hint: Z }));
  return o;
};

const rx: Reaction = {
  id: 'radical-halogenation',
  module: 'substitution',
  netCharge: 0,
  equation: 'CH₃CH₂CH₃ + Cl₂ →(hν) CH₃CHClCH₃ + HCl（以夺取仲 H 为例）',
  view: { target: [-0.8, 1.2, 0], dir: [0.35, 0.3, 1], dist: 19 },
  atoms: [
    { id: 'C1', el: 'C' }, { id: 'C2', el: 'C' }, { id: 'C3', el: 'C' }, { id: 'Hs', el: 'H' }, { id: 'Ht', el: 'H' },
    ...['H1a', 'H1b', 'H1c', 'H3a', 'H3b', 'H3c'].map((id) => ({ id, el: 'H' })),
    ...['Cla', 'Clb', 'Clc', 'Cld'].map((id) => ({ id, el: 'Cl' })),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C2', b: 'Hs', o: 1 }, { a: 'C2', b: 'Ht', o: 1 },
    ...['H1a', 'H1b', 'H1c'].map((h) => ({ a: 'C1', b: h, o: 1 })),
    ...['H3a', 'H3b', 'H3c'].map((h) => ({ a: 'C3', b: h, o: 1 })),
    { a: 'Cla', b: 'Clb', o: 1 }, { a: 'Cla', b: 'Hs', o: 0 }, { a: 'Clc', b: 'Cld', o: 1 }, { a: 'C2', b: 'Clc', o: 0 }, { a: 'Clb', b: 'Cld', o: 0 },
  ],
  lps: [
    ...L('cla', 'Cla', 'Clb'), ...L('clb', 'Clb', 'Cla'), ...L('clc', 'Clc', 'Cld'), ...L('cld', 'Cld', 'Clc'),
    { id: 'claR', atom: 'Cla', toward: 'Clb', e: 1, on: 0 },
    { id: 'clbR', atom: 'Clb', toward: 'Cla', e: 1, on: 0 },
    { id: 'cldR', atom: 'Cld', toward: 'Clc', e: 1, on: 0 },
    { id: 'c2R', atom: 'C2', perp: ['C3', 'C1'], e: 1, on: 0 },
  ],
  orbitals: [
    { id: 'habs', lobes: [{ at: 'Cla', toward: 'Hs', len: 0.95, w: 0.56, ph: 1 }, { at: 'Cla', away: 'Hs', len: 0.6, w: 0.4, ph: -1 }, { between: ['C2', 'Hs'], w: 0.5, ph: 1 }] },
    {
      id: 'somo',
      lobes: [
        { at: 'C2', perp: ['C3', 'C1'], len: 1.1, w: 0.66, ph: 1 }, { at: 'C2', perp: ['C1', 'C3'], len: 1.1, w: 0.66, ph: -1 },
        { at: 'Clc', toward: 'C2', len: 0.6, w: 0.42, ph: 1 }, { at: 'Clc', toward: 'Cld', len: 0.5, w: 0.36, ph: -1 }, { at: 'Cld', toward: 'Clc', len: 0.5, w: 0.36, ph: 1 },
      ],
      nodes: [{ between: ['Clc', 'Cld'], f: 0.5, r: 0.55 }],
    },
  ],
  arrows: [
    { id: 'r1', from: { bond: ['Cla', 'Clb'] }, to: { atom: 'Cla', off: [0.2, 0.6, 0] }, half: true, side: [0, 1, 0], bend: 0.45 },
    { id: 'r2', from: { bond: ['Cla', 'Clb'] }, to: { atom: 'Clb', off: [-0.2, 0.6, 0] }, half: true, side: [0, 1, 0], bend: 0.45 },
    { id: 'r3', from: { lp: 'claR' }, to: { bond: ['Cla', 'Hs'] }, half: true, side: [1, 0, 0] },
    { id: 'r4', from: { bond: ['C2', 'Hs'] }, to: { bond: ['Cla', 'Hs'] }, half: true, side: [-1, 0, 0], bend: 0.4 },
    { id: 'r5', from: { bond: ['C2', 'Hs'] }, to: { atom: 'C2', off: [0.45, 0.1, 0] }, half: true, side: [0, 0, 1], bend: 0.35 },
    { id: 'r6', from: { lp: 'c2R' }, to: { bond: ['C2', 'Clc'] }, half: true, side: [1, 0, 0] },
    { id: 'r7', from: { bond: ['Clc', 'Cld'] }, to: { bond: ['C2', 'Clc'] }, half: true, side: [-1, 0, 0], bend: 0.4 },
    { id: 'r8', from: { bond: ['Clc', 'Cld'] }, to: { atom: 'Cld' }, half: true, side: [1, 0, 0], bend: 0.4 },
    { id: 'r9', from: { lp: 'cldR' }, to: { bond: ['Clb', 'Cld'] }, half: true, side: [0, 1, 0] },
    { id: 'r10', from: { lp: 'clbR' }, to: { bond: ['Clb', 'Cld'] }, half: true, side: [0, -1, 0] },
  ],
  keyframes: [
    {
      title: '链引发（Initiation, hν）', pos: P[0], arrows: ['r1', 'r2'], ep: 0,
      text: '光照使 Cl–Cl 键均裂（homolysis），每个 Cl 各带走一个电子（鱼钩箭头表示单电子移动）。引发步骤需要光能或热能，不画在能量图中。',
    },
    {
      title: '两个 Cl•（Chlorine radicals）', pos: P[1], bonds: { 'Cla-Clb': 0 }, lp: { claR: 1, clbR: 1 }, q: { Cla: '•', Clb: '•' }, radicals: ['Cla', 'Clb'], ep: 0.02,
      text: '生成两个氯自由基。它们是链载体（chain carrier），浓度很低。',
    },
    {
      title: '链增长 1：夺氢（H abstraction）', pos: P[2], lpSpec: { claR: { toward: 'Hs' }, ...S('cla', 'Hs') }, q: { Cla: '•', Clb: '•' }, arrows: ['r3', 'r4', 'r5'], orbs: ['habs'], radicals: ['Cla', 'Clb'], ep: 0.15,
      text: 'Cl• 夺取丙烷仲碳上的 H，生成 HCl 和异丙基自由基。',
      orb: 'Cl• 的 SOMO（半满的 p 轨道）与 C–H σ 键重叠：Cl 用一个电子、C–H 键贡献一个电子形成 H–Cl 键，剩下的一个电子留在碳上。',
    },
    {
      title: '过渡态 1（TS1‡）', ts: true, pos: P[3], bonds: { 'C2-Hs': 0.5, 'Cla-Hs': 0.5 }, lp: { claR: 0.4, c2R: 0.4 }, q: { Cla: 'δ•', C2: 'δ•', Clb: '•' }, arrows: ['r3', 'r4', 'r5'], orbs: ['habs'], ep: 0.3,
      text: 'Cl 与 C 共享正在转移的 H。对 Cl•，这一步略放热，过渡态出现得早、像反应物（Hammond 假说），所以对 1°/2°/3° H 的区分不大。',
    },
    {
      title: '异丙基自由基（Alkyl radical）', pos: P[4], bonds: { 'C2-Hs': 0, 'Cla-Hs': 1 }, lp: { claR: 0, c2R: 1 }, q: { C2: '•', Clb: '•' }, arrows: ['r6', 'r7', 'r8'], orbs: ['somo'], radicals: ['C2', 'Clb'], exceptions: { C2: 'radical' }, ep: 0.5,
      text: '仲碳自由基近似平面，单电子在垂直于 C–C–C 平面的 p 轨道中。链增长 2：它从 Cl₂ 上夺取一个 Cl 原子。',
      orb: '烷基自由基的 SOMO 与 Cl–Cl 的 σ*（两个 Cl 之间有节面）在靠近碳的一端重叠，生成 C–Cl 键并放出新的 Cl•。',
    },
    {
      title: '过渡态 2（TS2‡）', ts: true, pos: P[5], bonds: { 'C2-Clc': 0.5, 'Clc-Cld': 0.5 }, lp: { c2R: 0.5, cldR: 0.4 }, q: { C2: 'δ•', Cld: 'δ•', Clb: '•' }, arrows: ['r6', 'r7', 'r8'], orbs: ['somo'], ep: 0.68,
      text: 'C–Cl 键形成、Cl–Cl 键断裂。这一步能垒很低。',
    },
    {
      title: '产物 + 新的 Cl•', pos: P[6], bonds: { 'C2-Clc': 1, 'Clc-Cld': 0 }, lp: { c2R: 0, cldR: 1 }, lpSpec: { ...S('clc', 'C2'), cldR: { toward: 'Clb' }, clbR: { toward: 'Cld' } }, q: { Cld: '•', Clb: '•' }, arrows: ['r9', 'r10'], radicals: ['Clb', 'Cld'], ep: 0.82,
      text: '得到 2-氯丙烷和新的 Cl•，新 Cl• 回到第 1 步，链继续。图中演示一种链终止：两个 Cl• 结合。',
    },
    {
      title: '自由基结合（TS3‡）', ts: true, pos: avgPos(P[6], P[7], 0.5), bonds: { 'Clb-Cld': 0.5 }, lp: { cldR: 0.5, clbR: 0.5 }, q: { Clb: 'δ•', Cld: 'δ•' }, arrows: ['r9', 'r10'], ep: 0.9,
      text: '两个 Cl• 的单电子配对成键。自由基结合几乎没有能垒（图中的小能垒只是示意）。',
    },
    {
      title: '链终止（Termination）', pos: P[7], bonds: { 'Clb-Cld': 1 }, lp: { cldR: 0, clbR: 0 }, lpSpec: { ...S('cld', 'Clb'), ...S('clb', 'Cld') }, ep: 1,
      text: '两个自由基结合使链终止。其他终止方式还有 R• + Cl•、R• + R•。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.6, type: 'R', label: 'Cl• + RH' },
      { id: 'TS1', x: 0.3, E: 0.72, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.5, E: 0.62, type: 'I', label: 'R• + HCl' },
      { id: 'TS2', x: 0.68, E: 0.66, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.82, E: 0.3, type: 'I', label: 'RCl + Cl•' },
      { id: 'TS3', x: 0.9, E: 0.32, type: 'TS', label: '‡' },
      { id: 'P', x: 1, E: 0.05, type: 'P', label: '终止' },
    ],
  },
  factors: [
    { id: 'x', label: '卤素（Halogen）', def: 0, options: [{ label: 'Cl₂（本例）' }, { label: 'Br₂' }] },
    { id: 'h', label: '被夺取的 H（Type of H）', def: 0, options: [{ label: '2° H（本例）' }, { label: '1° H' }, { label: '3° H' }] },
  ],
  evalFactors(sel) {
    const br = sel.x === 1;
    const h = ['2', '1', '3'][sel.h ?? 0];
    const dE: Record<string, number> = {};
    const lines: { f: string; t: string }[] = [];
    if (br) {
      Object.assign(dE, { TS1: 0.14, I1: 0.16, TS2: -0.02, I2: 0.12, TS3: 0.12 });
      lines.push({ f: '卤素', t: 'Br• 夺氢吸热，过渡态出现得晚、更像自由基产物（Hammond 假说），所以对 C–H 键强度差异非常敏感：选择性远高于氯化。Br₂ 本身较弱，第二步仍放热。' });
    } else lines.push({ f: '卤素', t: 'Cl• 夺氢略放热，过渡态早，对不同 H 区分不大，选择性低、反应快。' });
    const k = br ? 2.2 : 1;
    if (h === '1') {
      dE.TS1 = (dE.TS1 ?? 0) + 0.03 * k;
      dE.I1 = (dE.I1 ?? 0) + 0.04 * k;
      lines.push({ f: 'H 的类型', t: '伯 H：C–H 键更强，生成的伯自由基较不稳定。' });
    } else if (h === '3') {
      dE.TS1 = (dE.TS1 ?? 0) - 0.02 * k;
      dE.I1 = (dE.I1 ?? 0) - 0.04 * k;
      lines.push({ f: 'H 的类型', t: '叔 H：生成的叔自由基最稳定（超共轭），夺氢最快。' });
    } else lines.push({ f: 'H 的类型', t: '仲 H（本例）。' });
    lines.push({
      f: '选择性',
      t: br
        ? '溴化中每个 H 的相对活性约为 3°:2°:1° ≈ 1600:80:1（量级，随温度变化，待核实）；丙烷溴化几乎只得到 2-溴丙烷（约 97%）。'
        : '氯化（室温）中每个 H 的相对活性约为 3°:2°:1° ≈ 5:4:1（待核实）；丙烷有 6 个伯 H、2 个仲 H，统计因素使 1-氯丙烷与 2-氯丙烷约为 45:55。',
    });
    return { dE, lines, jumps: [] };
  },
  caveats: [
    '能量图只画链增长两步和一种终止；链引发需要光或热，其能量远高于图中范围，未画出。',
    '链很长时，每次引发可生成成百上千个产物分子；O₂ 等自由基捕获剂会使链终止。',
    '相对活性数值是常见教材中的量级，随温度和条件变化，待核实。',
  ],
};
export default rx;
