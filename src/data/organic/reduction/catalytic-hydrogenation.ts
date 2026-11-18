import type { BondDef, CycleDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { tet3, vadd, vdot, vfrom, vlerp, vnorm, vsub } from '../../../engine/geom.ts';
import { cyclohexene, lerpPos } from '../helpers.ts';

type Pos = Record<string, Vec3>;

/* ---------- shared Pd surface kit (also used by reduction/lindlar) ---------- */
/* 2 × 3 patch of a Pd surface in the xz plane (y = 0), Pd–Pd 2.75 Å; front row z = +1.4, back row z = −1.4 */
export const PD: Pos = {
  PdA: [-2.75, 0, 1.4], PdB: [0, 0, 1.4], PdC: [2.75, 0, 1.4],
  PdD: [-2.75, 0, -1.4], PdE: [0, 0, -1.4], PdF: [2.75, 0, -1.4],
};
export const PD_ATOMS = Object.keys(PD).map((id) => ({ id, el: 'Pd' }));
/* H2 above PdB → TS (stretched over PdB) → Ha atop PdA, Hb atop PdC */
export const H2_SITES = {
  R: { Ha: [-0.37, 2.4, 1.4] as Vec3, Hb: [0.37, 2.4, 1.4] as Vec3 },
  TS: { Ha: [-0.55, 1.75, 1.4] as Vec3, Hb: [0.55, 1.75, 1.4] as Vec3 },
  ADS: { Ha: [-3.2, 1.55, 1.0] as Vec3, Hb: [3.2, 1.55, 1.0] as Vec3 },
};
/* methyl hydrogens with continuous roll */
export function methylMemo() {
  const last: Record<string, Vec3[]> = {};
  return (key: string, C: Vec3, from: Vec3, ids: string[], roll0 = 0): Pos => {
    const d = vnorm(vsub(C, from));
    let best = tet3(d, [0, 1, 0], roll0);
    if (last[key]) {
      let bs = -Infinity;
      for (let r = 0; r < 120; r += 5) {
        const t = tet3(d, [0, 1, 0], r);
        const sc = t.reduce((s, x, i) => s + vdot(x, last[key][i]), 0);
        if (sc > bs) [bs, best] = [sc, t];
      }
    }
    last[key] = best;
    return Object.fromEntries(ids.map((h, i) => [h, vfrom(C, best[i], 1.09)]));
  };
}
export const SURFACE_CYCLE = (labels: string[], eps: number[], steps: string[]): CycleDef => ({
  title: '催化循环（表面，示意）',
  nodes: labels.map((label, i) => ({ id: 'n' + i, label, ox: 'Pd(0) 表面', ep: eps[i] })),
  steps,
});

/*
 * 1,2-Dimethylcyclohexene from cyclohexene() (C1 left, C2 right, π normal +y, ring behind −z, the helper's vinyl
 * H replaced by methyls in front). It lies flat over PdB; both H atoms arrive from the metal side (the −y face),
 * so they end up cis (syn addition) — the methyls are pushed up together: cis-1,2-dimethylcyclohexane.
 */
const meH = methylMemo();
const TILT = (22 * Math.PI) / 180;
function alkene(L: number, m1: number, m2: number, place: (p: Pos, g: ReturnType<typeof cyclohexene>['g']) => Vec3): { p: Pos; g: ReturnType<typeof cyclohexene>['g'] } {
  const raw = cyclohexene(L, m1, -1, m2, -1);
  /* tilt the ring (behind, −z) upward by TILT about the C1–C2 axis so it clears the back row of Pd */
  const tilt = (v: Vec3): Vec3 => [v[0], v[1] * Math.cos(TILT) - v[2] * Math.sin(TILT), v[1] * Math.sin(TILT) + v[2] * Math.cos(TILT)];
  const p: Pos = Object.fromEntries(Object.entries(raw.p).map(([k, v]) => [k, tilt(v)]));
  const g = { ...raw.g, aX: tilt(raw.g.aX), bX: tilt(raw.g.bX) };
  const shift = place(p, g);
  const q: Pos = {};
  for (const [k, v] of Object.entries(p)) q[k] = vadd(v, shift);
  q.Cm1 = vfrom(q.C1, vsub(p.H1, p.C1), 1.51);
  q.Cm2 = vfrom(q.C2, vsub(p.H2, p.C2), 1.51);
  delete q.H1;
  delete q.H2;
  Object.assign(q, meH('1', q.Cm1, q.C1, ['Hm1', 'Hm2', 'Hm3']), meH('2', q.Cm2, q.C2, ['Hm4', 'Hm5', 'Hm6'], 60));
  return { p: q, g };
}
const above = (h: number) => (p: Pos) => vsub([0, h, 1.4], vlerp(p.C1, p.C2, 0.5));
const F: Pos[] = [];
/* k0: H2 above the surface, the alkene still far above */
F[0] = { ...PD, ...H2_SITES.R, ...alkene(1.34, 0, 0, above(5.2)).p };
F[2] = { ...PD, ...H2_SITES.ADS, ...alkene(1.34, 0, 0, above(3.9)).p };
F[1] = { ...lerpPos(F[0], F[2], 0.5), ...H2_SITES.TS };
/* k4: π-adsorbed over PdB */
F[4] = { ...PD, ...H2_SITES.ADS, ...alkene(1.37, 0.1, 0.1, above(2.32)).p };
F[3] = lerpPos(F[2], F[4], 0.5);
/* k6: half-hydrogenated: Ha on C1 (bottom face), C2 σ-bonded to PdB; C1 sits over the PdA–PdB hollow */
const at = (x: number, y: number) => (p: Pos) => vsub([x, y, 1.4], vlerp(p.C1, p.C2, 0.5));
{
  const a = alkene(1.52, 1, 1, at(0.1, 2.35));
  F[6] = { ...PD, ...a.p, Ha: vfrom(a.p.C1, a.g.aX, 1.09), Hb: H2_SITES.ADS.Hb };
}
/* k5: TS3 — Ha half-way from PdA to C1 */
{
  const a = alkene(1.45, 0.5, 0.5, at(0.05, 2.28));
  F[5] = { ...PD, ...a.p, Ha: vfrom(a.p.C1, a.g.aX, 1.5), Hb: H2_SITES.ADS.Hb };
}
/* k8: cis-1,2-dimethylcyclohexane desorbed (Hb on C2's bottom face) */
{
  const a = alkene(1.54, 1, 1, at(0.1, 4.0));
  F[8] = { ...PD, ...a.p, Ha: vfrom(a.p.C1, a.g.aX, 1.09), Hb: vfrom(a.p.C2, a.g.bX, 1.09) };
}
/* k7: TS4 — Hb coming from PdC to C2's bottom face, C2–Pd stretched */
{
  const a = alkene(1.53, 1, 1, at(0.1, 2.7));
  F[7] = { ...PD, ...a.p, Ha: vfrom(a.p.C1, a.g.aX, 1.09), Hb: vfrom(a.p.C2, a.g.bX, 1.5) };
}

const CH2 = ['3', '4', '5', '6'];
const surfBonds: BondDef[] = [
  { a: 'PdA', b: 'PdB', o: 1 }, { a: 'PdB', b: 'PdC', o: 1 }, { a: 'PdD', b: 'PdE', o: 1 }, { a: 'PdE', b: 'PdF', o: 1 },
  { a: 'PdA', b: 'PdD', o: 1 }, { a: 'PdB', b: 'PdE', o: 1 }, { a: 'PdC', b: 'PdF', o: 1 },
];
const rx: Reaction = {
  id: 'catalytic-hydrogenation',
  module: 'reduction',
  netCharge: 0,
  equation: '1,2-二甲基环己烯 + H₂ →（Pd/C）顺-1,2-二甲基环己烷（顺式加氢；Pd 表面为示意的 2 × 3 原子块）',
  view: { target: [0, 1.8, 0.4], dir: [0.15, 0.4, 1], dist: 17 },
  atoms: [
    ...PD_ATOMS, { id: 'Ha', el: 'H' }, { id: 'Hb', el: 'H' },
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Cm1', 'Cm2'].map((id) => ({ id, el: 'C' })),
    ...CH2.flatMap((k) => [{ id: 'H' + k + 'a', el: 'H' }, { id: 'H' + k + 'b', el: 'H' }]), ...['Hm1', 'Hm2', 'Hm3', 'Hm4', 'Hm5', 'Hm6'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    ...surfBonds,
    { a: 'Ha', b: 'Hb', o: 1 }, { a: 'PdA', b: 'Ha', o: 0 }, { a: 'PdC', b: 'Hb', o: 0 },
    { a: 'C1', b: 'C2', o: 2, ref: 'C4' }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
    { a: 'C1', b: 'Cm1', o: 1 }, { a: 'C2', b: 'Cm2', o: 1 },
    ...CH2.flatMap((k) => [{ a: 'C' + k, b: 'H' + k + 'a', o: 1 }, { a: 'C' + k, b: 'H' + k + 'b', o: 1 }]),
    ...['1', '2', '3'].map((k) => ({ a: 'Cm1', b: 'Hm' + k, o: 1 })), ...['4', '5', '6'].map((k) => ({ a: 'Cm2', b: 'Hm' + k, o: 1 })),
    { a: 'PdB', b: 'C1', o: 0 }, { a: 'PdB', b: 'C2', o: 0 }, { a: 'C1', b: 'Ha', o: 0 }, { a: 'C2', b: 'Hb', o: 0 },
  ],
  centers: { pi: ['C1', 'C2'] },
  lps: [],
  orbitals: [
    {
      /* H2 σ* accepting metal d electrons (dissociation) — schematic */
      id: 'h2',
      lobes: [
        { at: 'Ha', away: 'Hb', len: 0.55, w: 0.38, ph: 1 }, { at: 'Hb', away: 'Ha', len: 0.55, w: 0.38, ph: -1 },
        { at: 'PdB', dir: [-1, 1, 0], len: 0.85, w: 0.42, ph: 1 }, { at: 'PdB', dir: [1, 1, 0], len: 0.85, w: 0.42, ph: -1 },
      ],
      nodes: [{ between: ['Ha', 'Hb'], f: 0.5, r: 0.4 }],
    },
    {
      /* alkene π donating into empty metal d, metal d back-donating into π* (π-adsorption) */
      id: 'pi',
      lobes: [
        { at: 'C1', dir: [0, -1, 0], len: 0.85, w: 0.5, ph: 1 }, { at: 'C2', dir: [0, -1, 0], len: 0.85, w: 0.5, ph: 1 },
        { at: 'C1', dir: [0, 1, 0], len: 0.7, w: 0.44, ph: -1 }, { at: 'C2', dir: [0, 1, 0], len: 0.7, w: 0.44, ph: -1 },
        { at: 'PdB', dir: [0, 1, 0], len: 0.9, w: 0.5, ph: 1 },
      ],
    },
  ],
  arrows: [
    { id: 'd1', from: { bond: ['Ha', 'Hb'] }, to: { bond: ['PdA', 'Ha'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'd2', from: { bond: ['Ha', 'Hb'] }, to: { bond: ['PdC', 'Hb'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'a1', from: { bond: ['C1', 'C2'] }, to: { atom: 'PdB' }, side: [0, 0, 1], bend: 0.45 },
    { id: 'h1', from: { bond: ['PdA', 'Ha'] }, to: { bond: ['C1', 'Ha'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'h2', from: { bond: ['C1', 'C2'] }, to: { bond: ['PdB', 'C2'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'r1', from: { bond: ['PdC', 'Hb'] }, to: { bond: ['C2', 'Hb'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'r2', from: { bond: ['PdB', 'C2'] }, to: { atom: 'PdB' }, side: [0, 0, 1], bend: 0.45 },
  ],
  keyframes: [
    {
      title: 'H₂ + Pd 表面 + 1,2-二甲基环己烯', pos: F[0], arrows: ['d1', 'd2'], orbs: ['h2'], ep: 0,
      text: 'Horiuti–Polanyi 机理第一步：H₂ 在金属表面解离吸附，H–H 键断开，生成表面 Pd–H。图中的 Pd 原子块只是示意。',
      orb: '金属的满 d 轨道向 H₂ 的 σ* 反馈电子（定性示意），H–H 键被削弱而断裂；这是 Pd、Pt、Ni 能活化 H₂ 的原因。',
    },
    {
      title: '过渡态 1（TS1‡，H₂ 解离）', ts: true, pos: F[1], bonds: { 'Ha-Hb': 0.5, 'PdA-Ha': 0.5, 'PdC-Hb': 0.5 }, arrows: ['d1', 'd2'], orbs: ['h2'], ep: 0.1,
      text: 'H–H 键拉长，H 原子落到表面上（图中把解离与表面迁移画在一起）。',
    },
    {
      title: '表面 Pd–H', pos: F[2], bonds: { 'Ha-Hb': 0, 'PdA-Ha': 1, 'PdC-Hb': 1 }, arrows: ['a1'], ep: 0.2,
      text: '两个 H 原子吸附在表面上。烯烃从一面（较少位阻的一面）靠近表面。',
    },
    {
      title: '过渡态 2（TS2‡，烯烃吸附）', ts: true, pos: F[3], bonds: { 'PdB-C1': 0.25, 'PdB-C2': 0.25, 'C1-C2': 1.75 }, arrows: ['a1'], orbs: ['pi'], ep: 0.28,
      text: '烯烃平躺着吸附到表面上。',
    },
    {
      title: 'π-吸附的烯烃', pos: F[4], bonds: { 'PdB-C1': 0.5, 'PdB-C2': 0.5, 'C1-C2': 1.5 }, arrows: ['h1', 'h2'], orbs: ['pi'], ep: 0.38,
      text: '烯烃的一个面贴着表面：两个 H 只能从这一面加上去，这就是顺式加成的来源。',
      orb: '烯烃 π 电子给予金属空 d 轨道，金属 d 电子反馈到 π*（与均相 π 配合物类似，定性示意），C=C 被削弱。',
    },
    {
      title: '过渡态 3（TS3‡，第一个 H 加成）', ts: true, pos: F[5], bonds: { 'PdA-Ha': 0.5, 'C1-Ha': 0.5, 'PdB-C1': 0.25, 'PdB-C2': 0.75, 'C1-C2': 1.25 }, arrows: ['h1', 'h2'], ep: 0.5,
      text: '表面 H 迁移到 C1 上，C2 与 Pd 形成 σ 键。',
    },
    {
      title: '半氢化中间体（Half-hydrogenated state）', pos: F[6], bonds: { 'PdA-Ha': 0, 'C1-Ha': 1, 'PdB-C1': 0, 'PdB-C2': 1, 'C1-C2': 1 }, arrows: ['r1', 'r2'], ep: 0.6,
      text: '这一步是可逆的（存在争议的细节）：逆反应 β-H 消除会造成双键位移和 H/D 交换，这是催化氢化中常见的副反应。',
    },
    {
      title: '过渡态 4（TS4‡，第二个 H 加成）', ts: true, pos: F[7], bonds: { 'PdC-Hb': 0.5, 'C2-Hb': 0.5, 'PdB-C2': 0.5 }, arrows: ['r1', 'r2'], ep: 0.74,
      text: '第二个 H 从同一面加到 C2 上，C–Pd 键断开，产物离开表面。',
    },
    {
      title: '顺-1,2-二甲基环己烷（脱附）', pos: F[8], bonds: { 'PdC-Hb': 0, 'C2-Hb': 1, 'PdB-C2': 0 }, ep: 1,
      text: '两个 H 在同一面：得到顺式产物（两个甲基在同一侧）。表面恢复，可继续活化 H₂。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.62, type: 'R', label: 'H₂ + 烯烃' },
      { id: 'TS1', x: 0.1, E: 0.68, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.2, E: 0.45, type: 'I', label: '表面 H' },
      { id: 'TS2', x: 0.28, E: 0.48, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.38, E: 0.35, type: 'I', label: 'π-吸附' },
      { id: 'TS3', x: 0.5, E: 0.64, type: 'TS', label: 'TS3‡（决速，待核实）' },
      { id: 'I3', x: 0.6, E: 0.42, type: 'I', label: '半氢化' },
      { id: 'TS4', x: 0.74, E: 0.6, type: 'TS', label: 'TS4‡' },
      { id: 'P', x: 1, E: 0.08, type: 'P', label: '烷烃' },
    ],
  },
  cycle: SURFACE_CYCLE(['Pd 表面', '表面 Pd–H', 'π-吸附烯烃', '半氢化中间体'], [0, 0.2, 0.38, 0.6], ['H₂ 解离吸附', '烯烃吸附', '第一个 H 加成', '第二个 H 加成、产物脱附']),
  factors: [
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '1,2-二甲基环己烯（本例）', text: '顺式加成：只得到顺-1,2-二甲基环己烷。' },
        { label: '三 / 四取代的位阻烯烃', dE: { TS2: 0.1, TS3: 0.1 }, text: '吸附与加成都更慢；表面从位阻较小的一面接近（示意）。' },
        { label: '炔烃', text: '先还原为顺式烯烃，在普通 Pd/C 上会继续还原为烷烃；用 Lindlar 催化剂可停在烯烃。', jump: 'lindlar' },
      ],
    },
    {
      id: 'cat', label: '催化剂（Catalyst）', def: 0,
      options: [
        { label: 'Pd/C（本例）', text: '最常用，活性高。' },
        { label: 'PtO₂（Adams）', text: '更活泼，可还原芳环（较苛刻）。' },
        { label: '均相 Wilkinson 催化剂', text: '均相机理：氧化加成 H₂ → 烯烃配位 → 插入 → 还原消除，同样是顺式加成。' },
      ],
    },
    {
      id: 'side', label: '副反应（Side reactions）', def: 0,
      options: [
        { label: '无（本例）', text: '四取代烯烃的半氢化中间体逆反应只回到原料。' },
        { label: '双键位移 / H–D 交换', dE: { TS3: -0.05 }, text: '半氢化中间体若发生 β-H 消除到另一侧，会生成双键位移的烯烃并可能得到反式产物（示意）。' },
      ],
    },
  ],
  caveats: [
    '金属表面画成 6 个 Pd 原子组成的小块，键线只表示表面，不表示真实的 Pd–Pd 键型。',
    'H₂ 解离与 H 原子在表面上的迁移画成一步；吸附方式（π 还是 di-σ）在不同体系中有差异。',
  ],
};
export default rx;
