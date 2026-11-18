import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, fill1, fill2, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm } from '../../../engine/geom.ts';
import { pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
/*
 * 5-Methylcyclopenta-1,3-diene, ring in the xz plane (normal +y). C5 (sp3) carries H5 on the top face and the methyl
 * below. H5 moves suprafacially (over the top face) to the neighbouring C1 → 1-methylcyclopenta-1,3-diene
 * (C1 becomes the CH₂, C5 the methyl-bearing sp2 carbon).
 */
const pent = (k: number): Vec3 => [1.2 * Math.cos((90 + 72 * k) * D2R), 0, 1.2 * Math.sin((90 + 72 * k) * D2R)];
const ring: Pos = { C5: pent(0), C1: pent(1), C2: pent(2), C3: pent(3), C4: pent(4) };
const out = (C: string, a: string, b: string) => fill1(ring[C], ring[a], ring[b]);
const updn = (C: string, a: string, b: string) => {
  const [u, v] = fill2(ring[C], ring[a], ring[b]);
  return u[1] > v[1] ? { up: u, dn: v } : { up: v, dn: u };
};
const s5 = updn('C5', 'C4', 'C1');
const s1 = updn('C1', 'C5', 'C2');
const o5 = out('C5', 'C4', 'C1');
const o1 = out('C1', 'C5', 'C2');
const lastM: Vec3[] = [];
function methyl(C: Vec3, d: Vec3): Pos {
  let best = tet3(d, Y, 0);
  if (lastM.length) {
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const t = tet3(d, Y, r);
      const sc = t.reduce((s, x, i) => s + vdot(x, lastM[i]), 0);
      if (sc > bs) [bs, best] = [sc, t];
    }
  }
  lastM.splice(0, 3, ...best);
  const Cm = vfrom(C, d, 1.5);
  return { Cm, Hm1: vfrom(Cm, best[0], 1.09), Hm2: vfrom(Cm, best[1], 1.09), Hm3: vfrom(Cm, best[2], 1.09) };
}
/** t = 0 reactant, 0.5 TS, 1 product */
function frame(t: number): Pos {
  const p: Pos = { ...ring };
  const me = vnorm(vlerp(s5.dn, o5, t));
  const h1 = vnorm(vlerp(o1, s1.dn, t));
  p.Cm = vfrom(p.C5, me, 1.5);
  p.H1 = vfrom(p.C1, h1, 1.09);
  /* H5: from C5-top to C1-top over the C5–C1 bond (arc, height ≈ 1 Å at the TS) */
  const from = vfrom(p.C5, s5.up, 1.09);
  const to = vfrom(p.C1, s1.up, 1.09);
  const lift = Math.sin(Math.PI * t) * 0.25;
  p.H5 = vadd(vlerp(from, to, t), vmul(Y, lift));
  for (const k of ['2', '3', '4']) {
    const nb: Record<string, [string, string]> = { '2': ['C1', 'C3'], '3': ['C2', 'C4'], '4': ['C3', 'C5'] };
    p['H' + k] = vfrom(p['C' + k], out('C' + k, nb[k][0], nb[k][1]), 1.08);
  }
  return p;
}
const F0 = frame(0);
const FT = frame(0.5);
const FP = frame(1);
/* methyl hydrogens follow the methyl carbon */
for (const [F, t] of [[F0, 0], [FT, 0.5], [FP, 1]] as [Pos, number][]) {
  const me = vnorm(vlerp(s5.dn, o5, t));
  Object.assign(F, methyl(F.C5, me));
}

const rx: Reaction = {
  id: 'sigmatropic-15h',
  module: 'pericyclic',
  netCharge: 0,
  equation: '5-甲基-1,3-环戊二烯 → 1-甲基-1,3-环戊二烯（[1,5]-H 迁移，室温附近即可进行）',
  view: { target: [0, 0.4, 0], dir: [0.35, 0.8, 0.6], dist: 12 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'Cm'].map((id) => ({ id, el: 'C' })), ...['H1', 'H2', 'H3', 'H4', 'H5', 'Hm1', 'Hm2', 'Hm3'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 2 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C1', o: 1 },
    { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C3', b: 'H3', o: 1 }, { a: 'C4', b: 'H4', o: 1 }, { a: 'C5', b: 'H5', o: 1 }, { a: 'C1', b: 'H5', o: 0 },
    { a: 'C5', b: 'Cm', o: 1 }, { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
  ],
  centers: { ring: ['C1', 'C2', 'C3', 'C4', 'C5'] },
  lps: [],
  orbitals: [
    {
      id: 'shift',
      lobes: [
        { at: 'H5', dir: [0, 1, 0], len: 0.01, w: 0.62, ph: 1 },
        ...pz('C5', 1, 0.9, 0.55), ...pz('C1', 1, 0.9, 0.55), ...pz('C2', -1, 0.55, 0.4), ...pz('C4', -1, 0.55, 0.4), ...pz('C3', 1, 0.45, 0.36),
      ],
    },
  ],
  arrows: [
    { id: 'h1', from: { bond: ['C5', 'H5'] }, to: { bond: ['C1', 'H5'] }, side: [0, 1, 0], bend: 0.5 },
    { id: 'h2', from: { bond: ['C1', 'C2'] }, to: { bond: ['C2', 'C3'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'h3', from: { bond: ['C3', 'C4'] }, to: { bond: ['C4', 'C5'] }, side: [0, 1, 0], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '5-甲基-1,3-环戊二烯（Reactant）', pos: F0, arrows: ['h1', 'h2', 'h3'], orbs: ['shift'], ep: 0,
      text: 'C5 上的 H 沿环的同一面（同面）迁移到相邻的 C1 上，两个 C=C 同时移位。按迁移经过的原子数，这是 [1,5]-σ 迁移（H 从 1 号位移到经过 5 个原子的另一端）。',
      orb: '把过渡态看成 H 原子（1s）与环戊二烯基自由基（5 个 p 轨道）的组合：H 的 1s 与 C5、C1 上同一面的同色叶同时重叠。6 个电子、同面 [σ2s+π4s]：热允许。',
    },
    {
      title: '过渡态（同面 [1,5]-H 迁移‡）', ts: true, pos: FT, bonds: { 'C5-H5': 0.5, 'C1-H5': 0.5, 'C1-C2': 1.5, 'C2-C3': 1.5, 'C3-C4': 1.5, 'C4-C5': 1.5 }, arrows: ['h1', 'h2', 'h3'], orbs: ['shift'], ep: 0.5,
      text: 'H 位于 C5–C1 键的上方，与两个碳都部分成键；五元环接近平面的环戊二烯基。',
    },
    {
      title: '1-甲基-1,3-环戊二烯（Product）', pos: FP, bonds: { 'C5-H5': 0, 'C1-H5': 1, 'C1-C2': 1, 'C2-C3': 2, 'C3-C4': 1, 'C4-C5': 2 }, ep: 1,
      text: '甲基转到 sp² 碳上（双键取代更多、更稳定）。继续 [1,5]-H 迁移还可得到 2-甲基异构体，室温下几种异构体逐渐达到平衡（待核实）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: '5-甲基' },
      { id: 'TS1', x: 0.5, E: 0.82, type: 'TS', label: 'TS‡' },
      { id: 'P', x: 1, E: 0.35, type: 'P', label: '1-甲基' },
    ],
  },
  factors: [
    {
      id: 'rule', label: 'H 迁移的选律（Woodward–Hoffmann）', def: 0,
      options: [
        { label: '[1,5]-H，同面（本例）', text: '6 电子：热反应同面允许，几何上也容易实现。' },
        { label: '[1,3]-H', dE: { TS1: 0.4 }, text: '4 电子：热反应须异面，而 H 只有一个 1s 轨道，跨到 π 体系另一面在几何上做不到；所以热 [1,3]-H 迁移实际上不发生（示意）。' },
        { label: '[1,7]-H', dE: { TS1: 0.05 }, text: '8 电子：热反应异面允许；开链三烯足够柔顺，可以实现（如维生素 D 的生成）（示意）。' },
      ],
    },
    {
      id: 'cond', label: '条件（Conditions）', def: 0,
      options: [
        { label: '加热（本例）', text: '热 [1,5] 同面。' },
        { label: '光照', dE: { TS1: 0.2 }, text: '光化学条件下选律相反：[1,5]-H 需异面、[1,3]-H 可同面（示意）。' },
      ],
    },
  ],
  caveats: ['轨道图把 H 的 1s 画成小球（只有一种相位），环上 p 轨道系数为定性示意。'],
};
export default rx;
