import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, fill1, fill2, tet3, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
/*
 * meso-3,4-Dimethylhexa-1,5-diene in the chair arrangement of its six carbons (xz plane, alternating ±y puckers):
 * C1 0°(+), C2 60°(−), C3 120°(+), C4 180°(−), C5 240°(+), C6 300°(−). The C3–C4 σ bond breaks while C1–C6 forms.
 * C3-methyl equatorial, C4-methyl axial (meso) → (2E,6Z)-octa-2,6-diene.
 */
const base: Pos = {};
['C1', 'C2', 'C3', 'C4', 'C5', 'C6'].forEach((id, k) => {
  const th = k * 60 * D2R;
  base[id] = [1.45 * Math.cos(th), k % 2 ? -0.25 : 0.25, 1.45 * Math.sin(th)];
});
/** push the two atoms of a pair apart (or together) along their line by d each */
const apart = (p: Pos, a: string, b: string, d: number) => {
  const u = vnorm(vsub(p[a], p[b]));
  p[a] = vfrom(p[a], u, d);
  p[b] = vfrom(p[b], u, -d);
};
function skel(d16: number, d34: number): Pos {
  const p: Pos = { ...base };
  apart(p, 'C1', 'C6', d16);
  apart(p, 'C3', 'C4', d34);
  return p;
}
const SR = skel(0.72, 0.05);
const ST = skel(0.27, 0.27);
const SP = skel(0.05, 0.72);
/* two substituent directions on an sp2 terminus: in the plane ⟂ p, 120° from the bond to nb */
const sp2t = (p: Pos, C: string, nb: string, pTo: string): [Vec3, Vec3] => {
  const back = vnorm(vsub(p[nb], p[C]));
  const pd = vnorm(vsub(p[pTo], p[C]));
  const perp = vnorm(vcross(pd, back));
  const c = Math.cos(120 * D2R);
  const s = Math.sin(120 * D2R);
  return [vnorm(vadd(vmul(back, c), vmul(perp, s))), vnorm(vadd(vmul(back, c), vmul(perp, -s)))];
};
/* sp3 with two ring neighbours: [axial, equatorial] (axial = larger |y|) */
const sp3 = (p: Pos, C: string, a: string, b: string): [Vec3, Vec3] => {
  const [u, v] = fill2(p[C], p[a], p[b]);
  return Math.abs(u[1]) > Math.abs(v[1]) ? [u, v] : [v, u];
};
const match = (pair: [Vec3, Vec3], ref: Vec3): [Vec3, Vec3] => (vdot(pair[0], ref) >= vdot(pair[1], ref) ? pair : [pair[1], pair[0]]);
/* reactant substituent directions */
const r1 = sp2t(SR, 'C1', 'C2', 'C6');
const r6 = sp2t(SR, 'C6', 'C5', 'C1');
const [ax3, eq3] = sp3(SR, 'C3', 'C2', 'C4');
const [ax4, eq4] = sp3(SR, 'C4', 'C3', 'C5');
const R = { H1a: r1[0], H1b: r1[1], H6a: r6[0], H6b: r6[1], M3: eq3, H3: ax3, M4: ax4, H4: eq4 };
/* product substituent directions, each matched to its reactant direction */
const p1 = match(sp3(SP, 'C1', 'C2', 'C6'), R.H1a);
const p6 = match(sp3(SP, 'C6', 'C5', 'C1'), R.H6a);
const p3 = match(sp2t(SP, 'C3', 'C2', 'C4'), R.M3);
const p4 = match(sp2t(SP, 'C4', 'C5', 'C3'), R.M4);
const P = { H1a: p1[0], H1b: p1[1], H6a: p6[0], H6b: p6[1], M3: p3[0], H3: p3[1], M4: p4[0], H4: p4[1] };
const at: Record<string, string> = { H1a: 'C1', H1b: 'C1', H6a: 'C6', H6b: 'C6', M3: 'C3', H3: 'C3', M4: 'C4', H4: 'C4' };
const lastM: Record<string, Vec3[]> = {};
function frame(s: Pos, t: number): Pos {
  const p: Pos = { ...s };
  for (const k in R) {
    const d = vnorm(vlerp(R[k as keyof typeof R], P[k as keyof typeof P], t));
    if (k === 'M3' || k === 'M4') {
      const Cm = vfrom(p[at[k]], d, 1.52);
      let best = tet3(d, Y, 0);
      const prev = lastM[k];
      if (prev) {
        let bs = -Infinity;
        for (let r = 0; r < 120; r += 5) {
          const c = tet3(d, Y, r);
          const sc = c.reduce((a, x, i) => a + vdot(x, prev[i]), 0);
          if (sc > bs) [bs, best] = [sc, c];
        }
      }
      lastM[k] = best;
      p[k] = Cm;
      best.forEach((h, i) => (p[k + 'abc'[i]] = vfrom(Cm, h, 1.09)));
    } else p[k] = vfrom(p[at[k]], d, 1.09);
  }
  p.H2 = vfrom(p.C2, fill1(p.C2, p.C1, p.C3), 1.08);
  p.H5 = vfrom(p.C5, fill1(p.C5, p.C4, p.C6), 1.08);
  return p;
}
const meAt = (p: string) => [{ id: p, el: 'C' }, ...['a', 'b', 'c'].map((s) => ({ id: p + s, el: 'H' }))];
const meB = (C: string, p: string) => [{ a: C, b: p, o: 1 }, ...['a', 'b', 'c'].map((s) => ({ a: p, b: p + s, o: 1 }))];
const lobe = (C: string, T: string, ph: 1 | -1) => [{ at: C, toward: T, len: 0.9, w: 0.55, ph }, { at: C, away: T, len: 0.7, w: 0.45, ph: -ph as 1 | -1 }];

const rx: Reaction = {
  id: 'cope',
  module: 'pericyclic',
  netCharge: 0,
  equation: 'meso-3,4-二甲基-1,5-己二烯 —△→ (2E,6Z)-2,6-辛二烯（椅式过渡态）',
  view: { target: [0, 0.4, 0], dir: [0.35, 0.75, 0.65], dist: 15 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6'].map((id) => ({ id, el: 'C' })),
    ...['H1a', 'H1b', 'H2', 'H3', 'H4', 'H5', 'H6a', 'H6b'].map((id) => ({ id, el: 'H' })), ...meAt('M3'), ...meAt('M4'),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 2 }, { a: 'C1', b: 'C6', o: 0 },
    { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C3', b: 'H3', o: 1 }, { a: 'C4', b: 'H4', o: 1 }, { a: 'C5', b: 'H5', o: 1 },
    { a: 'C6', b: 'H6a', o: 1 }, { a: 'C6', b: 'H6b', o: 1 }, ...meB('C3', 'M3'), ...meB('C4', 'M4'),
  ],
  centers: { ring: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'] },
  lps: [],
  orbitals: [
    {
      id: 'allyl',
      lobes: [...lobe('C1', 'C6', 1), ...lobe('C6', 'C1', 1), ...lobe('C3', 'C4', -1), ...lobe('C4', 'C3', -1)],
      nodes: [{ at: 'C2', normal: [0, 1, 0], r: 0.45 }, { at: 'C5', normal: [0, 1, 0], r: 0.45 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C1', 'C6'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'a2', from: { bond: ['C5', 'C6'] }, to: { bond: ['C4', 'C5'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'a3', from: { bond: ['C3', 'C4'] }, to: { bond: ['C2', 'C3'] }, side: [0, 1, 0], bend: 0.45 },
  ],
  keyframes: [
    {
      title: 'meso-3,4-二甲基-1,5-己二烯（椅式构象）', pos: frame(SR, 0), arrows: ['a1', 'a2', 'a3'], orbs: ['allyl'], ep: 0,
      text: '1,5-二烯先取椅式构象，使 C1 与 C6 靠近。[3,3]-σ 迁移：C3–C4 σ 键断裂，C1–C6 σ 键形成，两个 π 键同时移位。meso 异构体在椅式中一个甲基处于平伏键（C3）、一个处于直立键（C4）。',
      orb: '可看作两个烯丙基自由基的组合：每个烯丙基 ψ₂（SOMO）的两端系数反号，两个烯丙基在两端（C1/C6、C3/C4）同时同相重叠，同面–同面 [σ2s+π2s+π2s] 热允许。',
    },
    {
      title: '椅式过渡态（Chair TS‡）', ts: true, pos: frame(ST, 0.5), bonds: { 'C1-C6': 0.5, 'C3-C4': 0.5, 'C1-C2': 1.5, 'C2-C3': 1.5, 'C4-C5': 1.5, 'C5-C6': 1.5 }, arrows: ['a1', 'a2', 'a3'], orbs: ['allyl'], ep: 0.5,
      text: '六个碳构成椅式（类似环己烷椅式）的芳香性过渡态，6 个电子环状离域。椅式比船式低约数 kcal/mol（示意），决定了产物的双键构型。',
      orb: '两个烯丙基片段面对面：C1 与 C6、C3 与 C4 的同色叶相对重叠；中心碳 C2、C5 处为节点。',
    },
    {
      title: '(2E,6Z)-2,6-辛二烯（Product）', pos: frame(SP, 1), bonds: { 'C1-C6': 1, 'C3-C4': 0, 'C1-C2': 1, 'C2-C3': 2, 'C4-C5': 2, 'C5-C6': 1 }, ep: 1,
      text: '平伏的甲基变成 E 双键上的甲基，直立的甲基变成 Z 双键上的甲基：meso 底物经椅式过渡态立体专一地得到 (E,Z)-产物。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: '1,5-二烯' },
      { id: 'TS1', x: 0.5, E: 0.85, type: 'TS', label: '椅式 TS‡' },
      { id: 'P', x: 1, E: 0.4, type: 'P', label: '(E,Z)-二烯' },
    ],
  },
  factors: [
    {
      id: 'ts', label: '过渡态构象（Chair / boat）', def: 0,
      options: [
        { label: '椅式（本例）', text: '能量较低，是主要途径。' },
        { label: '船式', dE: { TS1: 0.12 }, text: '船式过渡态能量较高（示意）；meso 底物经船式会得到 (E,E)- 或 (Z,Z)-产物，实际很少见。' },
      ],
    },
    {
      id: 'sub', label: '底物立体化学（Substrate）', def: 0,
      options: [
        { label: 'meso（本例）', text: '椅式中一个甲基平伏、一个直立 → (E,Z)。' },
        { label: '外消旋（3R*,4R*）', dE: { TS1: -0.02 }, text: '椅式中两个甲基可同时平伏 → 主要得到 (E,E)-辛二烯（示意）。' },
      ],
    },
    {
      id: 'var', label: '变体与相关反应（Variants）', def: 0,
      options: [
        { label: '普通 Cope（本例）', text: '平衡反应，位置由产物与原料的相对稳定性决定。' },
        { label: '氧-Cope（3-羟基）', dE: { P: -0.25 }, text: 'C3 带 OH 时产物为烯醇，随即互变为羰基化合物，反应变得不可逆；用 KH 生成醇盐（阴离子氧-Cope）可使速率提高约 10¹⁰–10¹⁷ 倍（待核实）。' },
        { label: 'Claisen 重排', text: '把 C3 换成 O 的 [3,3]-σ 迁移（烯丙基乙烯基醚 / 烯丙基芳基醚）。', jump: 'claisen' },
      ],
    },
  ],
  caveats: ['六个碳的骨架由一个椅式六边形按“伸缩”方式插值，键长键角为示意。', '轨道图把过渡态看成两个烯丙基自由基片段的相互作用，只表示相位关系。'],
};
export default rx;
