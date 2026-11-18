import type { Keyframe, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill1, fill2, tet3, vdot, vfrom, vlerp, vnorm, vsub } from '../../../engine/geom.ts';
import { pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
const TW = 0.45;
/*
 * (2E,4Z,6E)-Octa-2,4,6-triene drawn in the U-shaped (s-cis, s-cis) conformation in the xz plane (normal +y); the termini
 * C1 (x > 0) and C6 (x < 0) face each other across +z, methyls outside (E). Ring closure C1–C6 gives
 * 5,6-dimethylcyclohexa-1,3-diene (ring atoms keep the chain numbering here).
 */
const hex = (deg: number): Vec3 => [1.42 * Math.cos(deg * D2R), 0, 1.42 * Math.sin(deg * D2R)];
const P: Pos = { C1: hex(60), C2: hex(0), C3: hex(-60), C4: hex(-120), C5: hex(180), C6: hex(120) };
P.C1[1] = 0.35;
P.C6[1] = -0.35;
const R: Pos = { C2: [1.3, 0, 0.05], C3: [0.7, 0, -1.15], C4: [-0.7, 0, -1.15], C5: [-1.3, 0, 0.05] };
/* the reactive U conformer is twisted (helical): termini about 2.9 Å apart, slightly above / below the plane */
R.C1 = [1.45, TW, 1.27];
R.C6 = [-1.45, -TW, 1.27];
/* triene termini: in-plane directions, outside (E, methyl) / inside (H) */
const planeSub = (C: Vec3, nb: Vec3, outsideSign: number) => {
  const back = vnorm(vsub(nb, C));
  const a = bent(back, X, 120);
  const b = bent(back, [-1, 0, 0], 120);
  const outside = (outsideSign > 0 ? a[0] > b[0] : a[0] < b[0]) ? a : b;
  return { outside, inside: outside === a ? b : a };
};
const r1 = planeSub(R.C1, R.C2, 1);
const r6 = planeSub(R.C6, R.C5, -1);
const ringSub = (C: string, a: string, b: string) => {
  const [u, v] = fill2(P[C], P[a], P[b]);
  return u[1] > v[1] ? { up: u, dn: v } : { up: v, dn: u };
};
const q1 = ringSub('C1', 'C2', 'C6');
const q6 = ringSub('C6', 'C5', 'C1');
const lastH: Record<string, Vec3[]> = {};
function methyl(key: string, C: Vec3, d: Vec3, p: string): Pos {
  let best = tet3(d, Y, 0);
  const prev = lastH[key];
  if (prev) {
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const t = tet3(d, Y, r);
      const sc = t.reduce((s, x, i) => s + vdot(x, prev[i]), 0);
      if (sc > bs) [bs, best] = [sc, t];
    }
  }
  lastH[key] = best;
  return { [p]: C, [p + 'a']: vfrom(C, best[0], 1.09), [p + 'b']: vfrom(C, best[1], 1.09), [p + 'c']: vfrom(C, best[2], 1.09) };
}
/** dis = true: disrotatory (both methyls end up, cis); false: conrotatory (C6 methyl down, trans) */
function frame(t: number, dis: boolean, key: string): Pos {
  const p: Pos = {};
  for (const k in R) p[k] = vlerp(R[k], P[k], t);
  const end6 = dis ? { me: q6.up, h: q6.dn } : { me: q6.dn, h: q6.up };
  const d = (a: Vec3, b: Vec3) => vnorm(vlerp(a, b, t));
  const m1 = d(r1.outside, q1.up);
  const h1 = d(r1.inside, q1.dn);
  const m6 = d(r6.outside, end6.me);
  const h6 = d(r6.inside, end6.h);
  p.H1 = vfrom(p.C1, h1, 1.09);
  p.H6 = vfrom(p.C6, h6, 1.09);
  Object.assign(p, methyl(key + '1', vfrom(p.C1, m1, 1.51), m1, 'M1'), methyl(key + '6', vfrom(p.C6, m6, 1.51), m6, 'M6'));
  p.H2 = vfrom(p.C2, fill1(p.C2, p.C1, p.C3), 1.08);
  p.H3 = vfrom(p.C3, fill1(p.C3, p.C2, p.C4), 1.08);
  p.H4 = vfrom(p.C4, fill1(p.C4, p.C3, p.C5), 1.08);
  p.H5 = vfrom(p.C5, fill1(p.C5, p.C4, p.C6), 1.08);
  return p;
}
const term = (C: string, nb: string, me: string, ph: 1 | -1) => [
  { at: C, perp: [nb, me] as [string, string], len: 0.95, w: 0.56, ph },
  { at: C, perp: [me, nb] as [string, string], len: 0.95, w: 0.56, ph: -ph as 1 | -1 },
];
const meAt = (p: string) => [{ id: p, el: 'C' }, ...['a', 'b', 'c'].map((s) => ({ id: p + s, el: 'H' }))];
const meB = (C: string, p: string) => [{ a: C, b: p, o: 1 }, ...['a', 'b', 'c'].map((s) => ({ a: p, b: p + s, o: 1 }))];
const TS_B = { 'C1-C6': 0.5, 'C1-C2': 1.5, 'C2-C3': 1.5, 'C3-C4': 1.5, 'C4-C5': 1.5, 'C5-C6': 1.5 };
const P_B = { 'C1-C6': 1, 'C1-C2': 1, 'C2-C3': 2, 'C3-C4': 1, 'C4-C5': 2, 'C5-C6': 1 };

const disFrames: Keyframe[] = [
  {
    title: '(2E,4Z,6E)-2,4,6-辛三烯（Reactant）', pos: frame(0, true, 'd'), arrows: ['e1', 'e2', 'e3'], orbs: ['homo'], ep: 0,
    text: '三烯先取 U 形（s-顺, s-顺）构象，使两个末端碳靠近。加热时末端 p 轨道转动 90° 形成 C1–C6 σ 键，六个 π 电子重排。',
    orb: '己三烯的 HOMO 是 ψ₃，两个末端系数符号相同（同侧的叶同色）。',
  },
  {
    title: '过渡态（对旋, disrotatory‡）', ts: true, pos: frame(0.5, true, 'd'), bonds: TS_B, arrows: ['e1', 'e2', 'e3'], orbs: ['rot'], ep: 0.5,
    text: '热反应、4n+2 个电子（n = 1）：对旋允许、顺旋禁阻。两个末端朝相反方向转动，两个外侧甲基转到环的同一面。',
    orb: 'ψ₃ 的末端系数同号，只有两端反向转动（对旋）才能让同色叶相对、同相重叠成键。',
  },
  {
    title: '顺-5,6-二甲基-1,3-环己二烯（Product）', pos: frame(1, true, 'd'), bonds: P_B, ep: 1,
    text: '两个甲基处于环的同侧：(E,Z,E)-三烯立体专一地得到顺式产物。（(E,Z,Z)-异构体则得到反式产物。）',
  },
];
const conFrames: Keyframe[] = [
  {
    title: '(2E,4Z,6E)-2,4,6-辛三烯（Reactant）', pos: frame(0, false, 'c'), arrows: ['e1', 'e2', 'e3'], orbs: ['homoX'], ep: 0, photo: 'hν：π → π* 激发（ψ₃ → ψ₄）',
    text: '光照把一个电子从 ψ₃ 激发到 ψ₄；起决定作用的变为单占据的 ψ₄。',
    orb: 'ψ₄ 的两个末端系数符号相反。',
  },
  {
    title: '过渡态（顺旋, conrotatory‡）', ts: true, pos: frame(0.5, false, 'c'), bonds: TS_B, arrows: ['e1', 'e2', 'e3'], orbs: ['rotC'], ep: 0.5,
    text: '光化学、4n+2 电子：顺旋允许。',
    orb: '末端系数反号时，两端朝同一方向转动（顺旋）才能让同色叶相对重叠。',
  },
  {
    title: '反-5,6-二甲基-1,3-环己二烯（Product）', pos: frame(1, false, 'c'), bonds: P_B, ep: 1,
    text: '顺旋使两个甲基分处环的两侧，得到反式产物。',
  },
];
const PHOTO: Partial<ReactionBody> = {
  keyframes: conFrames,
  equation: '(2E,4Z,6E)-2,4,6-辛三烯 —hν→ 反-5,6-二甲基-1,3-环己二烯（顺旋）',
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '三烯' },
      { id: 'TS1', x: 0.5, E: 0.95, type: 'TS', label: 'hν / ‡' },
      { id: 'P', x: 1, E: 0.32, type: 'P', label: '反式环己二烯' },
    ],
  },
};
/* ψ3 / ψ4 upper-lobe signs for the inner carbons (termini handled by the rotating lobes) */
const inner3 = [...pz('C2', -1, 0.6, 0.42), ...pz('C3', 1, 0.8, 0.5), ...pz('C4', 1, 0.8, 0.5), ...pz('C5', -1, 0.6, 0.42)];
const inner4 = [...pz('C2', 1, 0.6, 0.42), ...pz('C3', 1, 0.8, 0.5), ...pz('C4', -1, 0.8, 0.5), ...pz('C5', -1, 0.6, 0.42)];

const rx: Reaction = {
  id: 'electrocyclic-6pi',
  module: 'pericyclic',
  netCharge: 0,
  equation: '(2E,4Z,6E)-2,4,6-辛三烯 —△→ 顺-5,6-二甲基-1,3-环己二烯（对旋）',
  view: { target: [0, 0.3, 0.1], dir: [0.25, 0.5, 1], dist: 15 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6'].map((id) => ({ id, el: 'C' })), ...['H1', 'H2', 'H3', 'H4', 'H5', 'H6'].map((id) => ({ id, el: 'H' })), ...meAt('M1'), ...meAt('M6'),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 2 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 2 }, { a: 'C1', b: 'C6', o: 0 },
    ...['1', '2', '3', '4', '5', '6'].map((k) => ({ a: 'C' + k, b: 'H' + k, o: 1 })), ...meB('C1', 'M1'), ...meB('C6', 'M6'),
  ],
  centers: { pi: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'] },
  lps: [],
  orbitals: [
    { id: 'homo', lobes: [...pz('C1', -1, 0.95, 0.56), ...inner3, ...pz('C6', -1, 0.95, 0.56)] },
    { id: 'homoX', lobes: [...pz('C1', -1, 0.95, 0.56), ...inner4, ...pz('C6', 1, 0.95, 0.56)] },
    { id: 'rot', lobes: [...term('C1', 'C2', 'M1', 1), ...term('C6', 'C5', 'M6', -1), ...inner3] },
    { id: 'rotC', lobes: [...term('C1', 'C2', 'M1', 1), ...term('C6', 'C5', 'M6', 1), ...inner4] },
  ],
  arrows: [
    { id: 'e1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C2', 'C3'] }, side: [0, 1, 0], bend: 0.5 },
    { id: 'e2', from: { bond: ['C3', 'C4'] }, to: { bond: ['C4', 'C5'] }, side: [0, 1, 0], bend: 0.5 },
    { id: 'e3', from: { bond: ['C5', 'C6'] }, to: { bond: ['C1', 'C6'] }, side: [0, 1, 0], bend: 0.5 },
  ],
  keyframes: disFrames,
  variantFactor: 'cond',
  variants: { heat: disFrames, hv: PHOTO },
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '三烯' },
      { id: 'TS1', x: 0.5, E: 0.82, type: 'TS', label: 'TS‡（对旋）' },
      { id: 'P', x: 1, E: 0.3, type: 'P', label: '顺式环己二烯' },
    ],
  },
  factors: [
    {
      id: 'cond', label: '条件（Woodward–Hoffmann）', def: 0,
      options: [
        { label: '加热：对旋（本例）', variant: 'heat', text: '4n+2 π 电子、热反应：对旋允许。(E,Z,E)-三烯 → 顺式产物。' },
        { label: '光照：顺旋', variant: 'hv', text: '4n+2 π 电子、光化学：顺旋允许。(E,Z,E)-三烯 → 反式产物。' },
      ],
    },
    {
      id: 'sub', label: '三烯构型（Substrate）', def: 0,
      options: [
        { label: '(2E,4Z,6E)（本例）', text: '热对旋：两个外侧甲基转向同一面 → 顺式。' },
        { label: '(2E,4Z,6Z)', dE: { TS1: 0.05 }, text: '热对旋：一个甲基在外侧、一个在内侧 → 反式产物；内侧甲基使 U 形构象拥挤，反应较慢（示意）。' },
      ],
    },
    {
      id: 'rel', label: '相关反应（Related）', def: 0,
      options: [
        { label: '4π 电环化', text: '4n 电子体系：热顺旋、光对旋，规则相反。', jump: 'electrocyclic-4pi' },
      ],
    },
  ],
  caveats: ['末端碳上的轨道叶随甲基转动，用来示意转动方向与相位匹配；内侧碳的系数大小为定性示意。', '三烯必须先转到 U 形构象才能成环，构象变化没有单独画出。'],
};
export default rx;
