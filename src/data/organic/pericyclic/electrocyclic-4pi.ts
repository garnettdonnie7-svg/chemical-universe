import type { Keyframe, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { bent, fill1, fill2, tet3, vdot, vfrom, vlerp, vnorm, vsub } from '../../../engine/geom.ts';
import { pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
/*
 * cis-3,4-Dimethylcyclobutene in the xz plane (normal +y): C1=C2 on −z, C4 (x > 0) and C3 (x < 0) on +z, both
 * methyls up (+y). Ring opening gives s-cis 2,4-hexadiene in the same plane. Each terminus turns about its own
 * (nearly parallel, +z) bond axis: same sense = conrotatory, opposite sense = disrotatory.
 */
const R: Pos = { C1: [0.67, 0, -0.76], C2: [-0.67, 0, -0.76], C4: [0.78, 0, 0.76], C3: [-0.78, 0, 0.76] };
const P: Pos = { C1: [0.73, 0, -0.76], C2: [-0.73, 0, -0.76], C4: [1.48, 0.5, 0.35], C3: [-1.48, -0.5, 0.35] };
const ringSub = (C: string, a: string, b: string) => {
  const [u, v] = fill2(R[C], R[a], R[b]);
  return u[1] > v[1] ? { up: u, dn: v } : { up: v, dn: u };
};
const s4 = ringSub('C4', 'C1', 'C3');
const s3 = ringSub('C3', 'C2', 'C4');
/* in-plane substituent directions at a diene terminus: inside (toward the other terminus) / outside */
const planeSub = (C: Vec3, nb: Vec3, sign: number) => {
  const back = vnorm(vsub(nb, C));
  const a = bent(back, X, 120);
  const b = bent(back, [-1, 0, 0], 120);
  const inside = (sign > 0 ? a[0] < b[0] : a[0] > b[0]) ? a : b;
  return { inside, outside: inside === a ? b : a };
};
const p4 = planeSub(P.C4, P.C1, 1);
const p3 = planeSub(P.C3, P.C2, -1);
/** con = true: conrotatory (C4-Me inside, C3-Me outside); false: disrotatory, both methyls outside */
function geometry(con: boolean) {
  const end4 = { me: p4.inside, h: p4.outside };
  const end3 = con ? { me: p3.outside, h: p3.inside } : { me: p3.outside, h: p3.inside };
  const e4 = con ? end4 : { me: p4.outside, h: p4.inside };
  return { e4, e3: end3 };
}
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
function frame(t: number, con: boolean, key: string): Pos {
  const g = geometry(con);
  const p: Pos = {};
  for (const k in R) p[k] = vlerp(R[k], P[k], t);
  const d = (a: Vec3, b: Vec3) => vnorm(vlerp(a, b, t));
  const m4 = d(s4.up, g.e4.me);
  const h4 = d(s4.dn, g.e4.h);
  const m3 = d(s3.up, g.e3.me);
  const h3 = d(s3.dn, g.e3.h);
  p.H4 = vfrom(p.C4, h4, 1.09);
  p.H3 = vfrom(p.C3, h3, 1.09);
  Object.assign(p, methyl(key + '4', vfrom(p.C4, m4, 1.51), m4, 'M4'), methyl(key + '3', vfrom(p.C3, m3, 1.51), m3, 'M3'));
  p.H1 = vfrom(p.C1, fill1(p.C1, p.C2, p.C4), 1.08);
  p.H2 = vfrom(p.C2, fill1(p.C2, p.C1, p.C3), 1.08);
  return p;
}
/* the C3/C4 "p" lobes: normal of the plane (terminus, ring neighbour, methyl), so they turn with the methyl */
const term = (C: string, nb: string, me: string, ph: 1 | -1) => [
  { at: C, perp: [nb, me] as [string, string], len: 0.95, w: 0.56, ph },
  { at: C, perp: [me, nb] as [string, string], len: 0.95, w: 0.56, ph: -ph as 1 | -1 },
];
const meAt = (p: string) => [{ id: p, el: 'C' }, ...['a', 'b', 'c'].map((s) => ({ id: p + s, el: 'H' }))];
const meB = (C: string, p: string) => [{ a: C, b: p, o: 1 }, ...['a', 'b', 'c'].map((s) => ({ a: p, b: p + s, o: 1 }))];
const TS_B = { 'C3-C4': 0.5, 'C1-C2': 1.5, 'C1-C4': 1.5, 'C2-C3': 1.5 };
const P_B = { 'C3-C4': 0, 'C1-C2': 1, 'C1-C4': 2, 'C2-C3': 2 };

const conFrames: Keyframe[] = [
  {
    title: '顺-3,4-二甲基环丁烯（Reactant）', pos: frame(0, true, 'c'), arrows: ['e1', 'e2'], orbs: ['sig'], ep: 0,
    text: '加热时环丁烯开环为 1,3-丁二烯（释放环张力）。C3–C4 σ 键断裂，两个末端碳各自绕 C–C 键转动 90°，使 sp³ 轨道变成与 π 体系平行的 p 轨道。',
    orb: '参与反应的是 C3–C4 σ 键和 C1=C2 π 键共 4 个电子（4π 体系，按开环产物丁二烯的 ψ₂ 分析）。',
  },
  {
    title: '过渡态（顺旋, conrotatory‡）', ts: true, pos: frame(0.5, true, 'c'), bonds: TS_B, arrows: ['e1', 'e2'], orbs: ['rot'], ep: 0.5,
    text: '两个末端朝同一方向转动（顺旋）。热反应、4n 个电子（n = 1）：Woodward–Hoffmann 规则规定顺旋允许、对旋禁阻。',
    orb: '丁二烯 HOMO ψ₂ 的两个末端系数符号相反（上叶一正一负）。只有两端朝同一方向转动，C3、C4 上同色的叶才能一直保持相对重叠（成键），所以顺旋允许。',
  },
  {
    title: '(2E,4Z)-2,4-己二烯（Product）', pos: frame(1, true, 'c'), bonds: P_B, orbs: ['pi'], ep: 1,
    text: '顺旋使一个甲基转向内侧、另一个转向外侧：顺式二甲基环丁烯只得到 (E,Z)-二烯（立体专一）。两种顺旋方向（顺时针 / 逆时针）得到同一产物。',
    orb: '产物的 4 个 p 轨道平行，组成共轭 π 体系（图中只表示相位连续的 ψ₁ 型重叠）。',
  },
];
const disFrames: Keyframe[] = [
  {
    title: '顺-3,4-二甲基环丁烯（Reactant）', pos: frame(0, false, 'd'), arrows: ['e1', 'e2'], orbs: ['sig'], ep: 0,
    photo: 'hν：π → π* 激发',
    text: '光照下电子激发后，反应在激发态上进行，转动方式与热反应相反。（简单环丁烯的光化学开环实际效率不高，这里主要用于对照规则。）',
  },
  {
    title: '过渡态（对旋, disrotatory‡）', ts: true, pos: frame(0.5, false, 'd'), bonds: TS_B, arrows: ['e1', 'e2'], orbs: ['rotD'], ep: 0.5,
    text: '光化学、4n 电子：对旋允许、顺旋禁阻（与热反应相反）。',
    orb: '激发后单占据的最高轨道是 ψ₃，它的两个末端系数符号相同，两端朝相反方向转动（对旋）才能让同色叶相对重叠。',
  },
  {
    title: '(2E,4E)-2,4-己二烯（Product）', pos: frame(1, false, 'd'), bonds: P_B, orbs: ['pi'], ep: 1,
    text: '对旋使两个甲基都转向外侧（或都转向内侧），得到 (E,E)-（或 (Z,Z)-）二烯。外–外转动空阻较小，图中画 (E,E)。',
  },
];
const PHOTO: Partial<ReactionBody> = {
  keyframes: disFrames,
  equation: '顺-3,4-二甲基环丁烯 —hν→ (2E,4E)-2,4-己二烯（对旋）',
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.35, type: 'R', label: '环丁烯' },
      { id: 'TS1', x: 0.5, E: 0.95, type: 'TS', label: 'hν / ‡' },
      { id: 'P', x: 1, E: 0.15, type: 'P', label: '(E,E)-二烯' },
    ],
  },
};

const rx: Reaction = {
  id: 'electrocyclic-4pi',
  module: 'pericyclic',
  netCharge: 0,
  equation: '顺-3,4-二甲基环丁烯 —△→ (2E,4Z)-2,4-己二烯（顺旋）',
  view: { target: [0, 0.4, 0], dir: [0.25, 0.45, -1], dist: 14 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4'].map((id) => ({ id, el: 'C' })), ...['H1', 'H2', 'H3', 'H4'].map((id) => ({ id, el: 'H' })), ...meAt('M3'), ...meAt('M4'),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C1', b: 'C4', o: 1 },
    { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C3', b: 'H3', o: 1 }, { a: 'C4', b: 'H4', o: 1 }, ...meB('C3', 'M3'), ...meB('C4', 'M4'),
  ],
  centers: { pi: ['C1', 'C2', 'C3', 'C4'] },
  lps: [],
  orbitals: [
    { id: 'sig', lobes: [{ between: ['C3', 'C4'], w: 0.5, ph: 1 }, ...pz('C1', 1, 0.85, 0.52), ...pz('C2', 1, 0.85, 0.52)] },
    { id: 'rot', lobes: [...term('C4', 'C1', 'M4', 1), ...term('C3', 'C2', 'M3', -1), ...pz('C1', 1, 0.8, 0.5), ...pz('C2', -1, 0.8, 0.5)] },
    { id: 'rotD', lobes: [...term('C4', 'C1', 'M4', 1), ...term('C3', 'C2', 'M3', -1), ...pz('C1', 1, 0.8, 0.5), ...pz('C2', 1, 0.8, 0.5)] },
    { id: 'pi', lobes: [...pz('C1', 1, 0.8, 0.5), ...pz('C2', 1, 0.8, 0.5), ...pz('C3', 1, 0.8, 0.5), ...pz('C4', 1, 0.8, 0.5)] },
  ],
  arrows: [
    { id: 'e1', from: { bond: ['C3', 'C4'] }, to: { bond: ['C2', 'C3'] }, side: [0, 1, 0], bend: 0.5 },
    { id: 'e2', from: { bond: ['C1', 'C2'] }, to: { bond: ['C1', 'C4'] }, side: [0, 1, 0], bend: 0.5 },
  ],
  keyframes: conFrames,
  variantFactor: 'cond',
  variants: { heat: conFrames, hv: PHOTO },
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: '环丁烯' },
      { id: 'TS1', x: 0.5, E: 0.85, type: 'TS', label: 'TS‡（顺旋）' },
      { id: 'P', x: 1, E: 0.15, type: 'P', label: '(E,Z)-二烯' },
    ],
  },
  factors: [
    {
      id: 'cond', label: '条件（Woodward–Hoffmann）', def: 0,
      options: [
        { label: '加热：顺旋（本例）', variant: 'heat', text: '4n π 电子、热反应：顺旋允许。顺-3,4-二甲基环丁烯 → (2E,4Z)-己二烯。' },
        { label: '光照：对旋', variant: 'hv', text: '4n π 电子、光化学：对旋允许。得到 (E,E)-（或 (Z,Z)-）己二烯。' },
      ],
    },
    {
      id: 'sub', label: '底物立体化学（Substrate）', def: 0,
      options: [
        { label: '顺-3,4-二甲基（本例）', text: '热顺旋：一个甲基向内、一个向外 → (E,Z)。' },
        { label: '反-3,4-二甲基', dE: { TS1: -0.03 }, text: '热顺旋：两个甲基可以同时向外 → (E,E)（另一种顺旋方向使两个甲基同时向内，空阻大，不发生；示意）。' },
      ],
    },
    {
      id: 'rel', label: '相关反应（Related）', def: 0,
      options: [
        { label: '6π 电环化', text: '4n+2 电子体系的规则相反：热对旋、光顺旋。', jump: 'electrocyclic-6pi' },
        { label: 'Nazarov 环化', text: '戊二烯基正离子的 4π 电环化（热顺旋）。', jump: 'nazarov' },
      ],
    },
  ],
  caveats: ['图中末端碳上的轨道叶随甲基一起转动，用来示意转动方向与相位匹配；系数大小为定性示意。', '光化学路径只用于对照选律；激发态的具体电子组态没有画出。', '产物画成刚开环时略扭曲的 s-顺式构象（Z 端甲基与内侧 H 拥挤），随后会转为更稳定的 s-反式构象。'],
};
export default rx;
