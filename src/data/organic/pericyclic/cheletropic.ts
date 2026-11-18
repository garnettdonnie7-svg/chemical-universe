import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, fill2, vadd, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
/*
 * s-cis-1,3-Butadiene in the xz plane (C1 x > 0, C4 x < 0, termini on −z); SO₂ approaches in the same plane along −z
 * with its molecular plane perpendicular (the yz plane, O above / below). Linear cheletropic [4+1]: S bonds to both
 * termini, which rotate disrotatorily (mirror plane x = 0 kept) → 3-sulfolene (2,5-dihydrothiophene 1,1-dioxide).
 */
const R: Pos = { C2: [0.73, 0, 0], C3: [-0.73, 0, 0], C1: [1.47, 0, -1.12], C4: [-1.47, 0, -1.12] };
const pv = (deg: number): Vec3 => [1.25 * Math.cos(deg * D2R), 0, 1.25 * Math.sin(deg * D2R) - 0.35];
const P: Pos = { S: pv(-90), C1: pv(-18), C2: pv(54), C3: pv(126), C4: pv(198) };
/* terminal CH2 directions: reactant in plane (inside = toward the other terminus, outside), product up / down */
const inPlane = (C: Vec3, nb: Vec3, insideSign: number) => {
  const back = vnorm(vsub(nb, C));
  const perp = vnorm(vsub(X, vmul(back, back[0])));
  const a = vnorm(vadd(vmul(back, -0.5), vmul(perp, 0.866)));
  const b = vnorm(vadd(vmul(back, -0.5), vmul(perp, -0.866)));
  const inside = (insideSign < 0 ? a[0] < b[0] : a[0] > b[0]) ? a : b;
  return { inside, outside: inside === a ? b : a };
};
const r1 = inPlane(R.C1, R.C2, -1);
const r4 = inPlane(R.C4, R.C3, 1);
const ud = (C: string, a: string, b: string) => {
  const [u, v] = fill2(P[C], P[a], P[b]);
  return u[1] > v[1] ? { up: u, dn: v } : { up: v, dn: u };
};
const p1 = ud('C1', 'C2', 'S');
const p4 = ud('C4', 'C3', 'S');
/* disrotatory: inside H's of both termini turn up, outside H's turn down (mirror symmetric) */
function frame(t: number, Sz: number): Pos {
  const p: Pos = {};
  for (const k of ['C1', 'C2', 'C3', 'C4']) p[k] = vlerp(R[k], P[k], t);
  p.S = t > 0 ? vlerp([0, 0, Sz], P.S, t) : [0, 0, Sz];
  const d = (a: Vec3, b: Vec3) => vnorm(vlerp(a, b, t));
  p.H1a = vfrom(p.C1, d(r1.inside, p1.up), 1.09);
  p.H1b = vfrom(p.C1, d(r1.outside, p1.dn), 1.09);
  p.H4a = vfrom(p.C4, d(r4.inside, p4.up), 1.09);
  p.H4b = vfrom(p.C4, d(r4.outside, p4.dn), 1.09);
  const fill = (C: string, a: string, b: string) => vnorm(vmul(vadd(vnorm(vsub(p[a], p[C])), vnorm(vsub(p[b], p[C]))), -1));
  p.H2 = vfrom(p.C2, fill('C2', 'C1', 'C3'), 1.08);
  p.H3 = vfrom(p.C3, fill('C3', 'C4', 'C2'), 1.08);
  /* SO2: O–S–O ≈ 119° (reactant) → tetrahedral-like sulfone (product), O above / below, pointing away from the diene */
  const half = (59.5 + (54.75 - 59.5) * t) * D2R;
  const away: Vec3 = [0, 0, -1];
  p.O1 = vfrom(p.S, vadd(vmul(Y, Math.sin(half)), vmul(away, Math.cos(half))), 1.43 + 0.01 * t);
  p.O2 = vfrom(p.S, vadd(vmul(Y, -Math.sin(half)), vmul(away, Math.cos(half))), 1.43 + 0.01 * t);
  return p;
}
const far = frame(0, -5.0);
const near = frame(0, -3.9);
const ts = frame(0.45, -3.9);
const prod = frame(1, -3.9);

const rx: Reaction = {
  id: 'cheletropic',
  module: 'pericyclic',
  netCharge: 0,
  equation: '1,3-丁二烯 + SO₂ ⇌ 3-环丁烯砜（2,5-二氢噻吩-1,1-二氧化物）',
  view: { target: [0, 0.3, -1.2], dir: [0.35, 0.7, 0.7], dist: 14 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4'].map((id) => ({ id, el: 'C' })), { id: 'S', el: 'S' }, { id: 'O1', el: 'O' }, { id: 'O2', el: 'O' },
    ...['H1a', 'H1b', 'H2', 'H3', 'H4a', 'H4b'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 2 },
    { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C3', b: 'H3', o: 1 }, { a: 'C4', b: 'H4a', o: 1 }, { a: 'C4', b: 'H4b', o: 1 },
    { a: 'S', b: 'O1', o: 2 }, { a: 'S', b: 'O2', o: 2 }, { a: 'C1', b: 'S', o: 0 }, { a: 'C4', b: 'S', o: 0 },
  ],
  centers: { diene: ['C1', 'C2', 'C3', 'C4'] },
  lps: [
    { id: 'sL', atom: 'S', toward: 'C2' },
    { id: 'o11', atom: 'O1', away: 'S', ang: 60, az: 0, hint: [1, 0, 0] }, { id: 'o12', atom: 'O1', away: 'S', ang: 60, az: 180, hint: [1, 0, 0] },
    { id: 'o21', atom: 'O2', away: 'S', ang: 60, az: 0, hint: [1, 0, 0] }, { id: 'o22', atom: 'O2', away: 'S', ang: 60, az: 180, hint: [1, 0, 0] },
  ],
  orbitals: [
    {
      id: 'fmo',
      lobes: [
        { at: 'C1', toward: 'S', len: 0.9, w: 0.55, ph: 1 }, { at: 'C1', away: 'S', len: 0.7, w: 0.45, ph: -1 },
        { at: 'C4', toward: 'S', len: 0.9, w: 0.55, ph: -1 }, { at: 'C4', away: 'S', len: 0.7, w: 0.45, ph: 1 },
        { at: 'S', toward: 'C1', len: 0.9, w: 0.55, ph: 1 }, { at: 'S', toward: 'C4', len: 0.9, w: 0.55, ph: -1 },
      ],
      nodes: [{ at: 'S', normal: [1, 0, 0], r: 0.5 }],
    },
  ],
  arrows: [
    { id: 'k1', from: { lp: 'sL' }, to: { bond: ['C1', 'S'] }, side: [0, 1, 0], bend: 0.4 },
    { id: 'k2', from: { bond: ['C1', 'C2'] }, to: { bond: ['C2', 'C3'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'k3', from: { bond: ['C3', 'C4'] }, to: { bond: ['C4', 'S'] }, side: [0, 1, 0], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '1,3-丁二烯 + SO₂（Reactants）', pos: far, ep: 0,
      text: '螯变反应：两根新的 σ 键形成在同一个原子（S）上。SO₂ 的 S 既有孤对电子，又有空的 p 型轨道（LUMO）。',
    },
    {
      title: '前线轨道匹配（FMO interaction）', pos: near, arrows: ['k1', 'k2', 'k3'], orbs: ['fmo'], ep: 0.3,
      text: 'SO₂ 沿二烯平面（“线性”方式）接近两个末端碳的中点。',
      orb: '二烯 HOMO（ψ₂，两端反号）与 S 上垂直于 SO₂ 平面的空 p 轨道（两叶反号）同相重叠；同时 S 的孤对电子（HOMO）与二烯 LUMO（ψ₃，两端同号）作用。线性螯变 [π4s+ω2s]，热允许，二烯末端对旋。',
    },
    {
      title: '过渡态（对旋‡）', ts: true, pos: ts, bonds: { 'C1-S': 0.5, 'C4-S': 0.5, 'C1-C2': 1.5, 'C2-C3': 1.5, 'C3-C4': 1.5 }, lp: { sL: 0.5 }, arrows: ['k1', 'k2', 'k3'], orbs: ['fmo'], ep: 0.5,
      text: '两个末端碳对旋（保持镜面对称）：内侧的 H 转到同一面，外侧的 H 转到另一面。取代二烯中，对旋决定产物中取代基的顺反关系。',
    },
    {
      title: '3-环丁烯砜（3-Sulfolene）', pos: prod, bonds: { 'C1-S': 1, 'C4-S': 1, 'C1-C2': 1, 'C2-C3': 2, 'C3-C4': 1 }, lp: { sL: 0 }, ep: 1,
      text: '得到五元环砜，S 由 +4 价变为 +6 价。反应可逆：加热（约 110–130 °C）时放出 SO₂ 和丁二烯，所以环丁烯砜常作为方便称量的丁二烯来源（待核实温度）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '丁二烯 + SO₂' },
      { id: 'TS1', x: 0.5, E: 0.78, type: 'TS', label: 'TS‡（对旋）' },
      { id: 'P', x: 1, E: 0.35, type: 'P', label: '环丁烯砜' },
    ],
  },
  factors: [
    {
      id: 'dir', label: '方向（Direction）', def: 0,
      options: [
        { label: '加成（低温，本例）', text: '放热，但熵减小：低温有利于生成环丁烯砜。' },
        { label: '逆反应（加热）', dE: { R: -0.3 }, text: '高温下熵项占优，平衡移向丁二烯 + SO₂（示意）；逆反应同样为对旋，cis-2,5-二甲基环丁烯砜得到 (E,E)-2,4-己二烯（待核实）。' },
      ],
    },
    {
      id: 'rel', label: '相关反应（Related）', def: 0,
      options: [
        { label: '卡宾加成（[2+1] 螯变）', text: '卡宾与烯烃生成环丙烷也属于螯变反应。', jump: 'dichlorocarbene' },
        { label: '电环化（对比）', text: '同样用顺旋 / 对旋描述末端碳的转动。', jump: 'electrocyclic-4pi' },
      ],
    },
  ],
  caveats: ['SO₂ 中 S=O 画成双键（Lewis 结构记账）；环丁烯砜五元环画成平面正五边形，键角为示意。'],
};
export default rx;
