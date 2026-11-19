import type { LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, tet3, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, addH, relax } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const D2R = Math.PI / 180;
/*
 * Starts from the N-benzyl imine of cyclohexanone (formed in situ, see imine formation). Chair ring in the xy
 * plane (z up), C1=N on +x. H3O+ (pH ≈ 6) protonates N → iminium; BH3CN− delivers H− to C1 from the axial (top)
 * face → N-benzylcyclohexylamine (+ BH2CN + H2O).
 */
const RING = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'];
const chair: Pos = {};
RING.forEach((k, i) => {
  const a = i * 60 * D2R;
  chair[k] = [1.45 * Math.cos(a), 1.45 * Math.sin(a), i % 2 ? -0.25 : 0.25];
});
chair.N = vfrom(chair.C1, [1, 0, 0], 1.28);
const CC: DistC[] = [['C2', 'C3', 1.53], ['C3', 'C4', 1.53], ['C4', 'C5', 1.53], ['C5', 'C6', 1.53]];
const BR: DistC[] = [...CC, ['C1', 'C2', 1.51], ['C6', 'C1', 1.51], ['C1', 'N', 1.28]];
const BP: DistC[] = [...CC, ['C1', 'C2', 1.53], ['C6', 'C1', 1.53], ['C1', 'N', 1.47]];
const up = (C: Vec3, a: Vec3, b: Vec3): Vec3 => {
  const n = vnorm(vcross(vsub(a, C), vsub(b, C)));
  return n[2] < 0 ? vmul(n, -1) : n;
};
const R = relax(chair, BR, { iters: 800 });
const nTop = up(R.C1, R.C2, R.C6);
const uCN = vnorm(vsub(R.N, R.C1));
const dAtt = bent(uCN, nTop, 107);
/* amine: C1 pyramidalised away from the incoming H */
const g: Pos = { ...R };
for (const k of ['C2', 'C6', 'N']) g[k] = vadd(R[k], vmul(dAtt, -0.35));
const P = relax(g, BP, { iters: 800 });
/* N substituents: in the imine plane, Bn on the side away from C2 (E), H (after protonation) on the other side */
const rotAbout = (v: Vec3, ax: Vec3, deg: number): Vec3 => {
  const k = vnorm(ax);
  const a = deg * D2R;
  return vadd(vadd(vmul(v, Math.cos(a)), vmul(vcross(k, v), Math.sin(a))), vmul(k, vdot(k, v) * (1 - Math.cos(a))));
};
const back = vnorm(vsub(R.C1, R.N));
const s1 = rotAbout(back, nTop, 120);
const s2 = rotAbout(back, nTop, -120);
const [dBn, dNH] = vdot(s1, vsub(R.C2, R.C1)) < vdot(s2, vsub(R.C2, R.C1)) ? [s1, s2] : [s2, s1];
/* benzyl group (rigid, follows N) */
function benzyl(N: Vec3, d: Vec3): Pos {
  const Cb = vfrom(N, d, 1.47);
  const u = vnorm(vadd(d, vmul(nTop, 0.9)));
  const Cp1 = vfrom(Cb, u, 1.51);
  const w = vnorm(vcross(u, nTop));
  const cen = vfrom(Cp1, u, 1.39);
  const p: Pos = { Cb, Cp1 };
  for (let k = 2; k <= 6; k++) {
    const a = ((k - 1) * 60 * D2R);
    const dd = vnorm(vadd(vmul(u, -Math.cos(a)), vmul(w, Math.sin(a))));
    p['Cp' + k] = vfrom(cen, dd, 1.39);
    p['Hp' + k] = vfrom(cen, dd, 2.47);
  }
  const [h1, h2] = (() => {
    const t = tet3(vnorm(vsub(Cb, N)), nTop, 0);
    const free = t.filter((x) => vdot(x, u) < 0.9).sort((a2, b2) => vdot(a2, u) - vdot(b2, u));
    return [free[0], free[1]];
  })();
  p.Hb1 = vfrom(Cb, h1, 1.09);
  p.Hb2 = vfrom(Cb, h2, 1.09);
  return p;
}
/* BH3CN− above C1 (H toward C1), H3O+ near N (H toward N) */
function cyanoborate(Hpos: Vec3, dir: Vec3, bh: number, env: Pos = {}): Pos {
  const B = vfrom(Hpos, dir, bh);
  /* roll that keeps the other three substituents away from `env` */
  let t = tet3(dir, [0, 0, 1], 15);
  let bs = -Infinity;
  const E = Object.values(env);
  for (let r = 0; r < 120 && E.length; r += 5) {
    const tt = tet3(dir, [0, 0, 1], r);
    const m = Math.min(...tt.flatMap((d) => E.map((e) => Math.hypot(...vsub(vfrom(B, d, 1.4), e)))));
    if (m > bs) [bs, t] = [m, tt];
  }
  const flat = bh > 2 ? (d: Vec3) => vnorm(vsub(d, vmul(dir, vdot(d, dir)))) : (d: Vec3) => d;
  const Cc = vfrom(B, flat(t[0]), 1.6);
  return { B, Hx: Hpos, Hy2: vfrom(B, flat(t[1]), 1.21), Hy3: vfrom(B, flat(t[2]), 1.21), Cc, Nc: vfrom(Cc, vsub(Cc, B), 1.16) };
}
function hydronium(O: Vec3, toward: Vec3, donated: boolean): Pos {
  const d = vnorm(vsub(toward, O));
  const t = tet3(vmul(d, -1), [0, 0, 1], 30);
  return { Ow: O, Hw2: vfrom(O, t[0], 0.98), Hw3: vfrom(O, t[1], 0.98), ...(donated ? {} : { Hn: vfrom(O, d, 0.99) }) };
}
const memo: Record<string, Vec3> = {};
const HS: Record<string, string[]> = { C2: ['H2a', 'H2b'], C3: ['H3a', 'H3b'], C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'], C6: ['H6a', 'H6b'] };
const pairs = (b: DistC[]) => b.map(([a, c]) => [a, c] as [string, string]);
const F: Pos[] = [];
const OwR = vfrom(R.N, dNH, 2.95);
F[0] = { ...addH(R, pairs(BR), HS, memo), ...benzyl(R.N, dBn), ...cyanoborate(vfrom(R.C1, dAtt, 2.8), dAtt, 1.21), ...hydronium(OwR, R.N, false) };
F[2] = { ...F[0], Hn: vfrom(R.N, dNH, 1.02), ...hydronium(vfrom(R.N, dNH, 3.05), R.N, true) };
F[1] = { ...F[0], Hn: vfrom(R.N, dNH, 1.35), ...hydronium(vfrom(R.N, dNH, 2.6), R.N, true) };
/* k4: amine */
{
  memo.Hx = dAtt;
  const A = addH(P, pairs(BP), { ...HS, C1: ['Hx'] }, memo);
  const dNH2 = vnorm(vadd(dNH, vmul(dAtt, -0.35)));
  F[4] = { ...A, ...benzyl(P.N, vnorm(vadd(dBn, vmul(dAtt, -0.35)))), Hn: vfrom(P.N, dNH2, 1.02), ...cyanoborate(A.Hx, dAtt, 3.1), ...hydronium(vfrom(P.N, dNH2, 3.6), P.N, true) };
  F[4].Hx = A.Hx;
}
F[3] = Object.fromEntries(Object.keys(F[2]).map((k) => [k, vlerp(F[2][k], F[4][k], 0.5)]));
Object.assign(F[3], cyanoborate(vfrom(F[3].C1, dAtt, 1.5), dAtt, 1.35, Object.fromEntries(Object.entries(F[3]).filter(([k]) => !['B', 'Hx', 'Hy2', 'Hy3', 'Cc', 'Nc'].includes(k)))));
F[3].Hx = vfrom(F[3].C1, dAtt, 1.5);

const LP_C: Record<string, LpMode> = { nc1: { away: 'Cc', ang: 0 } };
const rx: Reaction = {
  id: 'reductive-amination',
  module: 'reduction',
  netCharge: 0,
  equation: '环己酮 + 苄胺 →（亚胺，pH ≈ 6）→ + NaBH₃CN → N-苄基环己胺（图中从亚胺开始，Na⁺ 未画出）',
  view: { target: [1.6, 0.6, 0.6], dir: [0.15, -0.9, 0.4], dist: 18 },
  atoms: [
    ...RING.map((id) => ({ id, el: 'C' })), ...['2', '3', '4', '5', '6'].flatMap((k) => [{ id: 'H' + k + 'a', el: 'H' }, { id: 'H' + k + 'b', el: 'H' }]),
    { id: 'N', el: 'N' }, { id: 'Hn', el: 'H' }, { id: 'Cb', el: 'C' }, { id: 'Hb1', el: 'H' }, { id: 'Hb2', el: 'H' },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ id: 'Cp' + k, el: 'C' })), ...[2, 3, 4, 5, 6].map((k) => ({ id: 'Hp' + k, el: 'H' })),
    { id: 'B', el: 'B' }, { id: 'Hx', el: 'H' }, { id: 'Hy2', el: 'H' }, { id: 'Hy3', el: 'H' }, { id: 'Cc', el: 'C' }, { id: 'Nc', el: 'N' },
    { id: 'Ow', el: 'O' }, { id: 'Hw2', el: 'H' }, { id: 'Hw3', el: 'H' },
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
    ...['2', '3', '4', '5', '6'].flatMap((k) => [{ a: 'C' + k, b: 'H' + k + 'a', o: 1 }, { a: 'C' + k, b: 'H' + k + 'b', o: 1 }]),
    { a: 'C1', b: 'N', o: 2, ref: 'C2' }, { a: 'N', b: 'Cb', o: 1 }, { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, { a: 'Cb', b: 'Cp1', o: 1 },
    { a: 'Cp1', b: 'Cp2', o: 2, ref: '@ring' }, { a: 'Cp2', b: 'Cp3', o: 1 }, { a: 'Cp3', b: 'Cp4', o: 2, ref: '@ring' }, { a: 'Cp4', b: 'Cp5', o: 1 }, { a: 'Cp5', b: 'Cp6', o: 2, ref: '@ring' }, { a: 'Cp6', b: 'Cp1', o: 1 },
    ...[2, 3, 4, 5, 6].map((k) => ({ a: 'Cp' + k, b: 'Hp' + k, o: 1 })),
    { a: 'B', b: 'Hx', o: 1 }, { a: 'B', b: 'Hy2', o: 1 }, { a: 'B', b: 'Hy3', o: 1 }, { a: 'B', b: 'Cc', o: 1 }, { a: 'Cc', b: 'Nc', o: 3 },
    { a: 'Ow', b: 'Hn', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'Ow', b: 'Hw3', o: 1 },
    { a: 'N', b: 'Hn', o: 0 }, { a: 'C1', b: 'Hx', o: 0 },
  ],
  centers: { ring: ['Cp1', 'Cp2', 'Cp3', 'Cp4', 'Cp5', 'Cp6'] },
  lps: [
    { id: 'nL', atom: 'N', toward: 'Hn' }, { id: 'nL2', atom: 'N', opp: ['C1', 'Cb', 'Hn'], on: 0 },
    { id: 'nc1', atom: 'Nc', away: 'Cc', ang: 0 },
    { id: 'ow1', atom: 'Ow', opp: ['Hn', 'Hw2', 'Hw3'] }, { id: 'ow2', atom: 'Ow', toward: 'Hn', on: 0 },
  ],
  orbitals: [
    {
      /* iminium π* (LUMO) — much lower than a neutral C=O π*, so the weak hydride donor BH3CN− still reacts */
      id: 'lumo',
      lobes: [
        { between: ['B', 'Hx'], w: 0.4, ph: 1 }, { at: 'C1', toward: 'Hx', len: 1.0, w: 0.58, ph: 1 }, { at: 'C1', away: 'Hx', len: 0.8, w: 0.5, ph: -1 },
        { at: 'N', par: ['C1', 'Hx'], len: 0.6, w: 0.4, ph: -1 }, { at: 'N', par: ['Hx', 'C1'], len: 0.6, w: 0.4, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'N'], f: 0.45, r: 0.42 }],
    },
  ],
  arrows: [
    { id: 'p1', from: { lp: 'nL' }, to: { atom: 'Hn' }, side: [0, 0, 1] },
    { id: 'p2', from: { bond: ['Ow', 'Hn'] }, to: { atom: 'Ow' }, side: [0, 0, 1], bend: 0.45 },
    { id: 'h1', from: { bond: ['B', 'Hx'] }, to: { bond: ['C1', 'Hx'] }, side: [0, -1, 0], bend: 0.45 },
    { id: 'h2', from: { bond: ['C1', 'N'] }, to: { atom: 'N' }, side: [0, -1, 0], bend: 0.45 },
  ],
  keyframes: [
    { title: 'N-苄基亚胺 + H₃O⁺（pH ≈ 6）+ BH₃CN⁻', pos: F[0], q: { Ow: '+', B: '−' }, lpSpec: LP_C, arrows: ['p1', 'p2'], ep: 0, text: '酮与苄胺先缩合成亚胺（机理见亚胺生成）。在弱酸性（pH ≈ 6）下，亚胺的 N 被质子化。' },
    { title: '过渡态 1（TS1‡，N 质子化）', ts: true, pos: F[1], bonds: { 'N-Hn': 0.5, 'Ow-Hn': 0.5 }, lp: { nL: 0.5, ow2: 0.5 }, lpSpec: LP_C, q: { Ow: 'δ+', N: 'δ+', B: '−' }, arrows: ['p1', 'p2'], ep: 0.15, text: '质子转移（亚胺比酮碱性强得多，pH 6 时有相当比例被质子化）。' },
    {
      title: '亚胺正离子（Iminium）', pos: F[2], bonds: { 'N-Hn': 1, 'Ow-Hn': 0 }, lp: { nL: 0, ow2: 1 }, lpSpec: { ...LP_C, ow1: { tet: ['Hw2', 'Hw3'], k: 0 }, ow2: { tet: ['Hw2', 'Hw3'], k: 1 } }, q: { N: '+', B: '−' }, arrows: ['h1', 'h2'], orbs: ['lumo'], ep: 0.32,
      text: 'C=N⁺ 比 C=O 亲电得多。BH₃CN⁻ 是很弱的负氢供体（CN 吸电子），只还原亚胺正离子，几乎不还原酮。',
      orb: '亚胺正离子的 π*（LUMO）比中性 C=O 的 π* 低得多（定性示意），弱的 B–H σ 供体也能与之有效作用，这就是 NaBH₃CN 的选择性来源。',
    },
    { title: '过渡态 2（TS2‡，负氢转移，决速）', ts: true, pos: F[3], bonds: { 'B-Hx': 0.5, 'C1-Hx': 0.5, 'C1-N': 1.5 }, lp: { nL2: 0.5 }, lpSpec: { ...LP_C, ow1: { tet: ['Hw2', 'Hw3'], k: 0 }, ow2: { tet: ['Hw2', 'Hw3'], k: 1 } }, q: { N: 'δ+', B: 'δ−' }, arrows: ['h1', 'h2'], orbs: ['lumo'], ep: 0.55, text: '负氢从直立方向加到 C1 上。' },
    { title: 'N-苄基环己胺', pos: F[4], bonds: { 'B-Hx': 0, 'C1-Hx': 1, 'C1-N': 1 }, lp: { nL2: 1 }, lpSpec: { ...LP_C, ow1: { tet: ['Hw2', 'Hw3'], k: 0 }, ow2: { tet: ['Hw2', 'Hw3'], k: 1 } }, exceptions: { B: 'electron-deficient' }, ep: 1, text: '得到仲胺。一锅完成“缩合 + 还原”，避免了直接烷基化胺时的多烷基化问题。' },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.55, type: 'R', label: '亚胺 + H₃O⁺' },
      { id: 'TS1', x: 0.15, E: 0.6, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.32, E: 0.5, type: 'I', label: '亚胺正离子' },
      { id: 'TS2', x: 0.55, E: 0.78, type: 'TS', label: 'TS2‡（负氢转移，决速）' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '仲胺' },
    ],
  },
  factors: [
    {
      id: 'pH', label: 'pH', def: 0,
      options: [
        { label: 'pH ≈ 6（本例）', text: '亚胺被质子化而羰基不被活化：只还原亚胺正离子。' },
        { label: 'pH ≈ 3–4', dE: { TS2: -0.05 }, text: '羰基也被质子化活化，开始与酮的直接还原竞争（示意）。' },
        { label: '中性 / 碱性', dE: { TS2: 0.2 }, text: '亚胺很少被质子化，还原很慢（示意）。' },
      ],
    },
    {
      id: 'reag', label: '还原剂（Reducing agent）', def: 0,
      options: [
        { label: 'NaBH₃CN（本例）', text: '弱负氢供体，选择性高；后处理注意可能放出 HCN。' },
        { label: 'NaBH(OAc)₃', text: '同样温和且选择性高，不含氰，现在更常用。' },
        { label: 'NaBH₄', dE: { TS2: -0.15 }, text: '太活泼，会直接还原酮（示意）。', jump: 'nabh4' },
      ],
    },
    {
      id: 'rel', label: '相关反应', def: 0,
      options: [
        { label: '亚胺生成', text: '还原胺化的第一阶段。', jump: 'imine' },
        { label: '直接 N-烷基化', text: '胺与卤代烷反应常得到多烷基化混合物；还原胺化可避免。' },
      ],
    },
  ],
  caveats: [
    '从已形成的亚胺开始画；Na⁺ 未画出，水溶液只画出一个 H₃O⁺。',
    'BH₂CN 实际与溶剂 / 水结合，图中只画出离开的硼物种。',
  ],
};
export default rx;
