import type { AtomDef, BondDef, Keyframe, LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, addH, relax } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Stork enamine reaction: the pyrrolidine enamine of cyclohexanone (formed beforehand, like imine formation) adds to
 * acrylonitrile (Michael); the α-cyano carbanion of the zwitterion is C-protonated by water → iminium ion + HO⁻;
 * aqueous acid then hydrolyses the iminium to 2-(2-cyanoethyl)cyclohexanone (described in the text).
 * Built with the ring in the xy plane (z up), rotated at the end so that y is up: (x, y, z) -> (x, z, -y).
 * Acrylonitrile approaches C2 from its axial face, in a plane perpendicular to the attack axis; after the C–C bond
 * forms the side chain relaxes to a staggered conformation (same scheme as the Robinson Michael stage).
 */
const rot = (v: Vec3): Vec3 => [v[0], v[2], -v[1]];
function nerf(a: Vec3, b: Vec3, c: Vec3, len: number, ang: number, dih: number): Vec3 {
  const bc = vnorm(vsub(c, b));
  const n = vnorm(vcross(vsub(b, a), bc));
  const m = vcross(n, bc);
  const A = ang * D2R;
  const T = dih * D2R;
  return vadd(c, vadd(vmul(bc, -len * Math.cos(A)), vadd(vmul(m, len * Math.sin(A) * Math.cos(T)), vmul(n, len * Math.sin(A) * Math.sin(T)))));
}
const RING = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'];
const seed: Pos = {};
RING.forEach((k, i) => {
  const a = i * 60 * D2R;
  seed[k] = [1.45 * Math.cos(a), 1.45 * Math.sin(a), i % 2 ? -0.25 : 0.25];
});
seed.N = vfrom(seed.C1, [1, 0, 0], 1.38);
const CCr: DistC[] = [['C3', 'C4', 1.53], ['C4', 'C5', 1.53], ['C5', 'C6', 1.53]];
const pairs = (b: DistC[]) => b.map(([a, c]) => [a, c] as [string, string]);
const RING_H: Record<string, string[]> = { C3: ['H3a', 'H3b'], C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'], C6: ['H6a', 'H6b'] };
const PYR_H: Record<string, string[]> = { Cq1: ['Hq1', 'Hq2'], Cq2: ['Hq3', 'Hq4'], Cq3: ['Hq5', 'Hq6'], Cq4: ['Hq7', 'Hq8'] };
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const B2 = (a: string, b: string) => [a, b] as [string, string];

function build(): Pos[] {
  const memo: Record<string, Vec3> = {};
  const bE: DistC[] = [...CCr, ['C1', 'C2', 1.35], ['C2', 'C3', 1.51], ['C6', 'C1', 1.51], ['C1', 'N', 1.38]];
  const bK: DistC[] = [...CCr, ['C1', 'C2', 1.52], ['C2', 'C3', 1.54], ['C6', 'C1', 1.5], ['C1', 'N', 1.29]];
  const E = relax(seed, bE, { ang: { C1: 120, C2: 120 } });
  let n = vnorm(vcross(vsub(E.C1, E.C2), vsub(E.C3, E.C2)));
  if (n[2] > 0) n = vmul(n, -1);
  const K = relax({ ...E, Ca: vfrom(E.C2, n, 1.55) }, [...bK, ['C2', 'Ca', 1.55]]);
  const nK = vnorm(vsub(K.Ca, K.C2));
  const D = [3.3, 2.25, 1.55, 1.55, 1.55];
  const AB = [1.34, 1.4, 1.48, 1.5, 1.54];
  const BN = [1.43, 1.41, 1.39, 1.41, 1.46];
  const NN = [1.16, 1.17, 1.18, 1.17, 1.16];
  const CN = [1.38, 1.33, 1.29, 1.29, 1.29];
  const stag = (p: Pos, s: number) => {
    p.Cb = nerf(p.C3, p.C2, p.Ca, AB[s], 113, 180);
    p.Cn = nerf(p.C2, p.Ca, p.Cb, BN[s], s === 2 ? 118 : 110, 180);
    p.Nn = vfrom(p.Cn, vsub(p.Cn, p.Cb), NN[s]);
  };
  const ref: Pos = { ...K, Ca: vfrom(K.C2, nK, D[2]) };
  stag(ref, 2);
  let pxR = vnorm(vcross(vsub(ref.Ca, ref.Cb), vsub(ref.Cn, ref.Cb)));
  const cen0 = vmul(vadd(vadd(ref.C1, ref.C2), vadd(ref.C4, ref.C5)), 0.25);
  if (vdot(pxR, vsub(ref.Cb, cen0)) < 0) pxR = vmul(pxR, -1);
  const F: Pos[] = [];
  for (let s = 0; s < 5; s++) {
    const ring = s === 0 ? E : s === 1 ? (Object.fromEntries(Object.keys(E).map((k) => [k, vlerp(E[k], K[k], 0.35)])) as Pos) : K;
    const ax = s === 0 ? n : s === 1 ? vnorm(vadd(n, nK)) : nK;
    const p: Pos = { ...ring };
    p.N = vfrom(p.C1, vsub(ring.N, ring.C1), CN[s]);
    p.Ca = vfrom(p.C2, ax, D[s]);
    /* acrylonitrile in the plane ⟂ attack axis, chain direction aligned with the staggered chain it becomes */
    const r0 = vsub(ref.Cn, ref.Ca);
    const a = vnorm(vsub(r0, vmul(ax, vdot(r0, ax))));
    const w = vcross(ax, a);
    if (s <= 1) {
      p.Cb = vfrom(p.Ca, vadd(vmul(a, Math.cos(30 * D2R)), vmul(w, -0.5)), AB[s]);
      p.Cn = vfrom(p.Cb, vadd(vmul(a, Math.cos(30 * D2R)), vmul(w, 0.5)), BN[s]);
      p.Nn = vfrom(p.Cn, vsub(p.Cn, p.Cb), NN[s]);
      const u = vnorm(vsub(p.Cb, p.Ca));
      const rr = (t: number): Vec3 => vadd(vmul(u, Math.cos(t * D2R)), vmul(vcross(ax, u), Math.sin(t * D2R)));
      if (s === 0) {
        p.Ha1 = vfrom(p.Ca, rr(120), 1.08);
        p.Ha2 = vfrom(p.Ca, rr(-120), 1.08);
      }
    } else stag(p, s);
    /* water on the open face of Cb */
    let px = pxR;
    if (s >= 2) {
      px = vnorm(vcross(vsub(p.Ca, p.Cb), vsub(p.Cn, p.Cb)));
      const cen = vmul(vadd(vadd(p.C1, p.C2), vadd(p.C4, p.C5)), 0.25);
      if (vdot(px, vsub(p.Cb, cen)) < 0) px = vmul(px, -1);
    }
    p.Ow = s <= 1 ? vfrom(ref.Cb, pxR, 4.6) : vfrom(p.Cb, px, [0, 0, 3.0, 2.62, 3.05][s]);
    p.Hw1 = s === 3 ? vfrom(p.Cb, px, 1.36) : s === 4 ? vfrom(p.Cb, px, 1.09) : vfrom(p.Ow, vmul(px, -1), 0.97);
    p.Hw2 = vfrom(p.Ow, vadd(vmul(px, Math.cos(76 * D2R)), vmul(a, Math.sin(76 * D2R))), 0.97);
    /* pyrrolidine: planar pentagon in the enamine / iminium plane, N at one vertex */
    {
      const u = vnorm(vsub(p.N, p.C1));
      const c2 = vsub(p.C2, p.C1);
      const v = vnorm(vsub(c2, vmul(u, vdot(c2, u))));
      const R = 1.5 / (2 * Math.sin(36 * D2R));
      const c = vfrom(p.N, u, R);
      const pt = (t: number) => vadd(c, vadd(vmul(u, -R * Math.cos(t * D2R)), vmul(v, R * Math.sin(t * D2R))));
      p.Cq1 = pt(72);
      p.Cq2 = pt(144);
      p.Cq3 = pt(216);
      p.Cq4 = pt(288);
    }
    const heavy: [string, string][] = [...pairs(s <= 1 ? bE : bK), ['Ca', 'Cb'], ['Cb', 'Cn'], ['N', 'Cq1'], ['Cq1', 'Cq2'], ['Cq2', 'Cq3'], ['Cq3', 'Cq4'], ['Cq4', 'N']];
    if (s >= 1) heavy.push(['C2', 'Ca']);
    if (s === 4) heavy.push(['Cb', 'Hw1']);
    F[s] = addH(p, heavy, { ...RING_H, ...PYR_H, C2: ['H2'], ...(s === 0 ? {} : { Ca: ['Ha1', 'Ha2'] }), Cb: ['Hb1'] }, memo);
  }
  return F.map((f) => Object.fromEntries(Object.entries(f).map(([k, v]) => [k, rot(v)])) as Pos);
}

const F = build();
const atoms: AtomDef[] = [
  ...[...RING, 'Ca', 'Cb', 'Cn', 'Cq1', 'Cq2', 'Cq3', 'Cq4'].map((id) => ({ id, el: 'C' })), { id: 'N', el: 'N' }, { id: 'Nn', el: 'N' }, { id: 'Ow', el: 'O' },
  ...[...Object.values(RING_H).flat(), ...Object.values(PYR_H).flat(), 'H2', 'Ha1', 'Ha2', 'Hb1', 'Hw1', 'Hw2'].map((id) => ({ id, el: 'H' })),
];
const bonds: BondDef[] = [
  { a: 'C1', b: 'C2', o: 2 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
  { a: 'C1', b: 'N', o: 1 }, { a: 'N', b: 'Cq1', o: 1 }, { a: 'Cq1', b: 'Cq2', o: 1 }, { a: 'Cq2', b: 'Cq3', o: 1 }, { a: 'Cq3', b: 'Cq4', o: 1 }, { a: 'Cq4', b: 'N', o: 1 },
  ...Object.entries({ ...RING_H, ...PYR_H }).flatMap(([c, h]) => hb(c, h)), { a: 'C2', b: 'H2', o: 1 },
  { a: 'C2', b: 'Ca', o: 0 }, { a: 'Ca', b: 'Cb', o: 2 }, { a: 'Cb', b: 'Cn', o: 1 }, { a: 'Cn', b: 'Nn', o: 3 }, ...hb('Ca', ['Ha1', 'Ha2']), { a: 'Cb', b: 'Hb1', o: 1 },
  { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'Cb', b: 'Hw1', o: 0 },
];
const lps: LpDef[] = [
  { id: 'n1', atom: 'N', away: 'C1', ang: 90, az: 90, ref: 'Cq1' },
  { id: 'nn', atom: 'Nn', away: 'Cn', ang: 0 },
  { id: 'cb', atom: 'Cb', away: 'Hb1', ang: 90, az: 90, ref: 'Ca', on: 0 },
  { id: 'w1', atom: 'Ow', tet: ['Hw1', 'Hw2'], k: 0 }, { id: 'w2', atom: 'Ow', tet: ['Hw1', 'Hw2'], k: 1 }, { id: 'w3', atom: 'Ow', toward: 'Hw1', on: 0 },
];
const keyframes: Keyframe[] = [
  {
    title: '环己酮的吡咯烷烯胺 + 丙烯腈', pos: F[0], arrows: ['m1', 'm2', 'm3'], orbs: ['mich'], ep: 0,
    text: '烯胺由环己酮与吡咯烷脱水生成（与亚胺生成同理）。N 的孤对电子与 C=C 共轭，使 C2 富电子：烯胺是中性的“烯醇负离子等价物”，不需要强碱，也较少多烷基化。',
    orb: '烯胺 HOMO（C2 上系数大，N 上反相）与丙烯腈 LUMO（β-碳 Ca 上系数最大）同相重叠（定性示意）。',
  },
  {
    title: '过渡态 TS1‡（Michael 加成）', ts: true, pos: F[1], bonds: { 'C2-Ca': 0.5, 'C1-C2': 1.5, 'C1-N': 1.5, 'Ca-Cb': 1.5 }, lp: { n1: 0.5, cb: 0.5 }, q: { N: 'δ+', Cb: 'δ−' }, arrows: ['m1', 'm2', 'm3'], orbs: ['mich'], ep: 0.25,
    text: 'C2 从直立方向进攻丙烯腈的 β-碳；N 的孤对电子推动形成 C=N⁺。',
  },
  {
    title: '两性离子（亚胺离子 / α-氰基碳负离子）', pos: F[2], bonds: { 'C2-Ca': 1, 'C1-C2': 1, 'C1-N': 2, 'Ca-Cb': 1 }, lp: { n1: 0, cb: 1 }, q: { N: '+', Cb: '−' }, arrows: ['p1', 'p2'], ep: 0.5,
    text: '负电荷由氰基稳定（可写成烯亚胺负离子共振式），正电荷在亚胺离子上。',
  },
  { title: '过渡态 TS2‡（水使碳质子化）', ts: true, pos: F[3], bonds: { 'Cb-Hw1': 0.5, 'Ow-Hw1': 0.5 }, lp: { cb: 0.5, w3: 0.5 }, q: { N: '+', Cb: 'δ−', Ow: 'δ−' }, arrows: ['p1', 'p2'], ep: 0.75, text: '碳负离子从水中夺取质子。' },
  {
    title: '亚胺离子 + HO⁻', pos: F[4], bonds: { 'Cb-Hw1': 1, 'Ow-Hw1': 0 }, lp: { cb: 0, w3: 1 },
    lpSpec: { w1: { away: 'Hw2', ang: 70.5, az: 0, ref: 'Cb' }, w2: { away: 'Hw2', ang: 70.5, az: 120, ref: 'Cb' }, w3: { away: 'Hw2', ang: 70.5, az: 240, ref: 'Cb' } }, q: { N: '+', Ow: '−' }, ep: 1,
    text: '最后用稀酸水解亚胺离子（亚胺生成的逆过程）：水加到 C=N⁺ 上，再失去吡咯烷，得到 2-(2-氰乙基)环己酮。',
  },
];
const rx: Reaction = {
  id: 'stork-enamine',
  module: 'carbonyl',
  equation: '环己酮 + 吡咯烷 →（−H₂O）烯胺；+ CH₂=CHCN → 亚胺离子；H₃O⁺ → 2-(2-氰乙基)环己酮',
  netCharge: 0,
  atoms, bonds, lps, keyframes,
  view: { target: [1.0, -1.0, 0.6], dir: [0.4, 0.45, 0.8], dist: 19 },
  orbitals: [
    {
      id: 'mich',
      lobes: [
        { at: 'C2', toward: 'Ca', len: 0.95, w: 0.55, ph: 1 }, { at: 'C2', away: 'Ca', len: 0.75, w: 0.48, ph: -1 },
        { at: 'N', par: ['C2', 'Ca'], len: 0.55, w: 0.38, ph: -1 }, { at: 'N', par: ['Ca', 'C2'], len: 0.55, w: 0.38, ph: 1 },
        { at: 'Ca', toward: 'C2', len: 0.9, w: 0.52, ph: 1 }, { at: 'Ca', away: 'C2', len: 0.7, w: 0.46, ph: -1 },
        { at: 'Cb', par: ['C2', 'Ca'], len: 0.45, w: 0.32, ph: 1 }, { at: 'Cb', par: ['Ca', 'C2'], len: 0.45, w: 0.32, ph: -1 },
      ],
      nodes: [{ between: ['Ca', 'Cb'], f: 0.5, r: 0.4 }],
    },
  ],
  arrows: [
    { id: 'm1', from: { lp: 'n1' }, to: { bond: B2('C1', 'N') } },
    { id: 'm2', from: { bond: B2('C1', 'C2') }, to: { bond: B2('C2', 'Ca') }, bend: 0.45 },
    { id: 'm3', from: { bond: B2('Ca', 'Cb') }, to: { atom: 'Cb' }, bend: 0.45 },
    { id: 'p1', from: { lp: 'cb' }, to: { atom: 'Hw1' } },
    { id: 'p2', from: { bond: B2('Ow', 'Hw1') }, to: { atom: 'Ow' }, bend: 0.45 },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '烯胺 + 丙烯腈' },
      { id: 'TS1', x: 0.25, E: 0.76, type: 'TS', label: 'TS1‡（Michael）' },
      { id: 'I1', x: 0.5, E: 0.56, type: 'I', label: '两性离子' },
      { id: 'TS2', x: 0.75, E: 0.62, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.34, type: 'P', label: '亚胺离子 + HO⁻' },
    ],
  },
  caveats: ['烯胺的生成与最后的水解只在说明中描述（见亚胺生成）。', '吡咯烷环画成平面五边形（实际为信封式）；各步能量高低为定性示意。'],
  factors: [
    {
      id: 'regio', label: '区域选择性（2-甲基环己酮）', def: 0,
      options: [
        { label: '烯胺（本例的方法）', text: '2-甲基环己酮的烯胺双键主要在取代较少的一侧（取代较多的烯胺中 C2-甲基与 N 上的 CH₂ 有 A(1,3) 张力），所以烷基化发生在 C6。' },
        { label: '烯醇负离子（热力学条件）', text: '平衡条件下的烯醇负离子在取代较多的 C2 上反应——与烯胺相反。', jump: 'enolate-control' },
      ],
    },
    {
      id: 'el', label: '亲电试剂（Electrophile）', def: 0,
      options: [
        { label: 'Michael 受体（丙烯腈，本例）', text: '烯胺与缺电子烯烃的共轭加成很好。' },
        { label: '活泼卤代烃（烯丙基 / 苄基溴）', dE: { TS1: 0.04 }, text: 'C-烷基化可以进行；简单卤代烷容易发生 N-烷基化（副反应）。' },
        { label: '酰氯', dE: { TS1: -0.04 }, text: 'C-酰化，水解后得到 1,3-二酮。' },
      ],
    },
    {
      id: 'next', label: '后续（Workup）', def: 0,
      options: [
        { label: 'H₃O⁺ 水解', text: '亚胺离子水解，再生酮羰基并放出吡咯烷。', jump: 'imine' },
        { label: '与 MVK：Robinson 环化的烯胺版本', text: '用 MVK 作受体，水解后得到 1,5-二酮，可继续分子内羟醛缩合。', jump: 'robinson' },
      ],
    },
  ],
};
export default rx;
