import type { LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { fill2, tet3, vfrom, vlerp, vnorm, vsub } from '../../../engine/geom.ts';
import { RING } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Anisole, ring in the xz plane (normal +y), C1 (OMe) on +x. Li1 (above) and Li2 (below) each give one electron;
 * MeOH (stands in for EtOH) protonates C2 (ortho) from the top and, later, C5 (meta') from the bottom.
 * The radical anion is drawn as one localized resonance form: C2 carbanion, C5 radical, C1=C6 and C3=C4.
 * Product: 1-methoxycyclohexa-1,4-diene (the OMe stays on a C=C).
 */
const ring: Pos = {};
for (let k = 1; k <= 6; k++) ring['C' + k] = RING.Cp(k);
const Y: Vec3 = [0, 1, 0];
const radial = (k: number) => RING.rh(k);
/* methoxy: O on C1 in the ring plane, methyl anti to C2 side */
const O = vfrom(ring.C1, radial(1), 1.36);
const Cme = vfrom(O, vnorm(vsub(radial(1), [0, 0, 0.9])), 1.43);
const meH = tet3(vnorm(vsub(Cme, O)), Y, 0);
const OME: Pos = { O, Cme, Hme1: vfrom(Cme, meH[0], 1.09), Hme2: vfrom(Cme, meH[1], 1.09), Hme3: vfrom(Cme, meH[2], 1.09) };
/* ring H atoms: in-plane while sp2; at sp3 C2 / C5 the two H take the ±y tetrahedral slots */
function ringH(sp3: { C2?: number; C5?: number }): Pos {
  const o: Pos = {};
  for (const k of [2, 3, 4, 5, 6]) o['H' + k] = vfrom(ring['C' + k], radial(k), 1.08);
  const slots = (k: number) => {
    const [a, b] = fill2(ring['C' + k], ring['C' + (k - 1)], ring['C' + ((k % 6) + 1)]);
    return a[1] > b[1] ? [a, b] : [b, a]; /* [up, down] */
  };
  if (sp3.C2 !== undefined) {
    const [u, d] = slots(2);
    o.H2 = vfrom(ring.C2, vnorm(vlerp(radial(2), d, sp3.C2)), 1.09);
    o.up2 = u;
  }
  if (sp3.C5 !== undefined) {
    const [u, d] = slots(5);
    o.H5 = vfrom(ring.C5, vnorm(vlerp(radial(5), u, sp3.C5)), 1.09);
    o.dn5 = d;
  }
  return o;
}
/* methanol: O at distance d from the target carbon along `dir`, H pointing at the carbon */
function meoh(id: 'a' | 'b', C: Vec3, dir: Vec3, d: number, hDist: number | null): Pos {
  const Om = vfrom(C, dir, d);
  const toC = vnorm(vsub(C, Om));
  const Cm = vfrom(Om, vnorm(vsub(vlerp(dir, [1, 0, 0], 0.5), [0, 0, 0])), 1.42);
  const t = tet3(vnorm(vsub(Cm, Om)), Y, 30);
  const H = hDist === null ? vfrom(Om, toC, 0.97) : vfrom(C, dir, hDist);
  return { ['O' + id]: Om, ['C' + id]: Cm, ['Ho' + id]: H, ['H' + id + '1']: vfrom(Cm, t[0], 1.09), ['H' + id + '2']: vfrom(Cm, t[1], 1.09), ['H' + id + '3']: vfrom(Cm, t[2], 1.09) };
}
const up2 = ringH({ C2: 1 }).up2;
const dn5 = ringH({ C5: 1 }).dn5;
const LI1: Vec3 = [0, 2.6, 0];
const LI2: Vec3 = [0, -2.6, 0];
const LI1o: Vec3 = [-2.4, 3.3, -1.2];
const LI2o: Vec3 = [1.6, -3.4, 1.6];
const clean = (p: Pos) => {
  delete p.up2;
  delete p.dn5;
  return p;
};
const frame = (sp3: { C2?: number; C5?: number }, li1: Vec3, li2: Vec3, a: [number, number | null], b: [number, number | null]): Pos =>
  clean({ ...ring, ...OME, ...ringH(sp3), Li1: li1, Li2: li2, ...meoh('a', ring.C2, up2, a[0], a[1]), ...meoh('b', ring.C5, dn5, b[0], b[1]) });
const F: Pos[] = [
  frame({}, LI1, LI2, [3.3, null], [3.4, null]),
  frame({}, vlerp(LI1, LI1o, 0.5), LI2, [3.2, null], [3.4, null]),
  frame({}, LI1o, LI2, [3.0, null], [3.4, null]),
  frame({ C2: 0.5 }, LI1o, LI2, [2.65, 1.45], [3.4, null]),
  frame({ C2: 1 }, LI1o, LI2, [3.05, 1.09], [3.3, null]),
  frame({ C2: 1 }, LI1o, vlerp(LI2, LI2o, 0.5), [3.05, 1.09], [3.2, null]),
  frame({ C2: 1 }, LI1o, LI2o, [3.05, 1.09], [3.0, null]),
  frame({ C2: 1, C5: 0.5 }, LI1o, LI2o, [3.05, 1.09], [2.65, 1.45]),
  frame({ C2: 1, C5: 1 }, LI1o, LI2o, [3.05, 1.09], [3.05, 1.09]),
];
/* in the earlier frames the second methanol is not yet bound: keep its H on its own O */
for (const f of F.slice(0, 3)) f.Hoa = vfrom(f.Oa, vsub(ring.C2, f.Oa), 0.97);

const LP_ALK: Record<string, LpMode> = { oa1: { away: 'Ca', ang: 70.5, az: 0 }, oa2: { away: 'Ca', ang: 70.5, az: 120 }, oa3: { away: 'Ca', ang: 70.5, az: 240 } };
const LP_ALK2: Record<string, LpMode> = { ob1: { away: 'Cb', ang: 70.5, az: 0 }, ob2: { away: 'Cb', ang: 70.5, az: 120 }, ob3: { away: 'Cb', ang: 70.5, az: 240 } };
const rx: Reaction = {
  id: 'birch',
  module: 'reduction',
  netCharge: 0,
  equation: '苯甲醚 + 2 Li + 2 EtOH →（液 NH₃）1-甲氧基环己-1,4-二烯 + 2 LiOEt（图中 EtOH 画成 MeOH）',
  view: { target: [0, 0.3, 0], dir: [0.25, 0.5, 0.83], dist: 18 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6'].map((id) => ({ id, el: 'C' })), ...['H2', 'H3', 'H4', 'H5', 'H6'].map((id) => ({ id, el: 'H' })),
    { id: 'O', el: 'O' }, { id: 'Cme', el: 'C' }, ...['Hme1', 'Hme2', 'Hme3'].map((id) => ({ id, el: 'H' })),
    { id: 'Li1', el: 'Li' }, { id: 'Li2', el: 'Li' },
    { id: 'Oa', el: 'O' }, { id: 'Ca', el: 'C' }, { id: 'Hoa', el: 'H' }, ...['Ha1', 'Ha2', 'Ha3'].map((id) => ({ id, el: 'H' })),
    { id: 'Ob', el: 'O' }, { id: 'Cb', el: 'C' }, { id: 'Hob', el: 'H' }, ...['Hb1', 'Hb2', 'Hb3'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 2, ref: '@ring' }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 2, ref: '@ring' }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 2, ref: '@ring' },
    ...[2, 3, 4, 5, 6].map((k) => ({ a: 'C' + k, b: 'H' + k, o: 1 })),
    { a: 'C1', b: 'O', o: 1 }, { a: 'O', b: 'Cme', o: 1 }, ...['Hme1', 'Hme2', 'Hme3'].map((h) => ({ a: 'Cme', b: h, o: 1 })),
    { a: 'Oa', b: 'Ca', o: 1 }, { a: 'Oa', b: 'Hoa', o: 1 }, ...['Ha1', 'Ha2', 'Ha3'].map((h) => ({ a: 'Ca', b: h, o: 1 })),
    { a: 'Ob', b: 'Cb', o: 1 }, { a: 'Ob', b: 'Hob', o: 1 }, ...['Hb1', 'Hb2', 'Hb3'].map((h) => ({ a: 'Cb', b: h, o: 1 })),
    { a: 'C2', b: 'Hoa', o: 0 }, { a: 'C5', b: 'Hob', o: 0 },
  ],
  centers: { ring: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'] },
  lps: [
    { id: 'o1', atom: 'O', tet: ['C1', 'Cme'], k: 0 }, { id: 'o2', atom: 'O', tet: ['C1', 'Cme'], k: 1 },
    { id: 'li1', atom: 'Li1', toward: 'C5', e: 1 }, { id: 'li2', atom: 'Li2', toward: 'C5', e: 1 },
    { id: 'c2L', atom: 'C2', dir: [0, 1, 0], on: 0 }, { id: 'c5R', atom: 'C5', dir: [0, -1, 0], e: 1, on: 0 }, { id: 'c5L', atom: 'C5', dir: [0, -1, 0], on: 0 },
    { id: 'oa1', atom: 'Oa', tet: ['Ca', 'Hoa'], k: 0 }, { id: 'oa2', atom: 'Oa', tet: ['Ca', 'Hoa'], k: 1 }, { id: 'oa3', atom: 'Oa', toward: 'Hoa', on: 0 },
    { id: 'ob1', atom: 'Ob', tet: ['Cb', 'Hob'], k: 0 }, { id: 'ob2', atom: 'Ob', tet: ['Cb', 'Hob'], k: 1 }, { id: 'ob3', atom: 'Ob', toward: 'Hob', on: 0 },
  ],
  orbitals: [
    {
      /* SOMO of the anisole radical anion: the ψ5-type π* with a nodal plane through C1 and C4 (raised partner ψ4 is pushed up by OMe) */
      id: 'somo',
      lobes: [
        { at: 'C2', dir: [0, 1, 0], len: 0.8, w: 0.48, ph: 1 }, { at: 'C2', dir: [0, -1, 0], len: 0.8, w: 0.48, ph: -1 },
        { at: 'C3', dir: [0, 1, 0], len: 0.8, w: 0.48, ph: -1 }, { at: 'C3', dir: [0, -1, 0], len: 0.8, w: 0.48, ph: 1 },
        { at: 'C5', dir: [0, 1, 0], len: 0.8, w: 0.48, ph: 1 }, { at: 'C5', dir: [0, -1, 0], len: 0.8, w: 0.48, ph: -1 },
        { at: 'C6', dir: [0, 1, 0], len: 0.8, w: 0.48, ph: -1 }, { at: 'C6', dir: [0, -1, 0], len: 0.8, w: 0.48, ph: 1 },
      ],
      nodes: [{ at: 'C1', normal: [0, 0, 1], r: 0.9 }],
    },
  ],
  arrows: [
    { id: 's1', from: { lp: 'li1' }, to: { atom: 'C5' }, side: [1, 0, 0], half: true },
    { id: 's1b', from: { bond: ['C4', 'C5'] }, to: { bond: ['C3', 'C4'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 's1c', from: { bond: ['C2', 'C3'] }, to: { atom: 'C2' }, side: [0, 1, 0], bend: 0.45 },
    { id: 'p1', from: { lp: 'c2L' }, to: { atom: 'Hoa' }, side: [1, 0, 0] },
    { id: 'p2', from: { bond: ['Oa', 'Hoa'] }, to: { atom: 'Oa' }, side: [1, 0, 0], bend: 0.45 },
    { id: 's2', from: { lp: 'li2' }, to: { atom: 'C5' }, side: [1, 0, 0], half: true },
    { id: 'p3', from: { lp: 'c5L' }, to: { atom: 'Hob' }, side: [1, 0, 0] },
    { id: 'p4', from: { bond: ['Ob', 'Hob'] }, to: { atom: 'Ob' }, side: [1, 0, 0], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '苯甲醚 + Li / 液 NH₃ / EtOH', pos: F[0], radicals: ['Li1', 'Li2'], arrows: ['s1', 's1b', 's1c'], orbs: ['somo'], ep: 0,
      text: 'Li 在液氨中放出溶剂化电子。第一步：一个电子进入苯环的 π*，生成自由基负离子（图中画出它的一个共振式：C2 带负电荷、C5 带单电子）。',
      orb: '苯的两个简并 π*（LUMO）中，与 C1 有大系数的那个被 OMe 的给电子作用抬高，于是电子进入在 C1、C4 处有节面的那个（定性示意）：电子密度在邻位与间位，而不在 C1、C4。',
    },
    {
      title: '过渡态 1（TS1‡，单电子转移）', ts: true, pos: F[1], bonds: { 'C2-C3': 1.5, 'C3-C4': 1.5, 'C4-C5': 1.5 }, lp: { li1: 0.5, c2L: 0.5, c5R: 0.5 }, q: { Li1: 'δ+' }, radicals: ['Li2'], arrows: ['s1', 's1b', 's1c'], orbs: ['somo'], ep: 0.12,
      text: '电子转移。',
    },
    {
      title: '自由基负离子', pos: F[2], bonds: { 'C2-C3': 1, 'C3-C4': 2, 'C4-C5': 1 }, lp: { li1: 0, c2L: 1, c5R: 1 }, q: { Li1: '+', C2: '−' }, radicals: ['C5', 'Li2'], exceptions: { C5: 'radical' }, arrows: ['p1', 'p2'], ep: 0.24,
      text: '负电荷与单电子实际上离域在环上。醇（而不是氨）把它质子化：存在争议——对给电子取代基，主流观点认为质子化发生在邻位（C2），也有研究认为在间位。',
    },
    {
      title: '过渡态 2（TS2‡，第一次质子化，决速）', ts: true, pos: F[3], bonds: { 'C2-Hoa': 0.5, 'Oa-Hoa': 0.5 }, lp: { c2L: 0.5, oa3: 0.5 }, q: { Li1: '+', C2: 'δ−', Oa: 'δ−' }, radicals: ['C5', 'Li2'], arrows: ['p1', 'p2'], ep: 0.38,
      text: '质子化是决速步：所以必须加入醇作质子源，单用液氨反应很慢。',
    },
    {
      title: '环己二烯基自由基', pos: F[4], bonds: { 'C2-Hoa': 1, 'Oa-Hoa': 0 }, lp: { c2L: 0, oa3: 1 }, lpSpec: LP_ALK, q: { Li1: '+', Oa: '−' }, radicals: ['C5', 'Li2'], exceptions: { C5: 'radical' }, arrows: ['s2'], ep: 0.5,
      text: 'C2 变为 sp³。剩下的戊二烯基自由基再接受一个电子。',
    },
    {
      title: '过渡态 3（TS3‡，第二次单电子转移）', ts: true, pos: F[5], lp: { li2: 0.5, c5R: 0.5, c5L: 0.5 }, lpSpec: LP_ALK, q: { Li1: '+', Oa: '−', Li2: 'δ+' }, radicals: [], arrows: ['s2'], ep: 0.6,
      text: '第二个电子。',
    },
    {
      title: '环己二烯基负离子（戊二烯基负离子）', pos: F[6], lp: { li2: 0, c5R: 0, c5L: 1 }, lpSpec: LP_ALK, q: { Li1: '+', Li2: '+', Oa: '−', C5: '−' }, arrows: ['p3', 'p4'], ep: 0.7,
      text: '戊二烯基负离子在中心碳 C5 上的电荷密度最大，在这里质子化得到不共轭的 1,4-二烯（动力学控制）。',
    },
    {
      title: '过渡态 4（TS4‡，第二次质子化）', ts: true, pos: F[7], bonds: { 'C5-Hob': 0.5, 'Ob-Hob': 0.5 }, lp: { c5L: 0.5, ob3: 0.5 }, lpSpec: LP_ALK, q: { Li1: '+', Li2: '+', Oa: '−', C5: 'δ−', Ob: 'δ−' }, arrows: ['p3', 'p4'], ep: 0.82,
      text: '中心碳质子化。',
    },
    {
      title: '1-甲氧基环己-1,4-二烯', pos: F[8], bonds: { 'C5-Hob': 1, 'Ob-Hob': 0 }, lp: { c5L: 0, ob3: 1 }, lpSpec: { ...LP_ALK, ...LP_ALK2 }, q: { Li1: '+', Li2: '+', Oa: '−', Ob: '−' }, ep: 1,
      text: '给电子的 OMe 留在未被还原的双键上（烯醇醚）。酸性水解烯醇醚可得到环己烯酮——这是由芳香醚合成环己烯酮的常用路线。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.6, type: 'R', label: '苯甲醚 + Li' },
      { id: 'TS1', x: 0.12, E: 0.7, type: 'TS', label: 'TS1‡（SET）' },
      { id: 'I1', x: 0.24, E: 0.66, type: 'I', label: '自由基负离子' },
      { id: 'TS2', x: 0.38, E: 0.84, type: 'TS', label: 'TS2‡（质子化，决速）' },
      { id: 'I2', x: 0.5, E: 0.45, type: 'I', label: '环己二烯基自由基' },
      { id: 'TS3', x: 0.6, E: 0.5, type: 'TS', label: 'TS3‡（SET）' },
      { id: 'I3', x: 0.7, E: 0.38, type: 'I', label: '戊二烯基负离子' },
      { id: 'TS4', x: 0.82, E: 0.46, type: 'TS', label: 'TS4‡' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '1,4-二烯' },
    ],
  },
  factors: [
    {
      id: 'sub', label: '取代基（Substituent）', def: 0,
      options: [
        { label: '给电子基 OMe（本例）', text: '取代基留在双键上：1-取代-1,4-环己二烯。' },
        { label: '吸电子基 CO₂H / CO₂⁻', text: '取代基所在的碳被还原：得到 1-取代-2,5-环己二烯（取代基在 sp³ 碳上）。' },
        { label: '苯', text: '得到 1,4-环己二烯（不共轭），而不是更稳定的 1,3-二烯。' },
      ],
    },
    {
      id: 'site', label: '第一次质子化位置（存在争议）', def: 0,
      options: [
        { label: '邻位（本例，主流）', text: '计算与实验多支持给电子基的邻位质子化。' },
        { label: '间位', dE: { TS2: 0.05 }, text: '另一种观点认为在间位；两者最终给出同一种 1,4-二烯产物（示意）。' },
      ],
    },
    {
      id: 'h', label: '质子源（Proton source）', def: 0,
      options: [
        { label: 'EtOH / t-BuOH（本例）', text: '醇的酸性足以质子化自由基负离子。' },
        { label: '只有 NH₃', dE: { TS2: 0.25 }, text: '质子化太慢，反应很难进行（示意）。' },
        { label: '对照：炔烃', text: '同样的“电子转移–质子化”交替，用于炔烃得到反式烯烃。', jump: 'dissolving-metal-alkyne' },
      ],
    },
  ],
  caveats: [
    '自由基负离子和戊二烯基负离子都画成一个定域的共振式；实际电荷与单电子离域在环上。',
    'EtOH 画成 MeOH；溶剂化电子画成从 Li 原子直接转移，Li⁺ 与醇盐画成分开的离子。',
  ],
};
export default rx;
