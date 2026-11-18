import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, fill1, fill2, merge, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
/*
 * Cyclopentadiene in the xz plane (normal +y), same frame as P01; dichloroketene adds to the C1=C2 bond from above.
 * The ketene's carbonyl carbon (Cc) bonds to C1 (next to CH₂) first, the CCl₂ carbon (Ca) to C2 later (asynchronous).
 * Product: 7,7-dichlorobicyclo[3.2.0]hept-2-en-6-one.
 */
const cp = (): Pos => {
  const p: Pos = { C5: [0, 0, -1.2], C1: [1.14, 0, -0.37], C2: [0.705, 0, 0.97], C3: [-0.705, 0, 0.97], C4: [-1.14, 0, -0.37] };
  (['3', '4'] as const).forEach((k) => (p['H' + k] = vfrom(p['C' + k], p['C' + k], 1.08)));
  return p;
};
const CP = cp();
const nh = vnorm(vsub(vlerp(CP.C1, CP.C2, 0.5), [0, 0, 0]));
/* reactant / product substituents on C1, C2, C5 */
const [u1a, u1b] = fill2(CP.C1, CP.C5, CP.C2);
const up1 = u1a[1] > u1b[1] ? u1a : u1b;
const [u2a, u2b] = fill2(CP.C2, CP.C1, CP.C3);
const up2 = u2a[1] > u2b[1] ? u2a : u2b;
const [h5a, h5b] = fill2(CP.C5, CP.C1, CP.C4);
const H5: Pos = { H5a: vfrom(CP.C5, h5a[1] > h5b[1] ? h5a : h5b, 1.09), H5b: vfrom(CP.C5, h5a[1] > h5b[1] ? h5b : h5a, 1.09) };
/* product four-membered ring */
const PC: Pos = { Cc: vfrom(CP.C1, up1, 1.54), Ca: vfrom(CP.C2, up2, 1.56) };
const dO_P = fill1(PC.Cc, CP.C1, PC.Ca);
const [cl1, cl2] = fill2(PC.Ca, CP.C2, PC.Cc);
/* reactant ketene above C1, axis along nh (Ca outside, O over the ring), molecular plane vertical */
function ketene(Cc: Vec3, ax: Vec3): Pos {
  const Ca = vfrom(Cc, ax, 1.31);
  const O = vfrom(Cc, ax, -1.16);
  const back = vmul(ax, -1);
  return { Cc, Ca, O, Cl1: vfrom(Ca, bent(back, Y, 120), 1.72), Cl2: vfrom(Ca, bent(back, vmul(Y, -1), 120), 1.72) };
}
const K0 = ketene(vfrom(CP.C1, Y, 3.4), nh);
const K1 = ketene(vfrom(CP.C1, Y, 2.9), nh);
/* match product Cl directions to the reactant ones */
const [pCl1, pCl2] = vdot(cl1, vnorm(vsub(K1.Cl1, K1.Ca))) >= vdot(cl2, vnorm(vsub(K1.Cl1, K1.Ca))) ? [cl1, cl2] : [cl2, cl1];
const PROD: Pos = {
  ...CP, ...H5, ...PC, O: vfrom(PC.Cc, dO_P, 1.2), Cl1: vfrom(PC.Ca, pCl1, 1.77), Cl2: vfrom(PC.Ca, pCl2, 1.77),
  H1: vfrom(CP.C1, fill1(CP.C1, CP.C5, CP.C2, PC.Cc), 1.09), H2: vfrom(CP.C2, fill1(CP.C2, CP.C1, CP.C3, PC.Ca), 1.09),
};
const sp2H = (p: Pos): Pos => ({ H1: vfrom(p.C1, fill1(p.C1, p.C5, p.C2), 1.08), H2: vfrom(p.C2, fill1(p.C2, p.C1, p.C3), 1.08) });
const R0: Pos = merge(CP, H5, sp2H(CP), K0);
const R1: Pos = merge(CP, H5, sp2H(CP), K1);
/* TS: Cc–C1 well advanced (≈1.95 Å), Ca still far from C2 (≈2.6 Å) */
const lerpPos = (A: Pos, B: Pos, t: number): Pos => {
  const o: Pos = {};
  for (const k in A) o[k] = vlerp(A[k], B[k], t);
  return o;
};
const TS = lerpPos(R1, PROD, 0.5);
TS.Cc = vfrom(CP.C1, vnorm(vlerp(Y, up1, 0.6)), 1.95);
TS.O = vfrom(TS.Cc, vnorm(vsub(TS.Cc, TS.Ca)), 1.18);

const rx: Reaction = {
  id: 'ketene-2plus2',
  module: 'pericyclic',
  netCharge: 0,
  equation: 'Cl₂C=C=O + 环戊二烯 → 7,7-二氯双环[3.2.0]庚-2-烯-6-酮',
  view: { target: [0.8, 1.2, 0.2], dir: [1, 0.45, 0.55], dist: 15 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'Cc', 'Ca'].map((id) => ({ id, el: 'C' })), { id: 'O', el: 'O' }, { id: 'Cl1', el: 'Cl' }, { id: 'Cl2', el: 'Cl' },
    ...['H1', 'H2', 'H3', 'H4', 'H5a', 'H5b'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 2 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C1', o: 1 },
    { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C3', b: 'H3', o: 1 }, { a: 'C4', b: 'H4', o: 1 }, { a: 'C5', b: 'H5a', o: 1 }, { a: 'C5', b: 'H5b', o: 1 },
    { a: 'Ca', b: 'Cc', o: 2 }, { a: 'Cc', b: 'O', o: 2 }, { a: 'Ca', b: 'Cl1', o: 1 }, { a: 'Ca', b: 'Cl2', o: 1 },
    { a: 'C1', b: 'Cc', o: 0 }, { a: 'C2', b: 'Ca', o: 0 },
  ],
  lps: [
    { id: 'o1', atom: 'O', away: 'Cc', ang: 60, az: 0, hint: [0, 0, 1] }, { id: 'o2', atom: 'O', away: 'Cc', ang: 60, az: 180, hint: [0, 0, 1] },
    ...[1, 2].flatMap((k) => [0, 120, 240].map((az, i) => ({ id: `cl${k}${i}`, atom: 'Cl' + k, away: 'Ca', ang: 70.5, az, ref: 'Cc' }))),
  ],
  orbitals: [
    {
      id: 'fmo1',
      lobes: [
        ...pz('C1', 1, 0.9, 0.55), ...pz('C2', 1, 0.9, 0.55),
        { at: 'Cc', toward: 'C1', len: 1.1, w: 0.62, ph: 1 }, { at: 'Cc', away: 'C1', len: 0.8, w: 0.5, ph: -1 },
        { at: 'O', par: ['C1', 'Cc'], len: 0.55, w: 0.42, ph: 1 }, { at: 'O', par: ['Cc', 'C1'], len: 0.55, w: 0.42, ph: -1 },
      ],
    },
    {
      id: 'fmo2',
      lobes: [
        ...pz('C1', 1, 0.75, 0.48), ...pz('C2', -1, 0.75, 0.48),
        { at: 'Ca', toward: 'C2', len: 1.0, w: 0.6, ph: -1 }, { at: 'Ca', away: 'C2', len: 1.0, w: 0.6, ph: 1 },
      ],
    },
  ],
  arrows: [
    { id: 'a1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C1', 'Cc'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'a2', from: { bond: ['Ca', 'Cc'] }, to: { bond: ['Ca', 'C2'] }, side: [0, 0, 1], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '二氯乙烯酮 + 环戊二烯（Reactants）', pos: R0, ep: 0,
      text: '二氯乙烯酮（由 Cl₂CHCOCl + Et₃N 或 Cl₃CCOCl + Zn 原位生成）的中心碳 sp 杂化，C=C 与 C=O 的 π 体系互相垂直。一般烯烃的热 [2+2] 是禁阻的，烯酮却能顺利发生。',
    },
    {
      title: '正交接近（Orthogonal approach）', pos: R1, arrows: ['a1', 'a2'], orbs: ['fmo1'], ep: 0.25,
      text: '烯酮与烯烃互相垂直地接近：烯烃 π 电子先进攻烯酮的羰基碳 Cc（亲电性最强），随后 CCl₂ 碳与另一个烯碳成键。',
      orb: '烯烃 HOMO（π）与烯酮 LUMO（C=O 的 π*，位于烯酮分子平面内，Cc 上系数大）同相重叠；同时烯酮 HOMO（C=C π，垂直于分子平面）与烯烃 LUMO 作用。这种正交排列对应 [π2s+π2a]：烯酮以异面方式参与，因此热允许。',
    },
    {
      title: '过渡态（非同步协同‡）', ts: true, pos: TS, bonds: { 'C1-Cc': 0.6, 'C2-Ca': 0.3, 'C1-C2': 1.5, 'Ca-Cc': 1.5 }, arrows: ['a1', 'a2'], orbs: ['fmo2'], ep: 0.5,
      text: 'Cc–C1 键比 Ca–C2 键形成得早得多（高度非同步）；正电荷部分落在 C2 上，被相邻的 C3=C4 稳定，这也决定了区域选择性（羰基碳连在 CH₂ 旁的 C1 上）。',
      orb: '第二个键由烯酮 C=C 的 π 电子（Ca 上）与烯烃 C2 的轨道重叠形成。',
    },
    {
      title: '环丁酮产物（Product）', pos: PROD, bonds: { 'C1-Cc': 1, 'C2-Ca': 1, 'C1-C2': 1, 'Ca-Cc': 1 }, ep: 1,
      text: '得到顺式稠合的 7,7-二氯双环[3.2.0]庚-2-烯-6-酮（环丁酮）。脱氯后可得环丁酮，是合成前列腺素等的重要中间体。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '烯酮 + 双烯' },
      { id: 'TS1', x: 0.5, E: 0.78, type: 'TS', label: 'TS‡' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '环丁酮' },
    ],
  },
  factors: [
    {
      id: 'mech', label: '机理（存在争议）', def: 0,
      options: [
        { label: '[π2s+π2a] 协同（本例）', text: '经典的 Woodward–Hoffmann 解释：烯酮以异面方式参与，热允许、一步完成，烯烃构型保持（顺式烯烃得顺式产物）。' },
        { label: '高度非同步 / 两步', dE: { TS1: 0.04 }, text: '计算研究认为过渡态高度非同步，接近先形成 C–C 键的两性离子；极性溶剂或富电子烯烃时甚至可能分两步，但立体专一性通常仍保持（示意）。' },
      ],
    },
    {
      id: 'alk', label: '烯烃（Alkene）', def: 0,
      options: [
        { label: '环戊二烯（本例）', text: '富电子且第二个双键稳定 C2 上的正电荷，反应很快；只发生 [2+2]，不发生 Diels–Alder。' },
        { label: '普通烯烃', dE: { TS1: 0.1 }, text: '反应较慢（示意）。' },
        { label: '两分子普通烯烃（热）', dE: { TS1: 0.5 }, text: '普通烯烃之间的热 [2+2]（[π2s+π2s]）是对称性禁阻的；需要光照。', jump: 'photo-2plus2' },
      ],
    },
  ],
  caveats: ['烯酮接近的方向与转动为示意；过渡态中两根新键的长度按“高度非同步”画出。'],
};
export default rx;
