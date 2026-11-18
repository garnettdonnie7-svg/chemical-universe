import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, fill1, fill2, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
/* tunables */
const N_OFF: Vec3 = [-1, 0, -0.5];
const HX_SIDE = -1;
/*
 * Ethoxydimethylsulfonium ion (from ethanol + the chlorodimethylsulfonium ion made from DMSO + oxalyl chloride; these
 * activation steps are not drawn; ethanol stands in for 1-octanol, NMe₃ for Et₃N). S at the origin; the S–O–Ca–Ha1
 * chain and the S-methyl Cm1 lie roughly in the xy plane so that, once Cm1 is deprotonated, the ylide carbon can take
 * Ha1 through a five-membered ring.
 */
const S: Vec3 = [0, 0, 0];
const O = vfrom(S, [1, 0, 0], 1.62);
const Ca = vfrom(O, vnorm([0.42, 0.91, 0]), 1.45);
const dCm1 = vnorm([-0.25, 0.97, 0]);
const Cm1 = vfrom(S, dCm1, 1.8);
const dCm2 = fill1(S, O, Cm1);
const dCm2b = vnorm(vadd(dCm2, vmul(Z, -1.3)));
const Cm2 = vfrom(S, dCm2b, 1.8);
const lastM: Record<string, Vec3[]> = {};
function tetMatch(key: string, d: Vec3): Vec3[] {
  let best = tet3(d, Y, 0);
  const prev = lastM[key];
  if (prev) {
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const t = tet3(d, Y, r);
      const sc = t.reduce((s, x, i) => s + vdot(x, prev[i]), 0);
      if (sc > bs) [bs, best] = [sc, t];
    }
  }
  lastM[key] = best;
  return best;
}
/* Ca: Ha1 toward Cm1 (ring), Ha2 and Cb (methyl) fill */
const toCm1 = vnorm(vsub(Cm1, Ca));
function ethyl(Ca_: Vec3, O_: Vec3, ha1: Vec3, sp2: number): Pos {
  /* sp3 → sp2: Ha2 and Cb flatten into the plane of O, Ca, Ha1 */
  const [u, v] = fill2(Ca_, O_, vfrom(Ca_, ha1, 1));
  const dCb3 = u[2] > v[2] ? u : v;
  const dH23 = dCb3 === u ? v : u;
  const back = vnorm(vsub(O_, Ca_));
  const pl = vnorm(vsub(vadd(dCb3, dH23), vmul(back, vdot(vadd(dCb3, dH23), back))));
  const dCb2 = bent(back, vadd(pl, vmul(Z, 0.8)), 120);
  const dH22 = fill1(Ca_, O_, vfrom(Ca_, dCb2, 1));
  const dCb = vnorm(vlerp(dCb3, dCb2, sp2));
  const dH2 = vnorm(vlerp(dH23, dH22, sp2));
  const Cb = vfrom(Ca_, dCb, 1.51);
  const t = tetMatch('cb', dCb);
  return { Ca: Ca_, Cb, Ha2: vfrom(Ca_, dH2, 1.09), Hb1: vfrom(Cb, t[0], 1.09), Hb2: vfrom(Cb, t[1], 1.09), Hb3: vfrom(Cb, t[2], 1.09) };
}
/* S-methyls; Cm1 loses Hx to the amine, later gains Ha1 */
const t1 = tet3(dCm1, [-1, 0, 0], 0); /* one H outward (−x), two ±z: none points into the S–O–Ca ring */
const iX = [0, 1, 2].reduce((a, b) => (t1[a][2] * HX_SIDE > t1[b][2] * HX_SIDE ? a : b)); /* Hx points +z, toward the amine */
const keep = [0, 1, 2].filter((i) => i !== iX);
const HxR = vfrom(Cm1, t1[iX], 1.09);
const t2 = tet3(dCm2b, Y, 0);
const me2: Pos = { Cm2, Hm2a: vfrom(Cm2, t2[0], 1.09), Hm2b: vfrom(Cm2, t2[1], 1.09), Hm2c: vfrom(Cm2, t2[2], 1.09) };
function amine(N: Vec3, toward: Vec3, Hpos?: Vec3): Pos {
  const t = tet3(vnorm(vsub(N, toward)), Y, 30);
  const o: Pos = { N };
  t.forEach((d, i) => {
    const C = vfrom(N, d, 1.47);
    o['Cn' + (i + 1)] = C;
    tetMatch('n' + i, d).forEach((h, j) => (o['Hn' + (i + 1) + 'abc'[j]] = vfrom(C, h, 1.09)));
  });
  if (Hpos) o.Hx = Hpos;
  return o;
}
const NR = vadd(vfrom(Cm1, t1[iX], 2.8), N_OFF);
const toHx = (N: Vec3) => vnorm(vsub(HxR, N));
const ha1R = vfrom(Ca, toCm1, 1.09);
const F: Pos[] = [];
/* k0 alkoxysulfonium + NMe3 */
F.push({ S, O, ...ethyl(Ca, O, toCm1, 0), Ha1: ha1R, Cm1, Hm1a: vfrom(Cm1, t1[keep[0]], 1.09), Hm1b: vfrom(Cm1, t1[keep[1]], 1.09), Hx: HxR, ...me2, ...amine(NR, HxR) });
/* k1 TS1 deprotonation of the S-methyl */
const NT = vfrom(HxR, vmul(toHx(NR), -1), 1.3);
F.push({ ...F[0], Hx: vfrom(Cm1, t1[iX], 1.35), ...amine(NT, HxR, vfrom(Cm1, t1[iX], 1.35)) });
/* k2 sulfur ylide + HNMe3+; Ha1 now turned toward the ylide carbon */
const ha1Y = vfrom(Ca, vnorm(vsub(vfrom(Cm1, t1[iX], 1.09), Ca)), 1.09);
const NY = vadd(NR, [-1.0, -0.5, -1.2]);
F.push({ S, O, ...ethyl(Ca, O, toCm1, 0), Ha1: ha1Y, Cm1, Hm1a: vfrom(Cm1, t1[keep[0]], 1.08), Hm1b: vfrom(Cm1, t1[keep[1]], 1.08), ...me2, ...amine(NY, HxR, vfrom(NY, toHx(NY), 1.02)) });
/* k3 TS2: five-membered ring, Ha1 between Ca and Cm1, S–O stretching */
const OT = vfrom(S, [1, 0, 0], 2.0);
const CaT = vadd(Ca, [0.3, -0.05, 0]);
F.push({ S, O: OT, ...ethyl(CaT, OT, vnorm(vsub(Cm1, CaT)), 0.5), Ha1: vlerp(CaT, vfrom(Cm1, t1[iX], 1.09), 0.5), Cm1, Hm1a: vfrom(Cm1, t1[keep[0]], 1.09), Hm1b: vfrom(Cm1, t1[keep[1]], 1.09), ...me2, ...amine(NY, HxR, vfrom(NY, toHx(NY), 1.02)) });
/* k4 acetaldehyde + Me2S + HNMe3+ */
const OP = vfrom(S, [1, -0.15, 0], 3.2);
const CaP = vfrom(OP, vnorm([0.35, 0.94, 0]), 1.21);
/* Ha1 takes the site vacated by Hx (where the ylide lone pair pointed) */
const Ha1P = vfrom(Cm1, t1[iX], 1.09);
F.push({ S, O: OP, ...ethyl(CaP, OP, vnorm(vsub(vadd(CaP, [-1, 0.2, 0]), CaP)), 1), Ha1: Ha1P, Cm1, Hm1a: vfrom(Cm1, t1[keep[0]], 1.09), Hm1b: vfrom(Cm1, t1[keep[1]], 1.09), ...me2, ...amine(NY, HxR, vfrom(NY, toHx(NY), 1.02)) });

const nAtoms = [1, 2, 3].flatMap((i) => [{ id: 'Cn' + i, el: 'C' }, ...['a', 'b', 'c'].map((s) => ({ id: 'Hn' + i + s, el: 'H' }))]);
const nBonds = [1, 2, 3].flatMap((i) => [{ a: 'N', b: 'Cn' + i, o: 1 }, ...['a', 'b', 'c'].map((s) => ({ a: 'Cn' + i, b: 'Hn' + i + s, o: 1 }))]);
const rx: Reaction = {
  id: 'swern',
  module: 'oxidation',
  netCharge: 1,
  equation: 'EtOH + DMSO / (COCl)₂ / Et₃N（−78 °C）→ CH₃CHO + Me₂S（图中从烷氧基二甲基锍离子开始；乙醇代替 1-辛醇，NMe₃ 代替 Et₃N）',
  view: { target: [1.0, 1.0, 0.4], dir: [0.25, 0.35, 1], dist: 17 },
  atoms: [
    { id: 'S', el: 'S' }, { id: 'O', el: 'O' }, { id: 'Ca', el: 'C' }, { id: 'Cb', el: 'C' }, { id: 'Cm1', el: 'C' }, { id: 'Cm2', el: 'C' },
    ...['Ha1', 'Ha2', 'Hb1', 'Hb2', 'Hb3', 'Hm1a', 'Hm1b', 'Hx', 'Hm2a', 'Hm2b', 'Hm2c'].map((id) => ({ id, el: 'H' })),
    { id: 'N', el: 'N' }, ...nAtoms,
  ],
  bonds: [
    { a: 'S', b: 'O', o: 1 }, { a: 'O', b: 'Ca', o: 1 }, { a: 'Ca', b: 'Cb', o: 1 }, { a: 'Ca', b: 'Ha1', o: 1 }, { a: 'Ca', b: 'Ha2', o: 1 },
    { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, { a: 'Cb', b: 'Hb3', o: 1 },
    { a: 'S', b: 'Cm1', o: 1 }, { a: 'Cm1', b: 'Hm1a', o: 1 }, { a: 'Cm1', b: 'Hm1b', o: 1 }, { a: 'Cm1', b: 'Hx', o: 1 }, { a: 'Cm1', b: 'Ha1', o: 0 },
    { a: 'S', b: 'Cm2', o: 1 }, { a: 'Cm2', b: 'Hm2a', o: 1 }, { a: 'Cm2', b: 'Hm2b', o: 1 }, { a: 'Cm2', b: 'Hm2c', o: 1 },
    ...nBonds, { a: 'N', b: 'Hx', o: 0 },
  ],
  lps: [
    { id: 'sL', atom: 'S', opp: ['O', 'Cm1', 'Cm2'] }, { id: 'sN', atom: 'S', toward: 'O', on: 0 },
    { id: 'o1', atom: 'O', tet: ['S', 'Ca'], k: 0 }, { id: 'o2', atom: 'O', tet: ['S', 'Ca'], k: 1 },
    { id: 'nL', atom: 'N', toward: 'Hx' }, { id: 'cmL', atom: 'Cm1', toward: 'Hx', on: 0 },
  ],
  orbitals: [
    {
      id: 'ylide',
      lobes: [{ at: 'Cm1', toward: 'Ha1', len: 0.95, w: 0.56, ph: 1 }, { between: ['Ca', 'Ha1'], w: 0.45, ph: 1 }, { at: 'O', away: 'S', len: 0.6, w: 0.4, ph: 1 }, { at: 'S', away: 'O', len: 0.6, w: 0.42, ph: -1 }],
    },
  ],
  arrows: [
    { id: 'd1', from: { lp: 'nL' }, to: { atom: 'Hx' } },
    { id: 'd2', from: { bond: ['Cm1', 'Hx'] }, to: { atom: 'Cm1' }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'y1', from: { lp: 'cmL' }, to: { atom: 'Ha1' } },
    { id: 'y2', from: { bond: ['Ca', 'Ha1'] }, to: { bond: ['Ca', 'O'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'y3', from: { bond: ['S', 'O'] }, to: { atom: 'S' }, side: [0, -1, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '烷氧基二甲基锍离子 + 胺（Reactants）', pos: F[0], q: { S: '+' }, arrows: ['d1', 'd2'], ep: 0,
      text: '低温下 DMSO 先被草酰氯活化成氯代二甲基锍离子（放出 CO、CO₂），醇的 O 进攻 S，得到烷氧基锍离子（这些步骤没有画出）。加入胺后，S⁺ 旁甲基的 H 变得较酸，被胺夺去。',
    },
    {
      title: '过渡态 1（TS1‡，去质子）', ts: true, pos: F[1], bonds: { 'Cm1-Hx': 0.5, 'N-Hx': 0.5 }, lp: { nL: 0.5, cmL: 0.5 }, q: { S: '+', N: 'δ+', Cm1: 'δ−' }, arrows: ['d1', 'd2'], ep: 0.15,
      text: '去质子生成硫叶立德。',
    },
    {
      title: '硫叶立德（Sulfur ylide）', pos: F[2], bonds: { 'Cm1-Hx': 0, 'N-Hx': 1 }, lp: { nL: 0, cmL: 1 }, lpSpec: { cmL: { toward: 'Ha1' } }, q: { S: '+', Cm1: '−', N: '+' }, arrows: ['y1', 'y2', 'y3'], orbs: ['ylide'], ep: 0.32,
      text: '叶立德的碳负离子经五元环过渡态，从分子内夺取与 O 相连碳上的 H；同时生成 C=O，S–O 键断裂放出二甲硫醚。',
      orb: '叶立德碳的孤对电子与 Ca–H σ 键作用；C–H 电子流向 C–O 形成 π 键，S–O 键电子对回到 S 上（S 被还原）。',
    },
    {
      title: '过渡态 2（五元环消除‡，决速步）', ts: true, pos: F[3], bonds: { 'Cm1-Ha1': 0.5, 'Ca-Ha1': 0.5, 'Ca-O': 1.5, 'S-O': 0.5 }, lp: { cmL: 0.5, sN: 0.5 }, lpSpec: { cmL: { toward: 'Ha1' } }, q: { S: 'δ+', Cm1: 'δ−', N: '+' }, arrows: ['y1', 'y2', 'y3'], orbs: ['ylide'], ep: 0.55,
      text: '协同的分子内 β-消除（类似逆烯反应）。',
    },
    {
      title: '乙醛 + 二甲硫醚 + HNMe₃⁺', pos: F[4], bonds: { 'Cm1-Ha1': 1, 'Ca-Ha1': 0, 'Ca-O': 2, 'S-O': 0 }, lp: { cmL: 0, sN: 1 }, lpSpec: { sN: { opp: ['Cm1', 'Cm2'] }, sL: { tet: ['Cm1', 'Cm2'], k: 0 }, o1: { away: 'Ca', ang: 60, az: 0, ref: 'Cb' }, o2: { away: 'Ca', ang: 60, az: 180, ref: 'Cb' } }, q: { N: '+' }, ep: 1,
      text: '得到醛（不会继续被氧化成羧酸）和有恶臭的二甲硫醚。条件温和、无金属，常用于对酸敏感的底物。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: '烷氧基锍离子' },
      { id: 'TS1', x: 0.15, E: 0.55, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.32, E: 0.5, type: 'I', label: '硫叶立德' },
      { id: 'TS2', x: 0.55, E: 0.72, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '醛 + Me₂S' },
    ],
  },
  factors: [
    {
      id: 'temp', label: '温度（Temperature）', def: 0,
      options: [
        { label: '−78 °C（本例）', text: '活化中间体在低温下稳定。' },
        { label: '升温过早', dE: { TS2: 0.1 }, text: '氯代锍离子等中间体分解，或发生 Pummerer 型副反应，生成甲硫基甲基醚（MTM 醚）等副产物（示意）。' },
      ],
    },
    {
      id: 'rel', label: '相关氧化（Related）', def: 0,
      options: [
        { label: 'Swern（本例）', text: '活化 DMSO + 胺。' },
        { label: 'Dess–Martin', text: '高价碘试剂，室温中性条件。', jump: 'dess-martin' },
        { label: 'PCC / Jones', text: 'Cr(VI) 氧化。', jump: 'chromium-oxidation' },
      ],
    },
  ],
  caveats: ['DMSO 的活化（与草酰氯生成氯代二甲基锍离子）和醇与之结合两步没有画出。乙醇代替 1-辛醇，NMe₃ 代替 Et₃N。'],
};
export default rx;
