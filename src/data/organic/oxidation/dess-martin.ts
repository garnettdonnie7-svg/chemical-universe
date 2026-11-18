import type { LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill1, fill2, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
/* tunables */
const CA_HINT: Vec3 = [-0.3, -1, 0.5];
const ALK_DIR: Vec3 = [-0.9, -0.2, 0.4];
/*
 * Dess–Martin periodinane: square-pyramidal I(V). Aryl carbon (Cip) apical (+y), the lone pair trans to it (−y);
 * four basal O: the benziodoxolone ring O (+x), acetate A (+z), acetate B (−x), acetate C (−z).
 * Step 1: ethanol replaces acetate B (its H goes to B's carbonyl O → AcOH). Step 2: acetate A's carbonyl O removes the
 * α-H of the ethoxy group while I–OEt and I–OA break → acetaldehyde + AcOH + I(III) iodinane. (Ethanol for 1-octanol.)
 */
const I: Vec3 = [0, 0, 0];
const Cip: Vec3 = [0, 2.1, 0];
const Oring: Vec3 = vfrom(I, vnorm([1, 0.17, 0]), 2.07);
const Car2: Vec3 = vfrom(Cip, vnorm([0.97, 0.26, 0]), 1.4);
const Cco: Vec3 = vfrom(Oring, vnorm([0.32, 0.95, 0]), 1.32);
const Oexo = vfrom(Cco, fill1(Cco, Car2, Oring), 1.21);
/* benzene ring fused at Cip–Car2, on the side away from I */
const edge = vnorm(vsub(Car2, Cip));
const perp: Vec3 = vnorm([-edge[1], edge[0], 0]);
const ctr = vadd(vlerp(Cip, Car2, 0.5), vmul(perp, 1.21));
const ring: Pos = { Cip, Car2 };
{
  const a0 = Math.atan2(Cip[1] - ctr[1], Cip[0] - ctr[0]);
  const a1 = Math.atan2(Car2[1] - ctr[1], Car2[0] - ctr[0]);
  const step = Math.sign(((a1 - a0 + 3 * Math.PI) % (2 * Math.PI)) - Math.PI) || 1;
  for (let k = 2; k < 6; k++) {
    const th = a0 + step * k * 60 * D2R;
    const C: Vec3 = [ctr[0] + 1.4 * Math.cos(th), ctr[1] + 1.4 * Math.sin(th), 0];
    ring['Cr' + k] = C;
    ring['Hr' + k] = vfrom(C, vnorm(vsub(C, ctr)), 1.08);
  }
}
const core: Pos = { I, ...ring, Cco, Oring, Oexo };
/* basal ligand directions */
const dA = vnorm([0, -0.07, 1]);
const dB = vnorm([-1, -0.07, 0]);
const dC = vnorm([0, -0.07, -1]);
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
/** acetate on oxygen O (bonded toward `back`): C out at 118°, carbonyl O on the `cSide` side */
function acetate(p: string, O: Vec3, back: Vec3, hint: Vec3, cSide: Vec3): Pos {
  const dCx = bent(back, hint, 118);
  const C = vfrom(O, dCx, 1.34);
  const Oc = vfrom(C, bent(vnorm(vsub(O, C)), cSide, 123), 1.21);
  const dq = fill1(C, O, Oc);
  const Cq = vfrom(C, dq, 1.5);
  const t = tetMatch(p, dq);
  return { ['O' + p]: O, ['C' + p]: C, ['Oc' + p]: Oc, ['Cq' + p]: Cq, ['H' + p + '1']: vfrom(Cq, t[0], 1.09), ['H' + p + '2']: vfrom(Cq, t[1], 1.09), ['H' + p + '3']: vfrom(Cq, t[2], 1.09) };
}
const shift = (o: Pos, d: Vec3): Pos => {
  const r: Pos = {};
  for (const k in o) r[k] = vadd(o[k], d);
  return r;
};
const OA0 = vfrom(I, dA, 2.1);
const accA = acetate('A', OA0, vmul(dA, -1), CA_HINT, [-1, 0, 0]);
const accC = acetate('C', vfrom(I, dC, 2.1), vmul(dC, -1), [0.3, -1, 0], [0.3, -1, 0]);
const accB = acetate('B', vfrom(I, dB, 2.1), vmul(dB, -1), [0, -0.4, -1], [0, -1, 0]);
/* ethanol / ethoxy */
function ethoxy(Oe: Vec3, dCa: Vec3, dHalpha: Vec3, He?: Vec3): Pos {
  const Ca = vfrom(Oe, dCa, 1.43);
  const ha = vfrom(Ca, dHalpha, 1.09);
  const [u, v] = fill2(Ca, Oe, ha);
  const dCb = u[1] > v[1] ? u : v;
  const Cb = vfrom(Ca, dCb, 1.52);
  const t = tetMatch('eb', dCb);
  const o: Pos = { Oe, Ca, Hal: ha, Ha2: vfrom(Ca, dCb === u ? v : u, 1.09), Cb, Hb1: vfrom(Cb, t[0], 1.09), Hb2: vfrom(Cb, t[1], 1.09), Hb3: vfrom(Cb, t[2], 1.09) };
  if (He) o.He = He;
  return o;
}
/* the α-H of the bound ethoxy points at acetate A's carbonyl O */
const OeI = vfrom(I, dB, 2.05);
const dCaI = vnorm(ALK_DIR);
const CaI = vfrom(OeI, dCaI, 1.43);
const toOcA = vnorm(vsub(accA.OcA, CaI));
const F: Pos[] = [];
/* k0: DMP + EtOH approaching from the -x/+z side */
const dIn = vnorm(vadd(dB, [0, 0.15, 0.75]));
const dOut = vnorm(vadd(dB, [0, -0.2, -0.85]));
const Oe0 = vfrom(I, dIn, 4.4);
const dCa0 = vnorm([-0.4, 0.5, 0.75]);
F.push({ ...core, ...accA, ...accB, ...accC, ...ethoxy(Oe0, dCa0, toOcA, vfrom(Oe0, vnorm([0.2, -1, -0.2]), 0.97)) });
/* k1: TS1 substitution: EtOH O and acetate B both about 2.4 A from I */
const OeT = vfrom(I, vnorm(vlerp(dIn, dB, 0.55)), 2.45);
const accBT = shift(accB, vsub(vfrom(I, vnorm(vlerp(dB, dOut, 0.55)), 2.45), accB.OB));
const dCaT = vnorm(vlerp(dCa0, dCaI, 0.5));
F.push({ ...core, ...accA, ...accBT, ...accC, ...ethoxy(OeT, dCaT, toOcA, vfrom(OeT, vnorm([0.2, -1, -0.2]), 0.97)) });
/* k2: protonated alkoxyperiodinane + acetate; the O-H points at the acetate O */
const OB2 = vfrom(I, dOut, 3.75);
const accBI = shift(accB, vsub(OB2, accB.OB));
const dHe = vnorm(vsub(OB2, OeI));
F.push({ ...core, ...accA, ...accBI, ...accC, ...ethoxy(OeI, dCaI, toOcA, vfrom(OeI, dHe, 0.98)) });
/* k3: TS2 proton transfer to acetate */
F.push({ ...core, ...accA, ...accBI, ...accC, ...ethoxy(OeI, dCaI, toOcA, vlerp(OeI, OB2, 0.5)) });
/* k4: alkoxyperiodinane + AcOH (B) moving away */
const accB4 = shift(accBI, vmul(dOut, 0.8));
const HeB = vfrom(accB4.OB, vmul(dHe, -1), 0.98);
F.push({ ...core, ...accA, ...accB4, ...accC, ...ethoxy(OeI, dCaI, toOcA), He: HeB });
/* k5: TS3: H-alpha to acetate A's carbonyl O, I-OEt and I-OA breaking */
const OeT2 = vfrom(I, dB, 2.35);
const CaT2 = vfrom(OeT2, dCaI, 1.33);
const accAT = shift(accA, vmul(dA, 0.3));
F.push({ ...core, ...accAT, ...accB4, ...accC, ...ethoxy(OeT2, dCaI, vnorm(vsub(accAT.OcA, CaT2))), Hal: vlerp(CaT2, accAT.OcA, 0.5), He: HeB });
/* k6: acetaldehyde + AcOH (A) + iodinane I(III) */
const OeP = vfrom(I, dB, 3.3);
const accAP = shift(accA, vadd(vmul(dA, 1.2), [0, -0.6, 0]));
const eP = ethoxy(OeP, dCaI, vnorm(vsub(accAP.OcA, vfrom(OeP, dCaI, 1.43))));
eP.Hal = vfrom(accAP.OcA, bent(vnorm(vsub(accAP.CA, accAP.OcA)), vsub(accAP.OA, accAP.CA), 107), 0.98);
F.push({ ...core, ...accAP, ...accB4, ...accC, ...eP, He: HeB });

const accAtoms = (p: string) => [{ id: 'O' + p, el: 'O' }, { id: 'C' + p, el: 'C' }, { id: 'Oc' + p, el: 'O' }, { id: 'Cq' + p, el: 'C' }, ...[1, 2, 3].map((k) => ({ id: 'H' + p + k, el: 'H' }))];
const accBonds = (p: string) => [
  { a: 'I', b: 'O' + p, o: 1 }, { a: 'O' + p, b: 'C' + p, o: 1 }, { a: 'C' + p, b: 'Oc' + p, o: 2 }, { a: 'C' + p, b: 'Cq' + p, o: 1 },
  ...[1, 2, 3].map((k) => ({ a: 'Cq' + p, b: 'H' + p + k, o: 1 })),
];
const accLps = (p: string): LpDef[] => [
  { id: 'o' + p + '1', atom: 'O' + p, tet: ['I', 'C' + p], k: 0 }, { id: 'o' + p + '2', atom: 'O' + p, tet: ['I', 'C' + p], k: 1 },
  { id: 'oc' + p + '1', atom: 'Oc' + p, away: 'C' + p, ang: 60, az: 0, ref: 'O' + p }, { id: 'oc' + p + '2', atom: 'Oc' + p, away: 'C' + p, ang: 60, az: 180, ref: 'O' + p },
];
const rx: Reaction = {
  id: 'dess-martin',
  module: 'oxidation',
  netCharge: 0,
  equation: 'EtOH + Dess–Martin 高碘烷 → CH₃CHO + 2 AcOH + 乙酰氧基苯碘酰（I(III)）（乙醇代替 1-辛醇）',
  view: { target: [-0.8, 0.6, 0.4], dir: [0.15, 0.55, 1], dist: 21 },
  atoms: [
    { id: 'I', el: 'I' }, { id: 'Cip', el: 'C' }, { id: 'Car2', el: 'C' }, ...[2, 3, 4, 5].map((k) => ({ id: 'Cr' + k, el: 'C' })), ...[2, 3, 4, 5].map((k) => ({ id: 'Hr' + k, el: 'H' })),
    { id: 'Cco', el: 'C' }, { id: 'Oring', el: 'O' }, { id: 'Oexo', el: 'O' },
    ...accAtoms('A'), ...accAtoms('B'), ...accAtoms('C'),
    { id: 'Oe', el: 'O' }, { id: 'He', el: 'H' }, { id: 'Ca', el: 'C' }, { id: 'Hal', el: 'H' }, { id: 'Ha2', el: 'H' }, { id: 'Cb', el: 'C' }, { id: 'Hb1', el: 'H' }, { id: 'Hb2', el: 'H' }, { id: 'Hb3', el: 'H' },
  ],
  bonds: [
    { a: 'I', b: 'Cip', o: 1 }, { a: 'I', b: 'Oring', o: 1 }, { a: 'Cip', b: 'Car2', o: 2, ref: '@ar' }, { a: 'Car2', b: 'Cr2', o: 1, ref: '@ar' }, { a: 'Cr2', b: 'Cr3', o: 2, ref: '@ar' },
    { a: 'Cr3', b: 'Cr4', o: 1, ref: '@ar' }, { a: 'Cr4', b: 'Cr5', o: 2, ref: '@ar' }, { a: 'Cr5', b: 'Cip', o: 1, ref: '@ar' },
    ...[2, 3, 4, 5].map((k) => ({ a: 'Cr' + k, b: 'Hr' + k, o: 1 })),
    { a: 'Car2', b: 'Cco', o: 1 }, { a: 'Cco', b: 'Oring', o: 1 }, { a: 'Cco', b: 'Oexo', o: 2 },
    ...accBonds('A'), ...accBonds('B'), ...accBonds('C'),
    { a: 'Oe', b: 'He', o: 1 }, { a: 'Oe', b: 'Ca', o: 1 }, { a: 'Ca', b: 'Hal', o: 1 }, { a: 'Ca', b: 'Ha2', o: 1 }, { a: 'Ca', b: 'Cb', o: 1 },
    { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, { a: 'Cb', b: 'Hb3', o: 1 },
    { a: 'I', b: 'Oe', o: 0 }, { a: 'OB', b: 'He', o: 0 }, { a: 'OcA', b: 'Hal', o: 0 },
  ],
  centers: { ar: ['Cip', 'Car2', 'Cr2', 'Cr3', 'Cr4', 'Cr5'] },
  lps: [
    { id: 'iL1', atom: 'I', away: 'Cip' }, { id: 'iL2', atom: 'I', toward: 'Oe', on: 0 },
    { id: 'or1', atom: 'Oring', tet: ['I', 'Cco'], k: 0 }, { id: 'or2', atom: 'Oring', tet: ['I', 'Cco'], k: 1 },
    { id: 'ox1', atom: 'Oexo', away: 'Cco', ang: 60, az: 0, ref: 'Oring' }, { id: 'ox2', atom: 'Oexo', away: 'Cco', ang: 60, az: 180, ref: 'Oring' },
    ...accLps('A'), ...accLps('B'), ...accLps('C'),
    { id: 'oe1', atom: 'Oe', tet: ['Ca', 'He'], k: 0 }, { id: 'oe2', atom: 'Oe', toward: 'I' }, { id: 'oeH', atom: 'Oe', toward: 'He', on: 0 },
    { id: 'oBN', atom: 'OB', toward: 'I', on: 0 }, { id: 'ocAN', atom: 'OcA', toward: 'CA', on: 0 },
  ],
  orbitals: [
    {
      id: 'elim',
      lobes: [{ between: ['Ca', 'Hal'], w: 0.45, ph: 1 }, { at: 'Oe', away: 'I', len: 0.65, w: 0.42, ph: 1 }, { at: 'I', away: 'Oe', len: 0.75, w: 0.5, ph: -1 }],
      nodes: [{ between: ['Oe', 'I'], f: 0.45, r: 0.55 }],
    },
  ],
  arrows: [
    { id: 'x1', from: { lp: 'oe2' }, to: { atom: 'I' } },
    { id: 'x2', from: { bond: ['I', 'OB'] }, to: { atom: 'OB' }, side: [0, -1, 0], bend: 0.4 },
    { id: 'p1', from: { lp: 'oBN' }, to: { atom: 'He' } },
    { id: 'p2', from: { bond: ['Oe', 'He'] }, to: { atom: 'Oe' }, side: [0, -1, 0], bend: 0.4 },
    { id: 'e1', from: { lp: 'ocA1' }, to: { atom: 'Hal' } },
    { id: 'e2', from: { bond: ['Ca', 'Hal'] }, to: { bond: ['Ca', 'Oe'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'e3', from: { bond: ['Oe', 'I'] }, to: { atom: 'I' }, side: [0, -1, 0], bend: 0.4 },
    { id: 'e4', from: { bond: ['I', 'OA'] }, to: { bond: ['CA', 'OA'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'e5', from: { bond: ['CA', 'OcA'] }, to: { atom: 'OcA' }, side: [0, 1, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: 'Dess–Martin 高碘烷 + 乙醇', pos: F[0], arrows: ['x1', 'x2'], ep: 0,
      text: 'DMP 是五价碘（I(V)）的高价化合物：芳基在顶点，四个 O 配体在底面，孤对电子与芳基相对。第一步配体交换：醇 O 进攻 I，一个乙酰氧基以乙酸根离去。',
    },
    {
      title: '过渡态 1（TS1‡，配体交换）', ts: true, pos: F[1], bonds: { 'I-Oe': 0.5, 'I-OB': 0.5 }, lp: { oe2: 0.5, oBN: 0.5 }, q: { Oe: 'δ+', OB: 'δ−' }, arrows: ['x1', 'x2'], ep: 0.12,
      text: '醇进入、乙酸根离去（交换的具体途径——先结合还是先离解——待核实）。',
    },
    {
      title: '质子化的烷氧基高碘烷 + AcO⁻', pos: F[2], bonds: { 'I-Oe': 1, 'I-OB': 0 }, lp: { oe2: 0, oBN: 1 }, lpSpec: { oB1: { away: 'CB', ang: 70.5, az: 0, ref: 'OcB' }, oB2: { away: 'CB', ang: 70.5, az: 120, ref: 'OcB' }, oBN: { away: 'CB', ang: 70.5, az: 240, ref: 'OcB' } }, q: { Oe: '+', OB: '−' }, arrows: ['p1', 'p2'], ep: 0.24,
      text: '离去的乙酸根夺回 O–H 质子。',
    },
    {
      title: '过渡态 2（TS2‡，质子转移）', ts: true, pos: F[3], bonds: { 'Oe-He': 0.5, 'OB-He': 0.5 }, lp: { oBN: 0.5, oeH: 0.5 }, lpSpec: { oB1: { away: 'CB', ang: 70.5, az: 0, ref: 'OcB' }, oB2: { away: 'CB', ang: 70.5, az: 120, ref: 'OcB' }, oBN: { away: 'CB', ang: 70.5, az: 240, ref: 'OcB' } }, q: { Oe: 'δ+', OB: 'δ−' }, arrows: ['p1', 'p2'], ep: 0.32,
      text: '快速质子转移，放出第一分子 AcOH。',
    },
    {
      title: '烷氧基高碘烷 + AcOH', pos: F[4], bonds: { 'Oe-He': 0, 'OB-He': 1 }, lp: { oBN: 0, oeH: 1 }, lpSpec: { oe1: { tet: ['Ca', 'I'], k: 0 }, oeH: { tet: ['Ca', 'I'], k: 1 }, oB1: { tet: ['CB', 'He'], k: 0 }, oB2: { tet: ['CB', 'He'], k: 1 } }, arrows: ['e1', 'e2', 'e3', 'e4', 'e5'], orbs: ['elim'], ep: 0.42,
      text: '相邻乙酸根的羰基 O 作碱，夺取与 O 相连碳上的 α-H；C–H 电子形成 C=O，I–O 键断裂，电子对回到 I 上：I(V) → I(III)。',
      orb: 'Ca–H σ 电子流向 C–O 形成 π 键，同时进入 I–O σ*：I–O 键很弱，I(V) 是强的电子受体，被还原为 I(III)。',
    },
    {
      title: '过渡态 3（TS3‡，消除，决速步）', ts: true, pos: F[5], bonds: { 'Ca-Hal': 0.5, 'OcA-Hal': 0.5, 'Ca-Oe': 1.5, 'I-Oe': 0.5, 'I-OA': 0.5, 'CA-OA': 1.5, 'CA-OcA': 1.5 }, lp: { ocA1: 0.5, iL2: 0.5, ocAN: 0.5 }, lpSpec: { oe1: { tet: ['Ca', 'I'], k: 0 }, oeH: { tet: ['Ca', 'I'], k: 1 }, oB1: { tet: ['CB', 'He'], k: 0 }, oB2: { tet: ['CB', 'He'], k: 1 } }, arrows: ['e1', 'e2', 'e3', 'e4', 'e5'], orbs: ['elim'], ep: 0.62,
      text: '经一个七元环过渡态，H 转移、C=O 形成、两根 I–O 键断裂同时进行。',
    },
    {
      title: '乙醛 + AcOH + 乙酰氧基苯碘酰（I(III)）', pos: F[6], bonds: { 'Ca-Hal': 0, 'OcA-Hal': 1, 'Ca-Oe': 2, 'I-Oe': 0, 'I-OA': 0, 'CA-OA': 2, 'CA-OcA': 1 }, lp: { ocA1: 0, iL2: 1, ocAN: 1 }, lpSpec: { iL1: { away: 'Cip', ang: 60, az: 90, ref: 'Oring' }, iL2: { away: 'Cip', ang: 60, az: 270, ref: 'Oring' }, oe1: { away: 'Ca', ang: 60, az: 0, ref: 'Cb' }, oeH: { away: 'Ca', ang: 60, az: 180, ref: 'Cb' }, ocAN: { tet: ['CA', 'Hal'], k: 1 }, oA1: { away: 'CA', ang: 60, az: 0, ref: 'CqA' }, oA2: { away: 'CA', ang: 60, az: 180, ref: 'CqA' }, ocA2: { tet: ['CA', 'Hal'], k: 0 }, oB1: { tet: ['CB', 'He'], k: 0 }, oB2: { tet: ['CB', 'He'], k: 1 } }, ep: 1,
      text: '得到醛（不会过度氧化成酸）、两分子乙酸和 I(III) 化合物。室温、中性、反应快，适合对酸碱敏感的底物。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: 'DMP + 醇' },
      { id: 'TS1', x: 0.12, E: 0.58, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.24, E: 0.5, type: 'I', label: '质子化中间体' },
      { id: 'TS2', x: 0.32, E: 0.53, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.42, E: 0.4, type: 'I', label: '烷氧基高碘烷' },
      { id: 'TS3', x: 0.62, E: 0.7, type: 'TS', label: 'TS3‡（决速）' },
      { id: 'P', x: 1, E: 0.08, type: 'P', label: '醛 + I(III)' },
    ],
  },
  factors: [
    {
      id: 'water', label: '少量水（Water）', def: 0,
      options: [
        { label: '无水（本例）', text: '标准条件。' },
        { label: '加入约 1 当量水', dE: { TS1: -0.08 }, text: '水先取代一个乙酸根，生成更活泼的物种，可加快反应（示意，待核实）。' },
      ],
    },
    {
      id: 'rel', label: '相关氧化（Related）', def: 0,
      options: [
        { label: 'Swern', text: '活化 DMSO，−78 °C。', jump: 'swern' },
        { label: 'PCC / Jones', text: 'Cr(VI) 氧化，同样经“酯 + 消除”两步。', jump: 'chromium-oxidation' },
      ],
    },
  ],
  caveats: ['高价碘的成键用普通单键表示（I 记为五价，带一对孤对电子）；分子几何为示意。乙醇代替 1-辛醇。'],
};
export default rx;
