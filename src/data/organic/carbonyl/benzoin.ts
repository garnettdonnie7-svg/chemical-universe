import type { AtomDef, BondDef, Keyframe, LpDef, LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, bent, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Benzoin condensation catalysed by cyanide (Lapworth mechanism): 2 PhCHO → PhCH(OH)COPh.
 * Frames: R, TS1 (CN⁻ adds to aldehyde A), I1 (alkoxide), TS2 / I2 (water protonates O⁻ → cyanohydrin + HO⁻),
 * TS3 / I3 (HO⁻ removes the C–H → α-cyano carbanion = acyl-anion equivalent, umpolung), TS4 / I4 (C–C bond to aldehyde B),
 * TS5 / I5 (O–H → O⁻ proton transfer, five-membered ring), TS6 (CN⁻ leaves), P (benzoin + CN⁻).
 * Ca sits at the origin. From I1 on, its substituents are an umbrella about +y (PhA azimuth 0°, Oa 120°, Cc 240°):
 * Ha leaves from −y (toward the water), aldehyde B approaches from +y.
 */
const Y: Vec3 = [0, 1, 0];
const [, EX, EZ] = basis(Y, [1, 0, 0]);
const um = (axis: Vec3, th: number, az: number): Vec3 => {
  const [, e1, e2] = basis(axis, [1, 0, 0]);
  return vnorm(vadd(vmul(axis, Math.cos(th * D2R)), vmul(vadd(vmul(e1, Math.cos(az * D2R)), vmul(e2, Math.sin(az * D2R))), Math.sin(th * D2R))));
};
const hor = (az: number): Vec3 => vnorm(vadd(vmul(EX, Math.cos(az * D2R)), vmul(EZ, Math.sin(az * D2R))));
const phenyl = (o: Pos, c1: string, at: string, pre: string, hpre: string, inPlane: Vec3) => {
  const u = vnorm(vsub(o[c1], o[at]));
  const v = vnorm(vsub(inPlane, vmul(u, vdot(inPlane, u))));
  const c = vfrom(o[c1], u, 1.39);
  for (let j = 1; j <= 6; j++) {
    const a = (j - 1) * 60 * D2R;
    o[pre + j] = vadd(c, vadd(vmul(u, -1.39 * Math.cos(a)), vmul(v, 1.39 * Math.sin(a))));
    if (j > 1) o[hpre + j] = vfrom(o[pre + j], vsub(o[pre + j], c), 1.08);
  }
};

/* per frame (13): R, TS1, I1, TS2a, I2a, TS2b, I2b, TS3, I3, TS4, I4, TS5, P
   angle of Ca's substituents (PhA, Oa, Cc) from +y; C–O / C–CN / Ca···Cb / Cb–O lengths; B's substituent angle from +y */
const TH = [0, 0, 70.5, 70.5, 70.5, 80, 90, 100, 109.5, 109.5, 109.5, 114, 120];
const OA = [1.22, 1.28, 1.38, 1.4, 1.43, 1.43, 1.42, 1.42, 1.43, 1.41, 1.38, 1.3, 1.22];
const CC = [3.2, 2.1, 1.48, 1.47, 1.47, 1.44, 1.4, 1.43, 1.48, 1.48, 1.5, 2.2, 3.4];
const CB = [3.8, 3.8, 3.6, 3.6, 3.5, 3.4, 3.2, 2.2, 1.56, 1.55, 1.55, 1.54, 1.53];
const OB = [1.22, 1.22, 1.22, 1.22, 1.22, 1.22, 1.22, 1.28, 1.38, 1.4, 1.42, 1.42, 1.43];
const THB = [97, 97, 97, 97, 97, 97, 97, 82, 70.5, 70.5, 70.5, 70.5, 70.5];

function build(): Pos[] {
  const memo: Record<string, Vec3> = {};
  const F: Pos[] = [];
  const dC1 = um(Y, 70.5, 240);
  for (let s = 0; s < 13; s++) {
    const p: Pos = { Ca: [0, 0, 0] };
    let dPh: Vec3, dOa: Vec3, dCc: Vec3;
    if (s <= 1) {
      /* aldehyde A flattens about the incoming CN⁻ direction */
      const th = s === 0 ? 90 : 80;
      const flat = (d: Vec3) => {
        const q = vnorm(vsub(d, vmul(dC1, vdot(d, dC1))));
        return vnorm(vadd(vmul(dC1, -Math.cos(th * D2R)), vmul(q, Math.sin(th * D2R))));
      };
      dPh = flat(um(Y, 70.5, 0));
      dOa = flat(um(Y, 70.5, 120));
      p.Ha = vfrom(p.Ca, flat(vmul(Y, -1)), 1.1);
      dCc = dC1;
    } else if (s <= 10) {
      dPh = um(Y, TH[s], 0);
      dOa = um(Y, TH[s], 120);
      dCc = um(Y, TH[s], 240);
    } else {
      /* CN⁻ leaves; Ca becomes the ketone carbon, planar with Cb (+y), Oa and PhA */
      const f = s === 11 ? 0.5 : 1;
      dPh = um(Y, TH[s], -30 * f);
      dOa = um(Y, TH[s], 120 + 30 * f);
      dCc = um(Y, 109.5, 240);
    }
    p.Cpa1 = vfrom(p.Ca, dPh, 1.49);
    p.Oa = vfrom(p.Ca, dOa, OA[s]);
    p.Cc = vfrom(p.Ca, dCc, CC[s]);
    p.Nc = vfrom(p.Cc, dCc, 1.16);
    if (s >= 2 && s <= 4) p.Ha = vfrom(p.Ca, vmul(Y, -1), 1.1);
    /* water: first H-bonded to Oa (protonates it), then below Ca (as HO⁻ it removes Ha), then a spectator */
    const dW = vnorm(vadd(hor(120), vmul(Y, -0.5)));
    const down = vmul(Y, -1);
    if (s <= 2) {
      p.Ow = vfrom(p.Oa, dW, 2.75);
      p.Hw1 = vfrom(p.Ow, vsub(p.Oa, p.Ow), 0.98);
    } else if (s === 3) {
      p.Ow = vfrom(p.Oa, dW, 2.5);
      p.Hw1 = vfrom(p.Oa, dW, 1.22);
    } else if (s === 4) {
      p.Ow = vfrom(p.Oa, dW, 2.7);
      p.Hw1 = vfrom(p.Oa, dW, 0.98);
    } else {
      p.Ow = s === 5 ? vfrom(p.Ca, down, 2.66) : s === 6 ? vfrom(p.Ca, down, 3.05) : vadd(vfrom(p.Ca, down, 3.4), vmul(hor(300), 0.8));
      p.Hw1 = s <= 8 ? vfrom(p.Oa, vsub(p.Ob ?? vfrom(p.Ca, Y, CB[s]), p.Oa), 0.98) : p.Oa;
    }
    if (s === 5) p.Ha = vfrom(p.Ca, down, 1.38);
    if (s === 6) p.Ha = vfrom(p.Ow, Y, 0.98);
    /* Hw2 stays on Ow, pointing away from the substrate */
    p.Hw2 = vfrom(p.Ow, s <= 4 ? vnorm(vadd(dW, [0, -0.6, 0])) : vnorm(vadd(hor(300), [0, -0.4, 0])), 0.97);
    if (s >= 7) p.Ha = vfrom(p.Ow, bent(vnorm(vsub(p.Hw2, p.Ow)), [0, 1, 0], 104.5), 0.98);
    /* aldehyde B above Ca */
    p.Cb = vfrom(p.Ca, Y, CB[s]);
    p.Ob = vfrom(p.Cb, um(Y, THB[s], 180), OB[s]);
    p.Hb = vfrom(p.Cb, um(Y, THB[s], 300), 1.1);
    p.Cpb1 = vfrom(p.Cb, um(Y, THB[s], 60), 1.49);
    /* Hw1 on Oa points at Ob (I2a–I3), moves to Ob (TS4) and stays there */
    if (s >= 4 && s <= 8) p.Hw1 = vfrom(p.Oa, vsub(p.Ob, p.Oa), 0.98);
    else if (s === 9) p.Hw1 = vlerp(p.Oa, p.Ob, 0.5);
    else if (s >= 10) p.Hw1 = vfrom(p.Ob, vsub(p.Oa, p.Ob), 0.98);
    phenyl(p, 'Cpa1', 'Ca', 'Cpa', 'Hpa', [0, 0, 1]);
    phenyl(p, 'Cpb1', 'Cb', 'Cpb', 'Hpb', [1, 0, 0]);
    F[s] = addH(p, [], {}, memo);
  }
  return F;
}

const F = build();
const PH = (pre: string, hpre: string): BondDef[] => [
  { a: pre + 1, b: pre + 2, o: 2, ref: '@' + pre }, { a: pre + 2, b: pre + 3, o: 1 }, { a: pre + 3, b: pre + 4, o: 2, ref: '@' + pre }, { a: pre + 4, b: pre + 5, o: 1 }, { a: pre + 5, b: pre + 6, o: 2, ref: '@' + pre }, { a: pre + 6, b: pre + 1, o: 1 },
  ...[2, 3, 4, 5, 6].map((j) => ({ a: pre + j, b: hpre + j, o: 1 })),
];
const atoms: AtomDef[] = [
  ...['Ca', 'Cb', 'Cc'].map((id) => ({ id, el: 'C' })), { id: 'Nc', el: 'N' }, ...['Oa', 'Ob', 'Ow'].map((id) => ({ id, el: 'O' })), ...['Ha', 'Hb', 'Hw1', 'Hw2'].map((id) => ({ id, el: 'H' })),
  ...[1, 2, 3, 4, 5, 6].flatMap((j) => [{ id: 'Cpa' + j, el: 'C' }, { id: 'Cpb' + j, el: 'C' }]),
  ...[2, 3, 4, 5, 6].flatMap((j) => [{ id: 'Hpa' + j, el: 'H' }, { id: 'Hpb' + j, el: 'H' }]),
];
const bonds: BondDef[] = [
  { a: 'Ca', b: 'Oa', o: 2 }, { a: 'Ca', b: 'Ha', o: 1 }, { a: 'Ca', b: 'Cpa1', o: 1 }, { a: 'Ca', b: 'Cc', o: 0 }, { a: 'Cc', b: 'Nc', o: 3 },
  { a: 'Cb', b: 'Ob', o: 2 }, { a: 'Cb', b: 'Hb', o: 1 }, { a: 'Cb', b: 'Cpb1', o: 1 }, { a: 'Ca', b: 'Cb', o: 0 },
  { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'Ow', b: 'Ha', o: 0 }, { a: 'Oa', b: 'Hw1', o: 0 }, { a: 'Ob', b: 'Hw1', o: 0 },
  ...PH('Cpa', 'Hpa'), ...PH('Cpb', 'Hpb'),
];
const lps: LpDef[] = [
  { id: 'a1', atom: 'Oa', away: 'Ca', ang: 60, az: 0, ref: 'Cpa1' }, { id: 'a2', atom: 'Oa', away: 'Ca', ang: 60, az: 180, ref: 'Cpa1' }, { id: 'a3', atom: 'Oa', toward: 'Hw1', on: 0 },
  { id: 'b1', atom: 'Ob', away: 'Cb', ang: 60, az: 0, ref: 'Hb' }, { id: 'b2', atom: 'Ob', away: 'Cb', ang: 60, az: 180, ref: 'Hb' }, { id: 'b3', atom: 'Ob', toward: 'Hw1', on: 0 },
  { id: 'cl', atom: 'Cc', toward: 'Ca' }, { id: 'nl', atom: 'Nc', away: 'Cc', ang: 0 },
  { id: 'ca', atom: 'Ca', toward: 'Cb', on: 0 },
  { id: 'w1', atom: 'Ow', tet: ['Hw1', 'Hw2'], k: 0 }, { id: 'w2', atom: 'Ow', tet: ['Hw1', 'Hw2'], k: 1 }, { id: 'w3', atom: 'Ow', toward: 'Hw1', on: 0 },
];
const B2 = (a: string, b: string) => [a, b] as [string, string];
const sp3 = (o: string, c: string, h: string): Record<string, LpMode> => ({ [o + '1']: { tet: [c, h], k: 0 }, [o + '2']: { tet: [c, h], k: 1 } });
const anion = (c: string, ref: string, ids: [string, string, string]): Record<string, LpMode> => Object.fromEntries(ids.map((id, i) => [id, { away: c, ang: 70.5, az: 120 * i, ref }]));
const keyframes: Keyframe[] = [
  {
    title: '2 PhCHO + CN⁻ + H₂O', pos: F[0], q: { Cc: '−' }, arrows: ['s1', 's2'], ep: 0,
    text: '苯甲醛的羰基碳是亲电的；要让它与另一分子醛的羰基碳成键，必须先把它变成亲核碳——“极性反转”（umpolung）。CN⁻ 是好的亲核试剂、能稳定相邻碳负离子、又是好的离去基团，正好胜任。',
  },
  { title: '过渡态 TS1‡（CN⁻ 加成）', ts: true, pos: F[1], bonds: { 'Ca-Cc': 0.5, 'Ca-Oa': 1.5 }, lp: { cl: 0.5, a3: 0.5 }, q: { Cc: 'δ−', Oa: 'δ−' }, arrows: ['s1', 's2'], ep: 1 / 12, text: 'CN⁻ 的碳孤对电子进攻羰基碳。' },
  {
    title: '氰醇负离子', pos: F[2], bonds: { 'Ca-Cc': 1, 'Ca-Oa': 1 }, lp: { cl: 0, a3: 1 }, lpSpec: anion('Ca', 'Ha', ['a1', 'a2', 'a3']), q: { Oa: '−' }, arrows: ['q1', 'q2'], ep: 2 / 12,
    text: '烷氧负离子从溶剂（水 / 醇）得到质子。',
  },
  { title: '过渡态 TS2‡（O-质子化）', ts: true, pos: F[3], bonds: { 'Oa-Hw1': 0.5, 'Ow-Hw1': 0.5 }, lp: { a3: 0.5, w3: 0.5 }, q: { Oa: 'δ−', Ow: 'δ−' }, arrows: ['q1', 'q2'], ep: 3 / 12, text: '快速的质子转移。' },
  {
    title: '氰醇 + HO⁻', pos: F[4], bonds: { 'Oa-Hw1': 1, 'Ow-Hw1': 0 }, lp: { a3: 0, w3: 1 }, lpSpec: { ...sp3('a', 'Ca', 'Hw1'), w1: { away: 'Hw2', ang: 70.5, az: 0, ref: 'Ha' }, w2: { away: 'Hw2', ang: 70.5, az: 120, ref: 'Ha' }, w3: { away: 'Hw2', ang: 70.5, az: 240, ref: 'Ha' } },
    q: { Ow: '−' }, arrows: ['r1', 'r2'], orbs: ['ch'], ep: 4 / 12,
    text: '原来醛的 C–H 现在连在带 CN 的苄位碳上，酸性大增（生成的碳负离子被 CN 和苯环共同稳定）。',
    orb: 'C–H 的 σ 轨道与 C≡N 的 π* 平行（定性示意），去质子后的碳负离子与氰基、苯环共轭。',
  },
  { title: '过渡态 TS3‡（C-去质子化）', ts: true, pos: F[5], bonds: { 'Ca-Ha': 0.5, 'Ow-Ha': 0.5 }, lp: { w1: 0.5, ca: 0.5 }, lpSpec: { w1: { toward: 'Ha' } }, q: { Ow: 'δ−', Ca: 'δ−' }, arrows: ['r1', 'r2'], orbs: ['ch'], ep: 5 / 12, text: 'HO⁻ 夺取 α-H。' },
  {
    title: 'α-氰基碳负离子（酰基负离子等价物）', pos: F[6], bonds: { 'Ca-Ha': 0, 'Ow-Ha': 1 }, lp: { w1: 0, ca: 1 }, lpSpec: { w2: { tet: ['Ha', 'Hw2'], k: 0 }, w3: { tet: ['Ha', 'Hw2'], k: 1 } }, q: { Ca: '−' }, arrows: ['c1', 'c2'], orbs: ['umpol'], ep: 6 / 12,
    text: '原来的羰基碳现在带负电、是亲核的：极性反转完成。',
    orb: '碳负离子的 p 轨道（定性示意）与另一分子醛的 C=O π* 同相重叠。',
  },
  { title: '过渡态 TS4‡（C–C 键形成）', ts: true, pos: F[7], bonds: { 'Ca-Cb': 0.5, 'Cb-Ob': 1.5 }, lp: { ca: 0.5, b3: 0.5 }, q: { Ca: 'δ−', Ob: 'δ−' }, arrows: ['c1', 'c2'], orbs: ['umpol'], ep: 7 / 12, text: '碳负离子进攻第二分子苯甲醛；一般认为这一步是决速步（待核实）。' },
  {
    title: '新的烷氧负离子', pos: F[8], bonds: { 'Ca-Cb': 1, 'Cb-Ob': 1 }, lp: { ca: 0, b3: 1 }, lpSpec: anion('Cb', 'Hb', ['b1', 'b2', 'b3']), q: { Ob: '−' }, arrows: ['t1', 't2'], ep: 8 / 12,
    text: '新生成的 O⁻ 与 A 上的 O–H 相邻。',
  },
  { title: '过渡态 TS5‡（O–H → O⁻ 质子转移）', ts: true, pos: F[9], bonds: { 'Oa-Hw1': 0.5, 'Ob-Hw1': 0.5 }, lp: { b3: 0.5, a3: 0.5 }, lpSpec: { a3: { toward: 'Hw1' } }, q: { Oa: 'δ−', Ob: 'δ−' }, arrows: ['t1', 't2'], ep: 9 / 12, text: '经五元环的分子内质子转移（也可经溶剂）。' },
  {
    title: '氰醇负离子（A 一侧）', pos: F[10], bonds: { 'Oa-Hw1': 0, 'Ob-Hw1': 1 }, lp: { b3: 0, a3: 1 }, lpSpec: { ...anion('Ca', 'Cb', ['a1', 'a2', 'a3']), ...sp3('b', 'Cb', 'Hw1') }, q: { Oa: '−' }, arrows: ['e1', 'e2'], ep: 10 / 12,
    text: 'O⁻ 的电子推动 CN⁻ 离开，重新形成 C=O。',
  },
  { title: '过渡态 TS6‡（CN⁻ 离去）', ts: true, pos: F[11], bonds: { 'Ca-Cc': 0.5, 'Ca-Oa': 1.5 }, lp: { a3: 0.5, cl: 0.5 }, q: { Oa: 'δ−', Cc: 'δ−' }, arrows: ['e1', 'e2'], ep: 11 / 12, text: 'CN⁻ 作为离去基团被释放，催化剂再生。' },
  {
    title: '安息香 + CN⁻ + H₂O', pos: F[12], bonds: { 'Ca-Cc': 0, 'Ca-Oa': 2 }, lp: { a3: 0, cl: 1 }, lpSpec: { a1: { away: 'Ca', ang: 60, az: 0, ref: 'Cb' }, a2: { away: 'Ca', ang: 60, az: 180, ref: 'Cb' } }, q: { Cc: '−' }, ep: 1,
    text: '得到 α-羟基酮（安息香，外消旋）。噻唑盐 / N-杂环卡宾（如维生素 B₁）通过 Breslow 中间体起同样的极性反转作用，可用于脂肪醛和不对称催化。',
  },
];
const rx: Reaction = {
  id: 'benzoin',
  module: 'carbonyl',
  equation: '2 PhCHO →（NaCN 催化，EtOH / H₂O）PhCH(OH)COPh（安息香；Na⁺ 未画出）',
  netCharge: -1,
  atoms, bonds, lps, keyframes,
  centers: { Cpa: ['Cpa1', 'Cpa2', 'Cpa3', 'Cpa4', 'Cpa5', 'Cpa6'], Cpb: ['Cpb1', 'Cpb2', 'Cpb3', 'Cpb4', 'Cpb5', 'Cpb6'] },
  view: { target: [0, 0.8, 0], dir: [0.3, 0.25, 0.92], dist: 20 },
  orbitals: [
    {
      id: 'ch',
      lobes: [
        { between: ['Ca', 'Ha'], w: 0.42, ph: 1 },
        { at: 'Cc', par: ['Ca', 'Ha'], len: 0.55, w: 0.38, ph: 1 }, { at: 'Cc', par: ['Ha', 'Ca'], len: 0.5, w: 0.36, ph: -1 },
        { at: 'Nc', par: ['Ca', 'Ha'], len: 0.5, w: 0.36, ph: -1 }, { at: 'Nc', par: ['Ha', 'Ca'], len: 0.5, w: 0.36, ph: 1 },
      ],
    },
    {
      id: 'umpol',
      lobes: [
        { at: 'Ca', toward: 'Cb', len: 0.95, w: 0.55, ph: 1 }, { at: 'Ca', away: 'Cb', len: 0.7, w: 0.46, ph: -1 },
        { at: 'Cb', toward: 'Ca', len: 0.85, w: 0.5, ph: 1 }, { at: 'Cb', away: 'Ca', len: 0.65, w: 0.44, ph: -1 },
        { at: 'Ob', par: ['Cb', 'Ca'], len: 0.5, w: 0.36, ph: -1 }, { at: 'Ob', par: ['Ca', 'Cb'], len: 0.5, w: 0.36, ph: 1 },
      ],
      nodes: [{ between: ['Cb', 'Ob'], f: 0.45, r: 0.42 }],
    },
  ],
  arrows: [
    { id: 's1', from: { lp: 'cl' }, to: { bond: B2('Ca', 'Cc') } },
    { id: 's2', from: { bond: B2('Ca', 'Oa') }, to: { atom: 'Oa' }, bend: 0.45 },
    { id: 'q1', from: { lp: 'a3' }, to: { atom: 'Hw1' } },
    { id: 'q2', from: { bond: B2('Ow', 'Hw1') }, to: { atom: 'Ow' }, bend: 0.45 },
    { id: 'r1', from: { lp: 'w1' }, to: { atom: 'Ha' } },
    { id: 'r2', from: { bond: B2('Ca', 'Ha') }, to: { atom: 'Ca' }, bend: 0.45 },
    { id: 'c1', from: { lp: 'ca' }, to: { bond: B2('Ca', 'Cb') } },
    { id: 'c2', from: { bond: B2('Cb', 'Ob') }, to: { atom: 'Ob' }, bend: 0.45 },
    { id: 't1', from: { lp: 'b3' }, to: { atom: 'Hw1' } },
    { id: 't2', from: { bond: B2('Oa', 'Hw1') }, to: { atom: 'Oa' }, bend: 0.45 },
    { id: 'e1', from: { lp: 'a3' }, to: { bond: B2('Ca', 'Oa') } },
    { id: 'e2', from: { bond: B2('Ca', 'Cc') }, to: { atom: 'Cc' }, bend: 0.45 },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '2 PhCHO + CN⁻' },
      { id: 'TS1', x: 1 / 12, E: 0.6, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 2 / 12, E: 0.46, type: 'I', label: '氰醇负离子' },
      { id: 'TS2', x: 3 / 12, E: 0.5, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 4 / 12, E: 0.44, type: 'I', label: '氰醇 + HO⁻' },
      { id: 'TS3', x: 5 / 12, E: 0.64, type: 'TS', label: 'TS3‡' },
      { id: 'I3', x: 6 / 12, E: 0.58, type: 'I', label: '碳负离子' },
      { id: 'TS4', x: 7 / 12, E: 0.78, type: 'TS', label: 'TS4‡（C–C）' },
      { id: 'I4', x: 8 / 12, E: 0.44, type: 'I', label: '烷氧负离子' },
      { id: 'TS5', x: 9 / 12, E: 0.5, type: 'TS', label: 'TS5‡' },
      { id: 'I5', x: 10 / 12, E: 0.42, type: 'I', label: '氰醇负离子' },
      { id: 'TS6', x: 11 / 12, E: 0.56, type: 'TS', label: 'TS6‡' },
      { id: 'P', x: 1, E: 0.34, type: 'P', label: '安息香 + CN⁻' },
    ],
  },
  caveats: ['只画一个水分子作质子转移（先质子化 O⁻，再以 HO⁻ 夺取 C–H）；Na⁺ 与醇溶剂未画出。', '各步能量高低为定性示意；决速步待核实。'],
  factors: [
    {
      id: 'cat', label: '催化剂（Catalyst）', def: 0,
      options: [
        { label: 'CN⁻（本例）', text: '只适用于芳醛（碳负离子需要苯环额外稳定）。' },
        { label: '噻唑盐 / N-杂环卡宾（NHC）', dE: { TS4: -0.04 }, text: '卡宾加到醛上形成 Breslow 中间体（烯胺醇），起同样的极性反转作用；可用于脂肪醛，手性 NHC 可给出对映选择性。' },
      ],
    },
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '苯甲醛（本例）', text: '芳醛自身缩合得到对称的安息香。' },
        { label: '有 α-H 的脂肪醛', dE: { TS3: 0.1 }, text: 'CN⁻ 条件下脂肪醛的碳负离子不够稳定，且易发生羟醛反应；需改用 NHC 催化。', jump: 'aldol' },
      ],
    },
    {
      id: 'rel', label: '相关反应', def: 0,
      options: [
        { label: '安息香缩合', text: '酰基负离子等价物 + 醛 → α-羟基酮。' },
        { label: 'Stetter 反应', text: '同样的酰基负离子等价物对 Michael 受体做共轭加成，得到 1,4-二羰基化合物。' },
      ],
    },
  ],
};
export default rx;
