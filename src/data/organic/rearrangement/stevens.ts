import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill2, tet3, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
/* tunables */
const PAIR_UP = 3.0;
const W_SHIFT: Vec3 = [2.0, 0, 2.5];
const N_ROLL = 0;
const CK_SIDE = 1;
const OK_SIDE = 1;
const OKP_B = 0;
const OKP_P = 1;
const TS3_F = 0.8;
/*
 * Acetonyl(benzyl)dimethylammonium (the phenacyl group of the catalog is replaced by acetonyl to save atoms).
 * N at the origin, benzyl CH2 (Cb) straight up (+y). Ca (the CH2 between N and C=O) on the +x side; its p orbital
 * (carbanion / radical) points along n, toward the space above the N–Ca bond, where the benzyl radical recombines.
 */
const N: Vec3 = [0, 0, 0];
const tN = tet3(vmul(Y, -1), X, N_ROLL);
const dCa = tN[0];
const dMe1 = tN[1];
const dMe2 = tN[2];
const Ca = vfrom(N, dCa, 1.5);
const back = vnorm(vsub(N, Ca));
const n = vnorm(vsub(vnorm([-0.57, 0.82, 0]), vmul(back, vdot(vnorm([-0.57, 0.82, 0]), back))));
const pl = vmul(vnorm(vcross(back, n)), CK_SIDE); /* in-plane perpendicular (≈ ±z), the side that carries the acetyl */
/* Ca substituents for the three hybridisations */
const caSp2 = { Ck: bent(back, pl, 120), Ha2: bent(back, vmul(pl, -1), 120) };
const dHa1 = vnorm(vadd(vmul(back, -1 / 3), vmul(n, -0.943)));
const [f1, f2] = fill2(Ca, N, vfrom(Ca, dHa1, 1));
const caR = vdot(f1, pl) > vdot(f2, pl) ? { Ck: f1, Ha2: f2 } : { Ck: f2, Ha2: f1 };
const dCbP = vnorm(vadd(vmul(back, -1 / 3), vmul(n, 0.943)));
const [g1, g2] = fill2(Ca, N, vfrom(Ca, dCbP, 1));
const caP = vdot(g1, pl) > vdot(g2, pl) ? { Ck: g1, Ha2: g2 } : { Ck: g2, Ha2: g1 };
const OK_P = vnorm(vadd(vmul(back, OK_SIDE * OKP_B), vmul(pl, OKP_P)));
/* acetyl on Ca: Ck, Ok, CH3 (Cq); planar, Ok anti to N */
function acetyl(dCk: Vec3, okPerp: Vec3 = vmul(back, OK_SIDE)): Pos {
  const Ck = vfrom(Ca, dCk, 1.51);
  const b = vnorm(vsub(Ca, Ck));
  const Ok = vfrom(Ck, bent(b, okPerp, 121), 1.22);
  const dq = vnorm(vsub(vmul(vnorm(vsub(Ck, Ok)), 1), vmul(b, 1)));
  const dCq = vnorm(vadd(vmul(vnorm(vsub(Ok, Ck)), -1), vmul(b, -1)));
  void dq;
  const Cq = vfrom(Ck, dCq, 1.5);
  const t = tet3(dCq, Z, 30);
  return { Ck, Ok, Cq, Hq1: vfrom(Cq, t[0], 1.09), Hq2: vfrom(Cq, t[1], 1.09), Hq3: vfrom(Cq, t[2], 1.09) };
}
function methyl(C: Vec3, d: Vec3, p: string): Pos {
  const t = tet3(d, Y, 0);
  return { [p]: C, [p + 'a']: vfrom(C, t[0], 1.09), [p + 'b']: vfrom(C, t[1], 1.09), [p + 'c']: vfrom(C, t[2], 1.09) };
}
const MEs: Pos = { ...methyl(vfrom(N, dMe1, 1.5), dMe1, 'M1'), ...methyl(vfrom(N, dMe2, 1.5), dMe2, 'M2') };
function phenyl(ipso: Vec3, d: Vec3, hint: Vec3): Pos {
  const v = vnorm(vsub(hint, vmul(d, vdot(hint, d))));
  const Cr = vfrom(ipso, d, 1.39);
  const o: Pos = {};
  for (let k = 0; k < 6; k++) {
    const th = k * 60 * D2R;
    const r = vnorm(vadd(vmul(d, -Math.cos(th)), vmul(v, Math.sin(th))));
    o['P' + (k + 1)] = vfrom(Cr, r, 1.39);
    if (k) o['PH' + (k + 1)] = vfrom(Cr, r, 2.47);
  }
  return o;
}
/* benzyl: Cb with ipso direction dI; H directions given explicitly */
const benzyl = (Cb: Vec3, dI: Vec3, h1: Vec3, h2: Vec3, hint: Vec3 = Z): Pos => ({ Cb, Hb1: vfrom(Cb, h1, 1.09), Hb2: vfrom(Cb, h2, 1.09), ...phenyl(vfrom(Cb, dI, 1.5), dI, hint) });
/* reactant: Cb on N */
const CbR = vfrom(N, Y, 1.52);
const tb = tet3(Y, Z, 0);
const iI = tb.reduce((a, b) => (a[0] < b[0] ? a : b)); /* ipso toward −x, away from Ca */
const hR = tb.filter((d) => d !== iI);
/* product: Cb on Ca */
const CbP = vfrom(Ca, dCbP, 1.54);
const tp = tet3(dCbP, Z, 0);
const iP = tp.reduce((a, b) => (vdot(a, iI) > vdot(b, iI) ? a : b));
const hP = tp.filter((d) => d !== iP);
/* radical pair: Cb planar, its p orbital pointing at Ca */
const CbM = vadd(vlerp(N, Ca, 0.5), vmul(vnorm(vadd(Y, n)), PAIR_UP));
const iM = vnorm(vlerp(iI, iP, 0.5));
const pM = vnorm(vsub(Ca, CbM));
const qM = vnorm(vcross(iM, pM));
/* benzyl radical: ring plane perpendicular to its p orbital (pM), i.e. conjugated; hint sign chosen closest to Z */
const HINT_M = vdot(qM, Z) >= 0 ? qM : vmul(qM, -1);
const hM = [vnorm(vadd(vmul(iM, -0.5), vmul(qM, 0.866))), vnorm(vadd(vmul(iM, -0.5), vmul(qM, -0.866)))];
const orderH = (a: Vec3[], ref: Vec3[]) => (vdot(a[0], ref[0]) + vdot(a[1], ref[1]) >= vdot(a[1], ref[0]) + vdot(a[0], ref[1]) ? a : [a[1], a[0]]);
const hMo = orderH(hM, hR);
const hPo = orderH(hP, hMo);
/* hydroxide below Ca, then water */
const water = (O: Vec3, toward: Vec3, Hpos?: Vec3): Pos => {
  const t = tet3(vnorm(vsub(O, toward)), Z, 0);
  const o: Pos = { Ow: O, Hw: vfrom(O, t[0], 0.97) };
  if (Hpos) o.Ha1 = Hpos;
  return o;
};
const base = (ca: { Ck: Vec3; Ha2: Vec3 }, okPerp?: Vec3): Pos => ({ N, Ca, ...MEs, ...acetyl(ca.Ck, okPerp), Ha2: vfrom(Ca, ca.Ha2, 1.09) });
const F: Pos[] = [];
const Ha1R = vfrom(Ca, dHa1, 1.09);
F.push({ ...base(caR), ...benzyl(CbR, iI, hR[0], hR[1]), ...water(vfrom(Ca, dHa1, 2.85), Ca, Ha1R) });
F.push({ ...base({ Ck: vnorm(vlerp(caR.Ck, caSp2.Ck, 0.5)), Ha2: vnorm(vlerp(caR.Ha2, caSp2.Ha2, 0.5)) }), ...benzyl(CbR, iI, hR[0], hR[1]), ...water(vfrom(Ca, dHa1, 2.55), Ca, vfrom(Ca, dHa1, 1.35)) });
const OwP = vadd(vfrom(Ca, dHa1, 3.0), W_SHIFT);
const HaW = vfrom(OwP, vnorm(vsub(Ca, OwP)), 0.97);
F.push({ ...base(caSp2), ...benzyl(CbR, iI, hR[0], hR[1]), ...water(OwP, Ca, HaW) });
/* TS2 homolysis: N–Cb stretched, Cb flattening */
const CbT = vfrom(N, Y, 2.15);
F.push({ ...base(caSp2), ...benzyl(CbT, vnorm(vlerp(iI, iM, 0.5)), vnorm(vlerp(hR[0], hMo[0], 0.5)), vnorm(vlerp(hR[1], hMo[1], 0.5)), vnorm(vlerp(Z, HINT_M, 0.5))), ...water(OwP, Ca, HaW) });
/* radical pair (solvent cage) */
F.push({ ...base(caSp2), ...benzyl(CbM, iM, hMo[0], hMo[1], HINT_M), ...water(OwP, Ca, HaW) });
/* TS3 recombination */
const CbT3 = vfrom(Ca, dCbP, 2.3);
F.push({ ...base({ Ck: vnorm(vlerp(caSp2.Ck, caP.Ck, 0.4)), Ha2: vnorm(vlerp(caSp2.Ha2, caP.Ha2, 0.4)) }, vnorm(vlerp(vmul(back, OK_SIDE), OK_P, TS3_F))), ...benzyl(CbT3, vnorm(vlerp(iM, iP, 0.5)), vnorm(vlerp(hMo[0], hPo[0], 0.5)), vnorm(vlerp(hMo[1], hPo[1], 0.5)), vnorm(vlerp(HINT_M, Z, 0.5))), ...water(OwP, Ca, HaW) });
F.push({ ...base(caP, OK_P), ...benzyl(CbP, iP, hPo[0], hPo[1]), ...water(OwP, Ca, HaW) });

const meAt = (p: string) => [{ id: p, el: 'C' }, ...['a', 'b', 'c'].map((s) => ({ id: p + s, el: 'H' }))];
const meB = (p: string) => [{ a: 'N', b: p, o: 1 }, ...['a', 'b', 'c'].map((s) => ({ a: p, b: p + s, o: 1 }))];
const rx: Reaction = {
  id: 'stevens',
  module: 'rearrangement',
  netCharge: 0,
  equation: 'CH₃COCH₂–N⁺(CH₃)₂–CH₂Ph + HO⁻ → CH₃CO–CH(CH₂Ph)–N(CH₃)₂ + H₂O（目录中的苯甲酰甲基用丙酮基代替）',
  view: { target: [0.6, 1.2, 0], dir: [0.3, 0.35, 1], dist: 21 },
  atoms: [
    { id: 'N', el: 'N' }, { id: 'Ca', el: 'C' }, { id: 'Ha1', el: 'H' }, { id: 'Ha2', el: 'H' }, ...meAt('M1'), ...meAt('M2'),
    { id: 'Ck', el: 'C' }, { id: 'Ok', el: 'O' }, { id: 'Cq', el: 'C' }, { id: 'Hq1', el: 'H' }, { id: 'Hq2', el: 'H' }, { id: 'Hq3', el: 'H' },
    { id: 'Cb', el: 'C' }, { id: 'Hb1', el: 'H' }, { id: 'Hb2', el: 'H' },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ id: 'P' + k, el: 'C' })), ...[2, 3, 4, 5, 6].map((k) => ({ id: 'PH' + k, el: 'H' })),
    { id: 'Ow', el: 'O' }, { id: 'Hw', el: 'H' },
  ],
  bonds: [
    { a: 'N', b: 'Ca', o: 1 }, ...meB('M1'), ...meB('M2'), { a: 'N', b: 'Cb', o: 1 }, { a: 'Ca', b: 'Cb', o: 0 },
    { a: 'Ca', b: 'Ha1', o: 1 }, { a: 'Ca', b: 'Ha2', o: 1 }, { a: 'Ca', b: 'Ck', o: 1 }, { a: 'Ck', b: 'Ok', o: 2 }, { a: 'Ck', b: 'Cq', o: 1 },
    { a: 'Cq', b: 'Hq1', o: 1 }, { a: 'Cq', b: 'Hq2', o: 1 }, { a: 'Cq', b: 'Hq3', o: 1 },
    { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, { a: 'Cb', b: 'P1', o: 1 },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ a: 'P' + k, b: 'P' + ((k % 6) + 1), o: k % 2 ? 2 : 1, ref: '@P' })),
    ...[2, 3, 4, 5, 6].map((k) => ({ a: 'P' + k, b: 'PH' + k, o: 1 })),
    { a: 'Ow', b: 'Hw', o: 1 }, { a: 'Ow', b: 'Ha1', o: 0 },
  ],
  centers: { P: ['P1', 'P2', 'P3', 'P4', 'P5', 'P6'] },
  lps: [
    { id: 'ok1', atom: 'Ok', away: 'Ck', ang: 60, az: 0, ref: 'Ca' }, { id: 'ok2', atom: 'Ok', away: 'Ck', ang: 60, az: 180, ref: 'Ca' },
    { id: 'owH', atom: 'Ow', toward: 'Ha1' }, { id: 'ow1', atom: 'Ow', away: 'Hw', ang: 70.5, az: 120, ref: 'Ha1' }, { id: 'ow2', atom: 'Ow', away: 'Hw', ang: 70.5, az: 240, ref: 'Ha1' },
    { id: 'caL', atom: 'Ca', toward: 'Ha1', on: 0 }, { id: 'caR', atom: 'Ca', toward: 'Cb', e: 1, on: 0 },
    { id: 'nL', atom: 'N', toward: 'Cb', on: 0 }, { id: 'cbR', atom: 'Cb', toward: 'Ca', e: 1, on: 0 },
  ],
  orbitals: [
    {
      id: 'homo',
      lobes: [{ between: ['N', 'Cb'], w: 0.5, ph: 1 }, { at: 'Ca', toward: 'Cb', len: 0.9, w: 0.55, ph: 1 }, { at: 'Ca', away: 'Cb', len: 0.9, w: 0.55, ph: -1 }],
    },
    {
      id: 'somo',
      lobes: [
        { at: 'Ca', toward: 'Cb', len: 0.95, w: 0.56, ph: 1 }, { at: 'Ca', away: 'Cb', len: 0.95, w: 0.56, ph: -1 },
        { at: 'Cb', toward: 'Ca', len: 0.95, w: 0.56, ph: 1 }, { at: 'Cb', away: 'Ca', len: 0.95, w: 0.56, ph: -1 },
      ],
    },
  ],
  arrows: [
    { id: 'd1', from: { lp: 'owH' }, to: { atom: 'Ha1' } },
    { id: 'd2', from: { bond: ['Ca', 'Ha1'] }, to: { atom: 'Ca' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'h1', from: { bond: ['N', 'Cb'] }, to: { atom: 'Cb' }, side: [-1, 0, 0], bend: 0.45, half: true },
    { id: 'h2', from: { bond: ['N', 'Cb'] }, to: { atom: 'N' }, side: [1, 0, 0], bend: 0.45, half: true },
    { id: 'h3', from: { lp: 'caL' }, to: { atom: 'N' }, side: [0, 0, 1], bend: 0.4, half: true },
    { id: 'r1', from: { lp: 'cbR' }, to: { bond: ['Ca', 'Cb'] }, side: [-1, 0, 0], bend: 0.4, half: true },
    { id: 'r2', from: { lp: 'caR' }, to: { bond: ['Ca', 'Cb'] }, side: [1, 0, 0], bend: 0.4, half: true },
  ],
  keyframes: [
    {
      title: '季铵盐 + HO⁻（Reactants）', pos: F[0], q: { N: '+', Ow: '−' }, arrows: ['d1', 'd2'], ep: 0,
      text: '与 N⁺ 和 C=O 都相连的 CH₂ 酸性较强（两者共同稳定碳负离子），碱夺取其上的 H，生成铵叶立德。',
    },
    {
      title: '过渡态 1（TS1‡，去质子）', ts: true, pos: F[1], bonds: { 'Ca-Ha1': 0.5, 'Ow-Ha1': 0.5 }, lp: { owH: 0.5, caL: 0.5 }, q: { N: '+', Ow: 'δ−', Ca: 'δ−' }, arrows: ['d1', 'd2'], ep: 0.1,
      text: '去质子。',
    },
    {
      title: '铵叶立德（Ammonium ylide）', pos: F[2], bonds: { 'Ca-Ha1': 0, 'Ow-Ha1': 1 }, lp: { owH: 0, caL: 1 }, lpSpec: { caL: { toward: 'Cb' } }, q: { N: '+', Ca: '−' }, arrows: ['h1', 'h2', 'h3'], orbs: ['homo'], ep: 0.22,
      text: '叶立德 C⁻–N⁺（负电荷还离域到 C=O 上）。N–CH₂Ph 键均裂：苄基带走一个电子，另一个电子与碳负离子的一个电子在 N 上配成孤对电子，得到自由基对（鱼钩箭头表示单电子转移）。',
      orb: 'N–CH₂Ph 键较弱，而且断裂后得到的两个自由基都被稳定：苄基自由基与苯环共轭，Ca 自由基同时受 C=O（吸电子）和 N（给电子）稳定（captodative 效应）。',
    },
    {
      title: '过渡态 2（TS2‡，均裂，决速步）', ts: true, pos: F[3], bonds: { 'N-Cb': 0.5 }, lp: { caL: 0.5, caR: 0.5, nL: 0.5, cbR: 0.5 }, lpSpec: { caL: { toward: 'Cb' } }, q: { N: 'δ+', Ca: 'δ−' }, arrows: ['h1', 'h2', 'h3'], orbs: ['homo'], ep: 0.42,
      text: 'C–N 键均裂。',
    },
    {
      title: '溶剂笼中的自由基对（Radical pair）', pos: F[4], bonds: { 'N-Cb': 0 }, lp: { caL: 0, caR: 1, nL: 1, cbR: 1 }, radicals: ['Ca', 'Cb'], exceptions: { Ca: 'radical', Cb: 'radical' }, arrows: ['r1', 'r2'], orbs: ['somo'], ep: 0.62,
      text: '两个自由基被溶剂分子包围（溶剂笼），来不及扩散分开就在 Ca 上重新结合。CIDNP 信号与少量交叉产物（如联苄）支持这一机理。',
      orb: '两个 SOMO（各有一个电子）同相重叠，自旋配对形成新的 C–C σ 键。',
    },
    {
      title: '过渡态 3（TS3‡，自由基重新结合）', ts: true, pos: F[5], bonds: { 'Ca-Cb': 0.5 }, lp: { caR: 0.5, cbR: 0.5 }, arrows: ['r1', 'r2'], orbs: ['somo'], ep: 0.72,
      text: '笼内重新结合，能垒很低（示意）。',
    },
    {
      title: '[1,2]-迁移产物（Product）', pos: F[6], bonds: { 'Ca-Cb': 1 }, lp: { caR: 0, cbR: 0 }, lpSpec: { nL: { opp: ['Ca', 'M1', 'M2'] } }, ep: 1,
      text: '苄基从 N 迁移到相邻的碳上，季铵盐变成叔胺（α-氨基酮）。迁移碳的构型基本保持：笼内结合比自由基翻转快。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: '季铵盐 + HO⁻' },
      { id: 'TS1', x: 0.1, E: 0.55, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.22, E: 0.48, type: 'I', label: '叶立德' },
      { id: 'TS2', x: 0.42, E: 0.86, type: 'TS', label: 'TS2‡（均裂，决速）' },
      { id: 'I2', x: 0.62, E: 0.74, type: 'I', label: '自由基对' },
      { id: 'TS3', x: 0.72, E: 0.77, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '叔胺' },
    ],
  },
  factors: [
    {
      id: 'mech', label: '机理（存在争议）', def: 0,
      options: [
        { label: '自由基对（本例）', text: '主流观点：均裂–笼内重新结合。证据：CIDNP、少量笼外偶联产物、迁移基团构型基本保持。' },
        { label: '协同 [1,2]-迁移', dE: { TS2: 0.1 }, text: '协同的 [1,2]-σ 迁移若迁移碳构型保持，按 Woodward–Hoffmann 规则属热禁阻，所以一般不认为是协同的（示意）；部分体系中也提出过离子对机理。' },
      ],
    },
    {
      id: 'grp', label: '迁移基团（Migrating group）', def: 0,
      options: [
        { label: '苄基（本例）', text: '形成稳定的苄基自由基，容易迁移。' },
        { label: '烯丙基', dE: { TS2: -0.05 }, text: '烯丙基也易迁移，但常与协同的 [2,3]-σ 迁移（[2,3]-Stevens / Sommelet–Hauser 型）竞争（示意）。' },
        { label: '甲基', dE: { TS2: 0.2 }, text: '甲基自由基不稳定，几乎不迁移（示意）。' },
      ],
    },
    {
      id: 'rel', label: '相关反应（Related）', def: 0,
      options: [
        { label: 'Stevens（本例）', text: 'N 叶立德的 [1,2]-迁移。' },
        { label: '[1,2]-Wittig 重排', text: '醚的碳负离子（氧代替氮）发生同类的自由基对 [1,2]-迁移。', jump: 'wittig-12' },
      ],
    },
  ],
  caveats: ['目录中的苯甲酰甲基（PhCOCH₂）用丙酮基（CH₃COCH₂）代替以减少原子数，机理相同。', '叶立德画成 C⁻–N⁺ 式；负电荷实际离域到羰基 O 上。'],
};
export default rx;
