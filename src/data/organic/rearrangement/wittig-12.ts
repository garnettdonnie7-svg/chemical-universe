import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill2, tet3, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
/* tunables */
const PAIR_UP = 2.9;
const E_SHIFT: Vec3 = [1.5, 0, 2.0];
const PH_SIDE = 1;
const ME_ROLL = 0;
const CM_SHIFT = 1.0;
/*
 * Benzyl methyl ether. O at the origin, methyl (Cm) straight up (+y), benzylic carbon Cb on the +x side.
 * The benzylic carbanion's p orbital points along n (toward the space above the O–Cb bond) where the methyl radical
 * recombines. The base (n-BuLi) is represented by an ethyl anion; Li⁺ is not drawn.
 */
const O: Vec3 = [0, 0, 0];
const dCb = tet3(vmul(Y, -1), X, 0)[0];
const Cb = vfrom(O, dCb, 1.42);
const back = vnorm(vsub(O, Cb));
const n = vnorm(vsub(vnorm([-0.57, 0.82, 0]), vmul(back, vdot(vnorm([-0.57, 0.82, 0]), back))));
const pl = vmul(vnorm(vcross(back, n)), PH_SIDE);
const sp2 = { I: bent(back, pl, 120), H: bent(back, vmul(pl, -1), 120) };
const dHb1 = vnorm(vadd(vmul(back, -1 / 3), vmul(n, -0.943)));
const [f1, f2] = fill2(Cb, O, vfrom(Cb, dHb1, 1));
const sp3R = vdot(f1, pl) > vdot(f2, pl) ? { I: f1, H: f2 } : { I: f2, H: f1 };
const dCmP = vnorm(vadd(vmul(back, -1 / 3), vmul(n, 0.943)));
const [g1, g2] = fill2(Cb, O, vfrom(Cb, dCmP, 1));
const sp3P = vdot(g1, pl) > vdot(g2, pl) ? { I: g1, H: g2 } : { I: g2, H: g1 };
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
/* ring plane perpendicular to n: its p orbitals parallel to the benzylic p orbital (conjugated) */
const benzylic = (s: { I: Vec3; H: Vec3 }): Pos => ({ Cb, Hb2: vfrom(Cb, s.H, 1.09), ...phenyl(vfrom(Cb, s.I, 1.48), s.I, vcross(s.I, n)) });
/* methyl: on O (reactant), free (radical pair, planar), on Cb (product) */
const methyl = (C: Vec3, axis: Vec3, planar = 0): Pos => {
  const t = tet3(axis, Z, ME_ROLL);
  const flat = (d: Vec3) => vnorm(vlerp(d, vsub(d, vmul(axis, vdot(d, axis))), planar));
  return { Cm: C, Hm1: vfrom(C, flat(t[0]), 1.09), Hm2: vfrom(C, flat(t[1]), 1.09), Hm3: vfrom(C, flat(t[2]), 1.09) };
};
const CmR = vfrom(O, Y, 1.42);
const CmM = vadd(vadd(vlerp(O, Cb, 0.5), vmul(vnorm(vadd(Y, n)), PAIR_UP)), vmul(pl, -CM_SHIFT));
const CmP = vfrom(Cb, dCmP, 1.53);
/* ethyl anion / ethane below Cb */
function ethyl(Ce: Vec3, toward: Vec3, Hpos?: Vec3): Pos {
  const u = vnorm(vsub(Ce, toward));
  const t = tet3(u, Z, 0);
  const Cx = vfrom(Ce, t[0], 1.53);
  const tx = tet3(t[0], Z, 60);
  const o: Pos = { Ce, Cx, He1: vfrom(Ce, t[1], 1.1), He2: vfrom(Ce, t[2], 1.1), Hx1: vfrom(Cx, tx[0], 1.09), Hx2: vfrom(Cx, tx[1], 1.09), Hx3: vfrom(Cx, tx[2], 1.09) };
  if (Hpos) o.Hb1 = Hpos;
  return o;
}
const HbR = vfrom(Cb, dHb1, 1.1);
const CeR = vfrom(Cb, dHb1, 3.3);
const CeT = vfrom(Cb, dHb1, 2.75);
const CeP = vadd(vfrom(Cb, dHb1, 3.3), E_SHIFT);
const HbP = vfrom(CeP, vnorm(vsub(Cb, CeP)), 1.1);
const F: Pos[] = [];
const mix = (a: { I: Vec3; H: Vec3 }, b: { I: Vec3; H: Vec3 }, t: number) => ({ I: vnorm(vlerp(a.I, b.I, t)), H: vnorm(vlerp(a.H, b.H, t)) });
F.push({ O, ...benzylic(sp3R), ...methyl(CmR, Y), ...ethyl(CeR, Cb, HbR) });
F.push({ O, ...benzylic(mix(sp3R, sp2, 0.5)), ...methyl(CmR, Y), ...ethyl(CeT, Cb, vfrom(Cb, dHb1, 1.45)) });
F.push({ O, ...benzylic(sp2), ...methyl(CmR, Y), ...ethyl(CeP, Cb, HbP) });
F.push({ O, ...benzylic(sp2), ...methyl(vfrom(O, Y, 2.05), Y, 0.5), ...ethyl(CeP, Cb, HbP) });
F.push({ O, ...benzylic(sp2), ...methyl(CmM, vnorm(vsub(CmM, Cb)), 1), ...ethyl(CeP, Cb, HbP) });
F.push({ O, ...benzylic(mix(sp2, sp3P, 0.4)), ...methyl(vfrom(Cb, dCmP, 2.25), dCmP, 0.5), ...ethyl(CeP, Cb, HbP) });
F.push({ O, ...benzylic(sp3P), ...methyl(CmP, dCmP), ...ethyl(CeP, Cb, HbP) });

const O3: Record<string, { away: string; ang: number; az: number; ref: string }> = {
  oa: { away: 'Cb', ang: 70.5, az: 0, ref: 'Cm' }, ob: { away: 'Cb', ang: 70.5, az: 120, ref: 'Cm' }, oN: { away: 'Cb', ang: 70.5, az: 240, ref: 'Cm' },
};
const rx: Reaction = {
  id: 'wittig-12',
  module: 'rearrangement',
  netCharge: -1,
  equation: 'PhCH₂–O–CH₃ + n-BuLi → PhCH(CH₃)–O⁻ Li⁺ → (H₃O⁺) PhCH(OH)CH₃（1-苯基乙醇）',
  view: { target: [0.9, 0.8, 0.3], dir: [0.3, 0.35, 1], dist: 19 },
  atoms: [
    { id: 'O', el: 'O' }, { id: 'Cb', el: 'C' }, { id: 'Hb1', el: 'H' }, { id: 'Hb2', el: 'H' },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ id: 'P' + k, el: 'C' })), ...[2, 3, 4, 5, 6].map((k) => ({ id: 'PH' + k, el: 'H' })),
    { id: 'Cm', el: 'C' }, { id: 'Hm1', el: 'H' }, { id: 'Hm2', el: 'H' }, { id: 'Hm3', el: 'H' },
    { id: 'Ce', el: 'C' }, { id: 'He1', el: 'H' }, { id: 'He2', el: 'H' }, { id: 'Cx', el: 'C' }, { id: 'Hx1', el: 'H' }, { id: 'Hx2', el: 'H' }, { id: 'Hx3', el: 'H' },
  ],
  bonds: [
    { a: 'O', b: 'Cb', o: 1 }, { a: 'O', b: 'Cm', o: 1 }, { a: 'Cb', b: 'Cm', o: 0 }, { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, { a: 'Cb', b: 'P1', o: 1 },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ a: 'P' + k, b: 'P' + ((k % 6) + 1), o: k % 2 ? 2 : 1, ref: '@P' })),
    ...[2, 3, 4, 5, 6].map((k) => ({ a: 'P' + k, b: 'PH' + k, o: 1 })),
    { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
    { a: 'Ce', b: 'Cx', o: 1 }, { a: 'Ce', b: 'He1', o: 1 }, { a: 'Ce', b: 'He2', o: 1 }, { a: 'Cx', b: 'Hx1', o: 1 }, { a: 'Cx', b: 'Hx2', o: 1 }, { a: 'Cx', b: 'Hx3', o: 1 },
    { a: 'Ce', b: 'Hb1', o: 0 },
  ],
  centers: { P: ['P1', 'P2', 'P3', 'P4', 'P5', 'P6'] },
  lps: [
    { id: 'oa', atom: 'O', tet: ['Cb', 'Cm'], k: 0 }, { id: 'ob', atom: 'O', tet: ['Cb', 'Cm'], k: 1 }, { id: 'oN', atom: 'O', toward: 'Cm', on: 0 },
    { id: 'ceL', atom: 'Ce', toward: 'Hb1' }, { id: 'cbL', atom: 'Cb', toward: 'Hb1', on: 0 }, { id: 'cbR', atom: 'Cb', toward: 'Cm', e: 1, on: 0 }, { id: 'cmR', atom: 'Cm', toward: 'Cb', e: 1, on: 0 },
  ],
  orbitals: [
    {
      id: 'homo',
      lobes: [{ between: ['O', 'Cm'], w: 0.5, ph: 1 }, { at: 'Cb', toward: 'Cm', len: 0.9, w: 0.55, ph: 1 }, { at: 'Cb', away: 'Cm', len: 0.9, w: 0.55, ph: -1 }],
    },
    {
      id: 'somo',
      lobes: [
        { at: 'Cb', toward: 'Cm', len: 0.95, w: 0.56, ph: 1 }, { at: 'Cb', away: 'Cm', len: 0.95, w: 0.56, ph: -1 },
        { at: 'Cm', toward: 'Cb', len: 0.95, w: 0.56, ph: 1 }, { at: 'Cm', away: 'Cb', len: 0.95, w: 0.56, ph: -1 },
      ],
    },
  ],
  arrows: [
    { id: 'd1', from: { lp: 'ceL' }, to: { atom: 'Hb1' } },
    { id: 'd2', from: { bond: ['Cb', 'Hb1'] }, to: { atom: 'Cb' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'h1', from: { bond: ['O', 'Cm'] }, to: { atom: 'Cm' }, side: [-1, 0, 0], bend: 0.45, half: true },
    { id: 'h2', from: { bond: ['O', 'Cm'] }, to: { atom: 'O' }, side: [1, 0, 0], bend: 0.45, half: true },
    { id: 'h3', from: { lp: 'cbL' }, to: { atom: 'O' }, side: [0, 0, 1], bend: 0.4, half: true },
    { id: 'r1', from: { lp: 'cmR' }, to: { bond: ['Cb', 'Cm'] }, side: [-1, 0, 0], bend: 0.4, half: true },
    { id: 'r2', from: { lp: 'cbR' }, to: { bond: ['Cb', 'Cm'] }, side: [1, 0, 0], bend: 0.4, half: true },
  ],
  keyframes: [
    {
      title: '苄基甲基醚 + 烷基锂（Reactants）', pos: F[0], q: { Ce: '−' }, arrows: ['d1', 'd2'], ep: 0,
      text: '强碱（n-BuLi，图中用乙基负离子代表，Li⁺ 未画）夺取苄位 H：该碳负离子同时受苯环共轭和 O 的诱导效应稳定。',
    },
    {
      title: '过渡态 1（TS1‡，去质子）', ts: true, pos: F[1], bonds: { 'Cb-Hb1': 0.5, 'Ce-Hb1': 0.5 }, lp: { ceL: 0.5, cbL: 0.5 }, q: { Ce: 'δ−', Cb: 'δ−' }, arrows: ['d1', 'd2'], ep: 0.1,
      text: '去质子，放出乙烷（实际为丁烷）。',
    },
    {
      title: '苄位碳负离子（α-烷氧基碳负离子）', pos: F[2], bonds: { 'Cb-Hb1': 0, 'Ce-Hb1': 1 }, lp: { ceL: 0, cbL: 1 }, lpSpec: { cbL: { toward: 'Cm' } }, q: { Cb: '−' }, arrows: ['h1', 'h2', 'h3'], orbs: ['homo'], ep: 0.22,
      text: 'O–CH₃ 键均裂：甲基带走一个电子，O 得到成键电子中的另一个，再加上碳负离子的一个电子，成为 O⁻；苄位碳留下一个单电子。得到“羰游基自由基负离子 + 甲基自由基”的自由基对。',
      orb: 'O–CH₃ 键断裂后得到的苄位自由基被苯环和 O⁻ 共同稳定（羰游基 ketyl 型），这是推动均裂的主要因素。',
    },
    {
      title: '过渡态 2（TS2‡，均裂，决速步）', ts: true, pos: F[3], bonds: { 'O-Cm': 0.5 }, lp: { cbL: 0.5, cbR: 0.5, oN: 0.5, cmR: 0.5 }, lpSpec: { cbL: { toward: 'Cm' } }, q: { Cb: 'δ−', O: 'δ−' }, arrows: ['h1', 'h2', 'h3'], orbs: ['homo'], ep: 0.42,
      text: 'C–O 键均裂。',
    },
    {
      title: '溶剂笼中的自由基对（Radical pair）', pos: F[4], bonds: { 'O-Cm': 0 }, lp: { cbL: 0, cbR: 1, oN: 1, cmR: 1 }, lpSpec: O3, q: { O: '−' }, radicals: ['Cb', 'Cm'], exceptions: { Cb: 'radical', Cm: 'radical' }, arrows: ['r1', 'r2'], orbs: ['somo'], ep: 0.62,
      text: '羰游基自由基负离子与甲基自由基在溶剂笼中迅速在碳上重新结合。',
      orb: '两个 SOMO 同相重叠，自旋配对形成新的 C–C σ 键。',
    },
    {
      title: '过渡态 3（TS3‡，自由基重新结合）', ts: true, pos: F[5], bonds: { 'Cb-Cm': 0.5 }, lp: { cbR: 0.5, cmR: 0.5 }, lpSpec: O3, q: { O: '−' }, arrows: ['r1', 'r2'], orbs: ['somo'], ep: 0.72,
      text: '笼内重新结合，能垒很低（示意）。',
    },
    {
      title: '烷氧负离子（Alkoxide）', pos: F[6], bonds: { 'Cb-Cm': 1 }, lp: { cbR: 0, cmR: 0 }, lpSpec: O3, q: { O: '−' }, ep: 1,
      text: '甲基从 O 迁移到 C，醚变成烷氧负离子（锂盐）。酸性后处理后得到 1-苯基乙醇。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.55, type: 'R', label: '醚 + 碱' },
      { id: 'TS1', x: 0.1, E: 0.63, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.22, E: 0.45, type: 'I', label: '碳负离子' },
      { id: 'TS2', x: 0.42, E: 0.88, type: 'TS', label: 'TS2‡（均裂，决速）' },
      { id: 'I2', x: 0.62, E: 0.72, type: 'I', label: '自由基对' },
      { id: 'TS3', x: 0.72, E: 0.75, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.08, type: 'P', label: '烷氧负离子' },
    ],
  },
  factors: [
    {
      id: 'mech', label: '机理（存在争议）', def: 0,
      options: [
        { label: '自由基对（本例）', text: '主流观点：均裂–笼内重新结合（与 Stevens 重排相同）。证据包括 CIDNP、迁移基团构型基本保持，以及迁移能力与自由基稳定性一致。' },
        { label: '协同 [1,2]-迁移', dE: { TS2: 0.1 }, text: '按 Woodward–Hoffmann 规则，构型保持的协同 [1,2]-σ 迁移属热禁阻，所以一般不认为是协同的（示意）。', jump: 'stevens' },
      ],
    },
    {
      id: 'grp', label: '迁移基团（Migrating group）', def: 0,
      options: [
        { label: '甲基（本例）', text: '甲基自由基最不稳定，迁移最慢，需要较强的条件（待核实）。' },
        { label: '叔烷基 / 苄基 / 烯丙基', dE: { TS2: -0.15, I2: -0.12 }, text: '迁移能力：叔烷基 > 仲烷基 > 伯烷基 > 甲基，苄基、烯丙基也很容易迁移——与自由基稳定性顺序一致（示意）。' },
      ],
    },
    {
      id: 'rel', label: '相关反应（Related）', def: 0,
      options: [
        { label: '[1,2]-Wittig（本例）', text: '自由基对机理。' },
        { label: '[2,3]-Wittig 重排', text: '烯丙基醚的碳负离子在低温下发生协同的 [2,3]-σ 迁移（周环反应，热允许），与 [1,2]-迁移竞争。', jump: 'wittig-23' },
      ],
    },
  ],
  caveats: ['n-BuLi 用乙基负离子代表，Li⁺ 未画出；酸性后处理没有画出。', '与 Wittig 烯烃合成（维蒂希反应）是不同的反应。'],
};
export default rx;
