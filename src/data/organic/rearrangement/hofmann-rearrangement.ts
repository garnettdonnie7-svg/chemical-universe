import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const Z: Vec3 = [0, 0, 1];
/* tunables */
const BRIDGE = 1.62;
const W_ROLL = 0;
/*
 * N-Bromobenzamide in the xy plane: carbonyl C at the origin, O at 120°, N at 0°, phenyl (ipso) at 240°.
 * On N: Br at 60° (anti-periplanar to the C–Ph bond, syn to O), H at −60°.
 * The phenyl ring stands perpendicular to the amide plane (plane spanned by its axis and z).
 */
const dir = (deg: number): Vec3 => [Math.cos(deg * D2R), Math.sin(deg * D2R), 0];
function phenyl(ipso: Vec3, d: Vec3): Pos {
  const v = vnorm(vsub(Z, vmul(d, vdot(Z, d))));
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
const N: Vec3 = [1.38, 0, 0];
const C0: Vec3 = [0, 0, 0];
/* reactant / amidate */
const base = (C: Vec3, O: Vec3, ipso: Vec3, dPh: Vec3): Pos => ({ C, O, N, ...phenyl(ipso, dPh) });
const R = base(C0, vfrom(C0, dir(120), 1.23), vfrom(C0, dir(240), 1.49), dir(240));
const HN0 = vfrom(N, dir(-60), 1.01);
const Br0 = vfrom(N, dir(60), 1.9);
/* product isocyanate: Ph–N at 240°, N=C=O along 100° */
const CP = vfrom(N, dir(100), 1.21);
const P = base(CP, vfrom(CP, dir(100), 1.17), vfrom(N, dir(240), 1.42), dir(240));
/* TS: ipso bridges C and N on the −y side */
const CT = vlerp(C0, CP, 0.5);
const uT = vnorm(vsub(N, CT));
const nT: Vec3 = vnorm([uT[1], -uT[0], 0]);
const ipsoT = vfrom(vlerp(CT, N, 0.5), nT, BRIDGE);
const T = base(CT, vfrom(CT, vnorm(vlerp(dir(120), dir(100), 0.5)), 1.2), ipsoT, nT);
/* hydroxide → water */
function water(O: Vec3, towardH: Vec3, Hpos?: Vec3): Pos {
  const t = tet3(vnorm(vsub(O, towardH)), Z, W_ROLL);
  const o: Pos = { Ow: O, Hw: vfrom(O, t[0], 0.97) };
  if (Hpos) o.HN = Hpos;
  return o;
}
const Ow0 = vfrom(N, dir(-60), 3.0);
const F: Pos[] = [];
F.push({ ...R, Br: Br0, HN: HN0, ...water(Ow0, HN0) });
F.push({ ...R, Br: Br0, ...water(vfrom(N, dir(-60), 2.55), N, vfrom(N, dir(-60), 1.3)) });
const Ow2 = vfrom(N, dir(-60), 3.4);
F.push({ ...R, Br: vfrom(N, dir(60), 1.95), ...water(Ow2, N, vfrom(N, dir(-60), 2.43)) });
F.push({ ...T, Br: vfrom(N, dir(60), 2.45), ...water(Ow2, N, vfrom(N, dir(-60), 2.43)) });
F.push({ ...P, Br: vfrom(N, dir(60), 4.0), ...water(vfrom(N, dir(-60), 3.6), N, vfrom(N, dir(-60), 2.63)) });

const rx: Reaction = {
  id: 'hofmann-rearrangement',
  module: 'rearrangement',
  netCharge: -1,
  equation: 'PhCONHBr + HO⁻ → Ph–N=C=O + Br⁻ + H₂O；异氰酸酯水解、脱羧 → PhNH₂ + CO₂（总式：PhCONH₂ + Br₂ + 4 HO⁻ → PhNH₂ + CO₃²⁻ + 2 Br⁻ + 2 H₂O）',
  view: { target: [0.6, -0.2, 0], dir: [-0.55, 0.3, 0.8], dist: 18 },
  atoms: [
    { id: 'C', el: 'C' }, { id: 'O', el: 'O' }, { id: 'N', el: 'N' }, { id: 'HN', el: 'H' }, { id: 'Br', el: 'Br' },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ id: 'P' + k, el: 'C' })), ...[2, 3, 4, 5, 6].map((k) => ({ id: 'PH' + k, el: 'H' })),
    { id: 'Ow', el: 'O' }, { id: 'Hw', el: 'H' },
  ],
  bonds: [
    { a: 'C', b: 'O', o: 2 }, { a: 'C', b: 'N', o: 1 }, { a: 'N', b: 'Br', o: 1 }, { a: 'N', b: 'HN', o: 1 }, { a: 'C', b: 'P1', o: 1 }, { a: 'N', b: 'P1', o: 0 },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ a: 'P' + k, b: 'P' + ((k % 6) + 1), o: k % 2 ? 2 : 1, ref: '@P' })),
    ...[2, 3, 4, 5, 6].map((k) => ({ a: 'P' + k, b: 'PH' + k, o: 1 })),
    { a: 'Ow', b: 'Hw', o: 1 }, { a: 'Ow', b: 'HN', o: 0 },
  ],
  centers: { P: ['P1', 'P2', 'P3', 'P4', 'P5', 'P6'] },
  lps: [
    { id: 'o1', atom: 'O', away: 'C', ang: 60, az: 0, ref: 'N' }, { id: 'o2', atom: 'O', away: 'C', ang: 60, az: 180, ref: 'N' },
    { id: 'nA', atom: 'N', dir: [0, 0, 1] }, { id: 'nB', atom: 'N', toward: 'HN', on: 0 },
    { id: 'br1', atom: 'Br', away: 'N', ang: 70.5, az: 0, ref: 'C' }, { id: 'br2', atom: 'Br', away: 'N', ang: 70.5, az: 120, ref: 'C' }, { id: 'br3', atom: 'Br', away: 'N', ang: 70.5, az: 240, ref: 'C' }, { id: 'br4', atom: 'Br', toward: 'N', on: 0 },
    { id: 'owH', atom: 'Ow', toward: 'HN' }, { id: 'ow1', atom: 'Ow', away: 'Hw', ang: 70.5, az: 120, ref: 'HN' }, { id: 'ow2', atom: 'Ow', away: 'Hw', ang: 70.5, az: 240, ref: 'HN' },
  ],
  orbitals: [
    {
      id: 'mig',
      lobes: [{ between: ['C', 'P1'], w: 0.5, ph: 1 }, { at: 'N', away: 'Br', len: 0.85, w: 0.52, ph: 1 }, { at: 'Br', away: 'N', len: 0.6, w: 0.45, ph: -1 }],
      nodes: [{ between: ['N', 'Br'], f: 0.45, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'd1', from: { lp: 'owH' }, to: { atom: 'HN' } },
    { id: 'd2', from: { bond: ['N', 'HN'] }, to: { atom: 'N' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'm1', from: { bond: ['C', 'P1'] }, to: { bond: ['N', 'P1'] }, side: [0, -1, 0], bend: 0.5 },
    { id: 'm2', from: { bond: ['N', 'Br'] }, to: { atom: 'Br' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'm3', from: { lp: 'nA' }, to: { bond: ['C', 'N'] }, side: [0, 0, 1], bend: 0.4 },
  ],
  keyframes: [
    {
      title: 'N-溴代苯甲酰胺 + HO⁻', pos: F[0], q: { Ow: '−' }, arrows: ['d1', 'd2'], ep: 0,
      text: '前两步（HO⁻ 夺去 N–H、酰胺负离子进攻 Br₂ 得到 N-溴代酰胺）与此相同，图中从 N-溴代酰胺开始。Br 使 N–H 酸性增强，HO⁻ 再次夺去 N 上的质子。',
    },
    {
      title: '过渡态 1（TS1‡，去质子）', ts: true, pos: F[1], bonds: { 'N-HN': 0.5, 'Ow-HN': 0.5 }, lp: { owH: 0.5, nB: 0.5 }, q: { Ow: 'δ−', N: 'δ−' }, arrows: ['d1', 'd2'], ep: 0.12,
      text: '快速、可逆的质子转移。',
    },
    {
      title: 'N-溴代酰胺负离子', pos: F[2], bonds: { 'N-HN': 0, 'Ow-HN': 1 }, lp: { owH: 0, nB: 1 }, q: { N: '−' }, arrows: ['m1', 'm2', 'm3'], orbs: ['mig'], ep: 0.25,
      text: '负电荷离域到 C=O 上（图中画成 N⁻）。苯基从 C 迁移到 N 上，同时 Br⁻ 离去；N 的孤对电子形成 N=C 键。',
      orb: 'C–Ph σ 键与 N–Br σ* 反式共平面：苯基带着电子对从背面进入 N，Br⁻ 同时离去（与 Beckmann 重排相同的“反式迁移”）。',
    },
    {
      title: '过渡态 2（TS2‡，迁移与失去 Br⁻ 协同，决速步）', ts: true, pos: F[3], bonds: { 'C-P1': 0.5, 'N-P1': 0.5, 'N-Br': 0.5, 'C-N': 1.5 }, lp: { nA: 0.5, br4: 0.5 }, q: { N: 'δ−', Br: 'δ−' }, arrows: ['m1', 'm2', 'm3'], orbs: ['mig'], ep: 0.5,
      text: '苯基桥连 C 与 N。迁移基团构型保持：手性烷基迁移后手性碳的构型不变。一般认为不经游离的酰基氮烯（存在争议的细节见影响因素）。',
    },
    {
      title: '异氰酸苯酯 + Br⁻（Isocyanate）', pos: F[4], bonds: { 'C-P1': 0, 'N-P1': 1, 'N-Br': 0, 'C-N': 2 }, lp: { nA: 0, br4: 1 }, lpSpec: { nB: { opp: ['C', 'P1'] }, o1: { away: 'C', ang: 60, az: 90, ref: 'P1' }, o2: { away: 'C', ang: 60, az: 270, ref: 'P1' } }, q: { Br: '−' }, ep: 1,
      text: '得到异氰酸酯 Ph–N=C=O。在碱性水溶液中，水（HO⁻）加到 C 上生成氨基甲酸，后者自发脱去 CO₂，得到少一个碳的苯胺。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: 'N-溴代酰胺 + HO⁻' },
      { id: 'TS1', x: 0.12, E: 0.58, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.25, E: 0.42, type: 'I', label: 'N-溴代酰胺负离子' },
      { id: 'TS2', x: 0.5, E: 0.85, type: 'TS', label: 'TS2‡（迁移，决速）' },
      { id: 'P', x: 1, E: 0.2, type: 'P', label: '异氰酸酯 + Br⁻' },
    ],
  },
  factors: [
    {
      id: 'sub', label: '迁移芳基的取代基（Substituent）', def: 0,
      options: [
        { label: 'H（本例）', text: '苯基迁移。' },
        { label: '对位给电子基（如 OMe）', dE: { TS2: -0.08 }, text: '迁移基团富电子，迁移更快（示意）。' },
        { label: '对位吸电子基（如 NO₂）', dE: { TS2: 0.08 }, text: '迁移变慢（示意）。' },
      ],
    },
    {
      id: 'trap', label: '异氰酸酯的去向（Trapping）', def: 0,
      options: [
        { label: 'H₂O / HO⁻（本例）', text: 'Ph–NH–COOH（氨基甲酸）→ PhNH₂ + CO₂：胺比原来的酰胺少一个碳。' },
        { label: 'MeOH（NBS / MeO⁻ 条件）', text: '异氰酸酯被甲醇捕获，得到氨基甲酸甲酯 Ph–NH–COOMe，而不是胺。' },
      ],
    },
    {
      id: 'rel', label: '同类重排（Related）', def: 0,
      options: [
        { label: 'Hofmann（本例）', text: '离去基团是 Br⁻，由 N-溴代酰胺负离子出发。' },
        { label: 'Curtius', text: '酰基叠氮失去 N₂，同样得到异氰酸酯。', jump: 'curtius' },
        { label: 'Schmidt', text: '羧酸与 HN₃ 在强酸中反应，经酰基叠氮类中间体，也得到异氰酸酯 / 胺。', jump: 'schmidt' },
      ],
    },
  ],
  caveats: ['N-溴代酰胺的生成（两步）以及异氰酸酯的水解、脱羧没有画出。', 'Na⁺ 未画出；酰胺负离子的负电荷实际离域在 N 与 O 上。'],
};
export default rx;
