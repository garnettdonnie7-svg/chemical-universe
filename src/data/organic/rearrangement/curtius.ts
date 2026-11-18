import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const Z: Vec3 = [0, 0, 1];
const BRIDGE = 1.62;
/*
 * Benzoyl azide in the xy plane (syn conformer): carbonyl C at the origin, O at 120°, N1 at 0°, phenyl (ipso) at 240°.
 * The azide N2 sits on N1 at 60°: syn to O and anti-periplanar to the C–Ph bond. Phenyl ring perpendicular to the plane.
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
const N1: Vec3 = [1.4, 0, 0];
const C0: Vec3 = [0, 0, 0];
const base = (C: Vec3, O: Vec3, ipso: Vec3, dPh: Vec3): Pos => ({ C, O, N1, ...phenyl(ipso, dPh) });
const azide = (d: number): Pos => ({ N2: vfrom(N1, dir(60), d), N3: vfrom(N1, dir(60), d + 1.13) });
const R = { ...base(C0, vfrom(C0, dir(120), 1.22), vfrom(C0, dir(240), 1.49), dir(240)), ...azide(1.24) };
const CP = vfrom(N1, dir(100), 1.21);
const P = { ...base(CP, vfrom(CP, dir(100), 1.17), vfrom(N1, dir(240), 1.42), dir(240)), ...azide(3.6) };
const CT = vlerp(C0, CP, 0.35);
const uT = vnorm(vsub(N1, CT));
const nT: Vec3 = vnorm([uT[1], -uT[0], 0]);
const T = { ...base(CT, vfrom(CT, vnorm(vlerp(dir(120), dir(100), 0.5)), 1.2), vfrom(vlerp(CT, N1, 0.5), nT, BRIDGE), nT), ...azide(2.0) };

const rx: Reaction = {
  id: 'curtius',
  module: 'rearrangement',
  netCharge: 0,
  equation: 'PhCO–N₃ —△→ Ph–N=C=O + N₂（酰基叠氮由 PhCOCl + NaN₃ 制得）',
  view: { target: [0.6, 0.3, 0], dir: [-0.55, 0.3, 0.8], dist: 18 },
  atoms: [
    { id: 'C', el: 'C' }, { id: 'O', el: 'O' }, { id: 'N1', el: 'N' }, { id: 'N2', el: 'N' }, { id: 'N3', el: 'N' },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ id: 'P' + k, el: 'C' })), ...[2, 3, 4, 5, 6].map((k) => ({ id: 'PH' + k, el: 'H' })),
  ],
  bonds: [
    { a: 'C', b: 'O', o: 2 }, { a: 'C', b: 'N1', o: 1 }, { a: 'N1', b: 'N2', o: 1 }, { a: 'N2', b: 'N3', o: 3 }, { a: 'C', b: 'P1', o: 1 }, { a: 'N1', b: 'P1', o: 0 },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ a: 'P' + k, b: 'P' + ((k % 6) + 1), o: k % 2 ? 2 : 1, ref: '@P' })),
    ...[2, 3, 4, 5, 6].map((k) => ({ a: 'P' + k, b: 'PH' + k, o: 1 })),
  ],
  centers: { P: ['P1', 'P2', 'P3', 'P4', 'P5', 'P6'] },
  lps: [
    { id: 'o1', atom: 'O', away: 'C', ang: 60, az: 0, ref: 'N1' }, { id: 'o2', atom: 'O', away: 'C', ang: 60, az: 180, ref: 'N1' },
    { id: 'nA', atom: 'N1', dir: [0, 0, 1] }, { id: 'nB', atom: 'N1', opp: ['C', 'N2'] },
    { id: 'n2L', atom: 'N2', toward: 'N1', on: 0 }, { id: 'n3L', atom: 'N3', away: 'N2' },
  ],
  orbitals: [
    {
      id: 'mig',
      lobes: [{ between: ['C', 'P1'], w: 0.5, ph: 1 }, { at: 'N1', away: 'N2', len: 0.85, w: 0.52, ph: 1 }, { at: 'N2', away: 'N1', len: 0.55, w: 0.4, ph: -1 }],
      nodes: [{ between: ['N1', 'N2'], f: 0.45, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'm1', from: { bond: ['C', 'P1'] }, to: { bond: ['N1', 'P1'] }, side: [0, -1, 0], bend: 0.5 },
    { id: 'm2', from: { bond: ['N1', 'N2'] }, to: { atom: 'N2' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'm3', from: { lp: 'nA' }, to: { bond: ['C', 'N1'] }, side: [0, 0, 1], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '苯甲酰叠氮（Acyl azide）', pos: R, q: { N1: '−', N2: '+' }, arrows: ['m1', 'm2', 'm3'], orbs: ['mig'], ep: 0,
      text: '酰基叠氮可写成 C(=O)–N=N⁺=N⁻ 或 C(=O)–N⁻–N⁺≡N，图中用后者便于画弯箭头。加热时苯基从羰基碳迁移到 N1 上，同时 N₂ 离去。',
      orb: 'C–Ph σ 键与 N1–N2 σ* 反式共平面（syn 构象中 N₂ 与 C=O 同侧、与苯基反式），苯基从背面进入 N1。',
    },
    {
      title: '过渡态（失去 N₂ 与迁移协同‡）', ts: true, pos: T, bonds: { 'C-P1': 0.5, 'N1-P1': 0.5, 'N1-N2': 0.5, 'C-N1': 1.5 }, lp: { nA: 0.5, n2L: 0.5 }, q: { N1: 'δ−', N2: 'δ+' }, arrows: ['m1', 'm2', 'm3'], orbs: ['mig'], ep: 0.4,
      text: '热反应一般认为是协同的：反应中检测不到酰基氮烯的捕获产物。迁移基团的构型保持。',
    },
    {
      title: '异氰酸苯酯 + N₂（Isocyanate）', pos: P, bonds: { 'C-P1': 0, 'N1-P1': 1, 'N1-N2': 0, 'C-N1': 2 }, lp: { nA: 0, n2L: 1 }, lpSpec: { nB: { opp: ['C', 'P1'] }, o1: { away: 'C', ang: 60, az: 90, ref: 'N1' }, o2: { away: 'C', ang: 60, az: 270, ref: 'N1' } }, ep: 1,
      text: '放出 N₂ 推动反应不可逆。异氰酸酯随后被水、醇或胺捕获。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: '酰基叠氮' },
      { id: 'TS1', x: 0.4, E: 0.9, type: 'TS', label: 'TS‡（协同）' },
      { id: 'P', x: 1, E: 0.05, type: 'P', label: '异氰酸酯 + N₂' },
    ],
  },
  factors: [
    {
      id: 'cond', label: '条件与机理（部分有争议）', def: 0,
      options: [
        { label: '加热（本例）', text: '协同迁移，不生成游离氮烯。' },
        { label: '光解', dE: { TS1: -0.25 }, text: '光照可先失去 N₂ 生成酰基氮烯（R–CO–N:），它除了重排，还会发生 C–H 插入、与烯烃加成等副反应（能量为示意；光解机理的细节待核实）。' },
      ],
    },
    {
      id: 'trap', label: '异氰酸酯的捕获（Trapping）', def: 0,
      options: [
        { label: 'H₂O', text: '氨基甲酸脱羧得到胺 PhNH₂（少一个碳）。' },
        { label: 't-BuOH / BnOH', text: '得到 Boc / Cbz 保护的胺（氨基甲酸酯），常用于合成。' },
        { label: 'R′NH₂', text: '得到脲。' },
      ],
    },
    {
      id: 'rel', label: '同类重排（Related）', def: 0,
      options: [
        { label: 'Curtius（本例）', text: '离去基团是 N₂，中性条件。' },
        { label: 'Hofmann', text: '由 N-溴代酰胺负离子出发，离去基团是 Br⁻。', jump: 'hofmann-rearrangement' },
        { label: 'Schmidt', text: '在强酸中由 HN₃ 原位生成相关中间体。', jump: 'schmidt' },
      ],
    },
  ],
  caveats: ['只画到异氰酸酯为止；酰基叠氮的制备与异氰酸酯的后续反应没有画出。'],
};
export default rx;
