import type { AtomDef, BondDef, LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, merge, tet3, vadd, vfrom, vmul, vnorm } from '../../../engine/geom.ts';
import { AR, RING, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const { dUp, dDn } = RING;
const C1 = AR.C1;
const ring = AR.ring([2, 3, 4, 5, 6]);
const X: Vec3 = [1, 0, 0];
/* SiMe3: u = unit from C1 to Si; m = +1 methyls lean away from C1, 0 planar, -1 lean toward C1 */
const tms = (Si: Vec3, u: Vec3, m: number): Pos => {
  const [, V, W] = basis(u, [0, 1, 0]);
  const U = vnorm(u);
  const o: Pos = { Si };
  for (let k = 0; k < 3; k++) {
    const g = (120 * k + 90) * D2R;
    const sl = vadd(vmul(V, Math.cos(g)), vmul(W, Math.sin(g)));
    const d = vnorm(vadd(vmul(U, m / 3), vmul(sl, Math.sqrt(1 - (m * m) / 9))));
    const C = vfrom(Si, d, 1.87);
    o['Cs' + (k + 1)] = C;
    tet3(d, [1, 1, 1], 0).forEach((h, j) => (o['Hs' + (k + 1) + (j + 1)] = vfrom(C, h, 1.09)));
  }
  return o;
};
const sAt = (u: Vec3, dist: number, m: number) => {
  const a = vnorm(u);
  return tms(vfrom(C1, a, dist), a, m);
};
const dA = vnorm([0.15, 1, 0]);
const dB = vnorm([0.25, 1, 0]);
const dT = vnorm([0.45, 0.9, 0]);
const SiW = vfrom(C1, dDn, 1.95);
const P: Pos[] = [
  merge(ring, { Hp: vfrom(C1, dA, 3.6), Cl: vfrom(C1, dA, 4.87) }, sAt(X, 1.87, 1)),
  merge(ring, { Hp: vfrom(C1, dB, 2.4), Cl: vfrom(C1, dB, 3.72) }, sAt(X, 1.87, 1)),
  merge(ring, { Hp: vfrom(C1, dT, 1.5), Cl: vfrom(C1, dT, 3.15) }, sAt([0.86, -0.5, 0], 1.89, 1)),
  merge(ring, { Hp: vfrom(C1, dUp, 1.1), Cl: [4.6, 2.0, 3.2] }, sAt(dDn, 1.95, 1)),
  merge(ring, { Hp: vfrom(C1, dUp, 1.1), Cl: vfrom(SiW, dDn, 3.0) }, sAt(dDn, 1.95, 1)),
  merge(ring, { Hp: vfrom(C1, [0.85, 0.5, 0], 1.09), Cl: vfrom(C1, dDn, 4.8) }, sAt(dDn, 2.35, 0)),
  merge(ring, { Hp: vfrom(C1, X, 1.08), Cl: vfrom(C1, dDn, 6.47) }, sAt(dDn, 4.4, -1)),
];
const siAtoms: AtomDef[] = [{ id: 'Si', el: 'Si' }];
const siBonds: BondDef[] = [{ a: 'C1', b: 'Si', o: 1 }];
for (let k = 1; k <= 3; k++) {
  siAtoms.push({ id: 'Cs' + k, el: 'C' });
  siBonds.push({ a: 'Si', b: 'Cs' + k, o: 1 });
  for (let j = 1; j <= 3; j++) {
    siAtoms.push({ id: 'Hs' + k + j, el: 'H' });
    siBonds.push({ a: 'Cs' + k, b: 'Hs' + k + j, o: 1 });
  }
}
const awayFrom = (c: string): Record<string, LpMode> => {
  const o: Record<string, LpMode> = {};
  [0, 120, 240].forEach((az, i) => (o['cl' + (i + 1)] = { away: c, ang: 70.5, az, hint: [0, 0, 1] }));
  return o;
};
const qW = { ...AR.qW, Cl: '−' };

const rx: Reaction = {
  id: 'ipso',
  module: 'substitution',
  netCharge: 0,
  equation: 'C₆H₅SiMe₃ + HCl → C₆H₆ + Me₃SiCl（H 在原 Si 的位置进入）',
  view: { target: [2.0, -0.6, 0.3], dir: [0.2, 0.3, 1], dist: 20 },
  atoms: [...AR.atoms([2, 3, 4, 5, 6]), { id: 'Hp', el: 'H' }, { id: 'Cl', el: 'Cl' }, ...siAtoms],
  bonds: [...AR.bonds([2, 3, 4, 5, 6]), { a: 'C1', b: 'Hp', o: 0 }, { a: 'Hp', b: 'Cl', o: 1 }, { a: 'Si', b: 'Cl', o: 0 }, ...siBonds],
  centers: AR.centers,
  lps: [
    ...[0, 120, 240].map((az, i) => ({ id: 'cl' + (i + 1), atom: 'Cl', away: 'Hp', ang: 70.5, az, hint: [0, 0, 1] as Vec3 })),
    { id: 'cl4', atom: 'Cl', toward: 'Hp', on: 0 },
  ],
  orbitals: [
    AR.orb.homo(),
    {
      id: 'sigHCl',
      lobes: [{ at: 'Hp', toward: 'C1', len: 0.8, w: 0.5, ph: 1 }, { at: 'Cl', toward: 'Hp', len: 0.6, w: 0.42, ph: -1 }, { at: 'Cl', away: 'Hp', len: 0.9, w: 0.56, ph: 1 }],
      nodes: [{ between: ['Hp', 'Cl'], f: 0.45, r: 0.6 }],
    },
    { id: 'betaSi', lobes: [{ between: ['C1', 'Si'], w: 0.55, ph: 1 }, ...pz('C2', -1, 0.85, 0.55), ...pz('C6', -1, 0.85, 0.55)] },
    {
      id: 'siSub',
      lobes: [
        { at: 'Cl', toward: 'Si', len: 1.0, w: 0.58, ph: -1 }, { at: 'Si', away: 'C1', len: 1.1, w: 0.62, ph: -1 },
        { at: 'Si', toward: 'C1', len: 0.5, w: 0.36, ph: 1 }, { at: 'C1', toward: 'Si', len: 0.5, w: 0.36, ph: -1 },
      ],
      nodes: [{ between: ['C1', 'Si'], f: 0.55, r: 0.65 }],
    },
    AR.orb.aro(),
  ],
  arrows: [
    { id: 'p1', from: { bond: ['C1', 'C2'], off: [0, 0.38, 0] }, to: { atom: 'Hp' }, side: [0.3, 0, 1] },
    { id: 'p2', from: { bond: ['Hp', 'Cl'] }, to: { atom: 'Cl' }, side: [1, 0, 0], bend: 0.45 },
    { id: 'p3', from: { lp: 'cl4' }, to: { atom: 'Si' }, side: [0, 0, 1] },
    { id: 'p4', from: { bond: ['C1', 'Si'] }, to: { bond: ['C1', 'C2'], off: [0, -0.25, 0] }, side: [0.4, -0.5, 0.8], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], ep: 0,
      text: '芳基三甲基硅烷（PhSiMe₃）与强酸（此处以 HCl 示意）。质子是亲电试剂，进攻连 Si 的碳（ipso 位）。',
    },
    {
      title: 'ipso 位质子化（Protonation at ipso C）', pos: P[1], arrows: ['p1', 'p2'], orbs: ['homo', 'sigHCl'], ep: 0.15,
      text: 'C1=C2 的 π 电子对进攻 H，H–Cl 键的电子对移向 Cl。',
      orb: '芳环 HOMO 在 C1 上系数大；它与 H–Cl 的 σ*（H 与 Cl 之间有节面，H 端的一叶朝向 C1）同相重叠。',
    },
    {
      title: '过渡态 1（TS1‡，决速步）', ts: true, pos: P[2], bonds: { 'C1-Hp': 0.5, 'Hp-Cl': 0.5, 'C1-C2': 1.5 }, lp: { cl4: 0.4 }, q: { '@ring': 'δ+', Cl: 'δ−' }, arrows: ['p1', 'p2'], orbs: ['homo', 'sigHCl'], ep: 0.3,
      text: 'C–H 键部分形成，芳香性开始丧失；C–Si 键开始向环平面下方倾斜。',
    },
    {
      title: 'β-硅稳定的 σ 络合物', pos: P[3], bonds: { 'C1-Hp': 1, 'Hp-Cl': 0, ...AR.wh }, lp: { cl4: 1 }, q: qW, orbs: ['betaSi'], ep: 0.52,
      text: 'C1 同时连新来的 H 和 SiMe₃，正电荷在 C2、C4、C6。C–Si 键位于环平面下方，与 π 体系平行。',
      orb: 'C–Si σ 键能量高、在碳端系数大，与相邻 C2、C6 的 p 轨道平行，能把电子“借给”带正电的 π 体系（σ→p 超共轭）。这就是 β-硅效应（β-silicon effect）：它使 ipso 质子化比在普通 C–H 位置快得多。',
    },
    {
      title: '失去 Me₃Si⁺（Loss of silyl group）', pos: P[4], lpSpec: { ...awayFrom('Si'), cl4: { toward: 'Si' } }, q: qW, arrows: ['p3', 'p4'], orbs: ['siSub'], ep: 0.6,
      text: 'Cl⁻ 进攻 Si，C–Si 键的电子对流回环中恢复芳香性。离去的是 Me₃Si 而不是新来的 H：C–Si 键比 C–H 键更弱、更容易被亲核试剂“接走”。',
      orb: 'Cl⁻ 的孤对电子与 Si–C σ* 在 Si 背面的一叶同相重叠（Si 与 C 之间有节面）；硅较大、可扩展配位数，亲核进攻比在碳上容易。',
    },
    {
      title: '过渡态 2（TS2‡）', ts: true, pos: P[5], bonds: { 'C1-Si': 0.5, 'Si-Cl': 0.5, 'C1-C2': 1.5 }, lp: { cl4: 0.4 }, q: { '@pd': 'δ+', Cl: 'δ−' }, arrows: ['p3', 'p4'], orbs: ['siSub'], ep: 0.72,
      text: 'Si 处于近似三角双锥（五配位）构型，三个甲基接近共平面。',
    },
    {
      title: '产物（Products）', pos: P[6], bonds: { 'C1-Si': 0, 'Si-Cl': 1, ...AR.kek }, lp: { cl4: 0 }, orbs: ['aro'], ep: 1,
      text: '得到苯和 Me₃SiCl。净结果是 H 取代了 SiMe₃，新基团进入原来 Si 所在的位置（ipso 取代）。',
      orb: AR.aroText,
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.3, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.3, E: 0.8, type: 'TS', label: 'TS1‡' },
      { id: 'I', x: 0.52, E: 0.5, type: 'I', label: 'σ 络合物' },
      { id: 'TS2', x: 0.72, E: 0.58, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.15, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'g', label: 'ipso 位上的基团（Group at ipso C）', def: 0,
      options: [
        { label: 'SiMe₃（本例）', text: 'β-硅效应强烈稳定 ipso σ 络合物，ipso 质子化比普通 C–H 位置快得多；随后离去的是 Me₃Si⁺（被 Cl⁻ 接走）。' },
        { label: 'H（普通芳烃）', dE: { TS1: 0.12, I: 0.14, TS2: 0.04 }, text: '没有 β-硅效应，质子化慢得多；对苯而言这只是 H/D 交换。' },
      ],
    },
    {
      id: 'para', label: '对位取代基（para-Substituent）', def: 0,
      options: [
        { label: 'H（本例）', text: '基准。' },
        { label: 'OCH₃', dE: { TS1: -0.15, I: -0.15 }, text: '对位给电子基进一步稳定 σ 络合物（正电荷可离域到 O 上），反应更快。' },
        { label: 'NO₂', dE: { TS1: 0.22, I: 0.22 }, text: '对位吸电子基使质子化变慢。' },
      ],
    },
    {
      id: 'e', label: '亲电试剂（Electrophile）', def: 0,
      options: [
        { label: 'H⁺（质子脱硅）', text: '质子脱硅（protodesilylation）：H 取代 SiMe₃。' },
        { label: 'Br₂（溴脱硅）', dE: { TS1: -0.04 }, text: '溴脱硅（bromodesilylation）：同样在 ipso 位取代，得到芳基溴；区域选择性由 Si 的位置决定，而不是由普通定位规则决定。' },
        { label: 'RCOCl / AlCl₃（酰基脱硅）', dE: { TS1: 0.05 }, text: '酰基脱硅：在原 Si 的位置引入酰基，可以得到普通傅–克反应难以得到的异构体。', jump: 'fc-acylation' },
      ],
    },
  ],
  caveats: [
    '实际质子脱硅常用 CF₃COOH、H₂SO₄ 等强酸；此处用 HCl 示意（X⁻ = Cl⁻），以减少原子数。',
    '硅基离去的细节存在争议：可能经亲核试剂辅助的五配位硅过渡态或中间体，也有写成直接失去 Me₃Si⁺（再被捕获）的。图中画成 Cl⁻ 进攻 Si 的协同一步。',
    'β-硅效应：C–Si 键对 β 位碳正离子的稳定作用，来源于 σ(C–Si)→p 超共轭。',
  ],
};
export default rx;
