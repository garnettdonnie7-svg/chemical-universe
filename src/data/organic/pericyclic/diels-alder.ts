import type { Keyframe, LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { fill1, fill2, merge, vadd, vavg, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;

/* ---- cyclopentadiene (planar, in the xz plane at height h; C1/C4 are the diene termini) ---- */
function diene(h: number): Pos {
  const c: Vec3 = [0, h, 0];
  const p: Pos = {
    C5: [0, h, -1.2], C1: [1.14, h, -0.37], C2: [0.705, h, 0.97], C3: [-0.705, h, 0.97], C4: [-1.14, h, -0.37],
  };
  (['1', '2', '3', '4'] as const).forEach((k) => (p['H' + k] = vfrom(p['C' + k], vsub(p['C' + k], c), 1.08)));
  p.H5a = vfrom(p.C5, [0, 0.816, -0.577], 1.09);
  p.H5b = vfrom(p.C5, [0, -0.816, -0.577], 1.09);
  return p;
}

/* ---- maleic anhydride (planar, horizontal at height y); s = +1 ring towards +z (endo), -1 towards -z (exo) ---- */
function dienophile(y: number, s: 1 | -1): Pos {
  const z0 = -0.37;
  const Z = (z: number) => (s > 0 ? z : 2 * z0 - z);
  const p: Pos = {
    Ca: [0.67, y, Z(-0.37)], Cb: [-0.67, y, Z(-0.37)], Cc: [1.15, y, Z(1.05)], Cd: [-1.15, y, Z(1.05)], Or: [0, y, Z(1.82)],
  };
  const c = vavg(p.Ca, p.Cb, p.Cc, p.Cd, p.Or);
  p.Oc = vfrom(p.Cc, vsub(p.Cc, c), 1.2);
  p.Od = vfrom(p.Cd, vsub(p.Cd, c), 1.2);
  p.Ha = vfrom(p.Ca, vsub(p.Ca, c), 1.08);
  p.Hb = vfrom(p.Cb, vsub(p.Cb, c), 1.08);
  return p;
}

/* ---- norbornene adduct; endo puts the anhydride under the C2=C3 bridge ---- */
function adduct(endo: boolean): Pos {
  const p: Pos = {
    C1: [1.13, 0.3, -0.2], C4: [-1.13, 0.3, -0.2], C2: [0.67, 0.65, 1.15], C3: [-0.67, 0.65, 1.15], C5: [0, 1.25, -0.6],
    Ca: [0.78, -1.2, -0.55], Cb: [-0.78, -1.2, -0.55],
  };
  p.H1 = vfrom(p.C1, fill1(p.C1, p.C2, p.C5, p.Ca), 1.09);
  p.H4 = vfrom(p.C4, fill1(p.C4, p.C3, p.C5, p.Cb), 1.09);
  p.H2 = vfrom(p.C2, fill1(p.C2, p.C1, p.C3), 1.08);
  p.H3 = vfrom(p.C3, fill1(p.C3, p.C4, p.C2), 1.08);
  const [h5x, h5y] = fill2(p.C5, p.C1, p.C4);
  const up = h5x[1] > h5y[1] ? h5x : h5y;
  p.H5a = vfrom(p.C5, up, 1.09);
  p.H5b = vfrom(p.C5, up === h5x ? h5y : h5x, 1.09);
  const sub = (C: Vec3, n1: Vec3, n2: Vec3) => {
    const [d1, d2] = fill2(C, n1, n2);
    const dEndo = d1[2] > d2[2] ? d1 : d2;
    const dExo = dEndo === d1 ? d2 : d1;
    return endo ? { ring: dEndo, h: dExo } : { ring: dExo, h: dEndo };
  };
  const sa = sub(p.Ca, p.C1, p.Cb);
  const sb = sub(p.Cb, p.C4, p.Ca);
  p.Cc = vfrom(p.Ca, sa.ring, 1.51);
  p.Cd = vfrom(p.Cb, sb.ring, 1.51);
  p.Ha = vfrom(p.Ca, sa.h, 1.09);
  p.Hb = vfrom(p.Cb, sb.h, 1.09);
  const mid = vlerp(p.Cc, p.Cd, 0.5);
  const out = vnorm(vsub(mid, vlerp(p.Ca, p.Cb, 0.5)));
  const half = Math.hypot(p.Cc[0] - p.Cd[0], p.Cc[1] - p.Cd[1], p.Cc[2] - p.Cd[2]) / 2;
  p.Or = vadd(mid, vmul(out, Math.sqrt(Math.max(0.05, 1.38 * 1.38 - half * half))));
  const c = vavg(p.Ca, p.Cb, p.Cc, p.Cd, p.Or);
  p.Oc = vfrom(p.Cc, vsub(p.Cc, c), 1.2);
  p.Od = vfrom(p.Cd, vsub(p.Cd, c), 1.2);
  return p;
}

const lerpPos = (A: Pos, B: Pos, t: number): Pos => {
  const o: Pos = {};
  for (const k in A) o[k] = vlerp(A[k], B[k], t);
  return o;
};

function frames(endo: boolean): Keyframe[] {
  const s = endo ? 1 : -1;
  const far = merge(diene(3.0), dienophile(-2.0, s));
  const near = merge(diene(2.0), dienophile(-1.0, s));
  const prod = adduct(endo);
  const ts = lerpPos(near, prod, 0.45);
  const tag = endo ? '内型（endo）' : '外型（exo）';
  const note = (t: string) => [{ id: 'st', at: 'Or', off: [0, -0.9, 0.3] as Vec3, text: t }];
  return [
    {
      title: '反应物（Reactants）', pos: far, notes: note(tag), ep: 0,
      text: '环戊二烯（固定在 s-顺式构象的双烯, diene）与马来酸酐（缺电子的亲双烯体, dienophile）。两者以“面对面”的方式接近。',
    },
    {
      title: '前线轨道匹配（FMO interaction）', pos: near, arrows: ['d1', 'd2', 'd3'], orbs: ['fmo'], notes: note(tag), ep: 0.3,
      text: '三对电子同时环状移动：双烯的两个 π 键与亲双烯体的 π 键重组为两个新的 σ 键和一个新的 π 键（C2=C3）。',
      orb: endo
        ? '双烯的 HOMO（ψ₂）与亲双烯体的 LUMO（π*）在两端碳上同相重叠（同色相对），两个新 σ 键都在同一面形成（[π4s+π2s]），按 Woodward–Hoffmann 规则为热允许。内型取向时，羰基碳上的 LUMO 系数还与双烯 C2、C3 的 HOMO 叶同相重叠（次级轨道作用），使内型过渡态更低。'
        : '双烯的 HOMO（ψ₂）与亲双烯体的 LUMO（π*）在两端碳上同相重叠，[π4s+π2s] 热允许。外型取向时羰基位于 CH₂ 桥一侧，没有与双烯 C2、C3 的次级轨道重叠。',
    },
    {
      title: '过渡态（Transition state, ‡）', ts: true, pos: ts, bonds: { 'C1-Ca': 0.5, 'C4-Cb': 0.5, 'C1-C2': 1.5, 'C2-C3': 1.5, 'C3-C4': 1.5, 'Ca-Cb': 1.5 }, arrows: ['d1', 'd2', 'd3'], orbs: ['fmo'], notes: note(tag), ep: 0.5,
      text: '两个新 C–C 键同时（协同, concerted）部分形成，过渡态是芳香性的六电子环状排列；没有中间体。两个组分都在同一面成键（同面–同面）。',
      orb: '六个 p 轨道围成环，相位连续匹配（Hückel 型，6 个电子），这是热反应允许的轨道依据。',
    },
    {
      title: endo ? '内型加合物（endo adduct）' : '外型加合物（exo adduct）', pos: prod,
      bonds: { 'C1-Ca': 1, 'C4-Cb': 1, 'C1-C2': 1, 'C2-C3': 2, 'C3-C4': 1, 'Ca-Cb': 1 }, notes: note(tag), ep: 1,
      text: endo
        ? '得到内型降冰片烯-2,3-二甲酸酐：酸酐环与新 C2=C3 双键在同一侧（远离 CH₂ 桥）。马来酸酐的顺式关系在产物中保留（立体专一, stereospecific）。'
        : '得到外型加合物：酸酐环朝向 CH₂ 桥一侧。外型产物空阻较小、热力学上更稳定，但生成较慢。',
    },
  ];
}

const LUMOup: [string, 1 | -1, number][] = [['Ca', 1, 1.0], ['Cb', -1, 1.0], ['Cc', 1, 0.6], ['Cd', -1, 0.6], ['Oc', -1, 0.55], ['Od', 1, 0.55]];
const HOMOup: [string, 1 | -1, number][] = [['C1', -1, 1.0], ['C2', -1, 0.75], ['C3', 1, 0.75], ['C4', 1, 1.0]];
const lpC = (O: string, C: string): LpDef[] => [
  { id: O + '1', atom: O, away: C, ang: 60, az: 0, ref: 'Or' },
  { id: O + '2', atom: O, away: C, ang: 60, az: 180, ref: 'Or' },
];

const rx: Reaction = {
  id: 'diels-alder',
  module: 'pericyclic',
  netCharge: 0,
  equation: '环戊二烯 + 马来酸酐 →（加热）内型降冰片烯-2,3-二甲酸酐',
  view: { target: [0, 0.4, 0.3], dir: [0.55, 0.35, 1], dist: 15 },
  atoms: ['C1', 'C2', 'C3', 'C4', 'C5', 'Ca', 'Cb', 'Cc', 'Cd'].map((id) => ({ id, el: 'C' }))
    .concat(['Or', 'Oc', 'Od'].map((id) => ({ id, el: 'O' })))
    .concat(['H1', 'H2', 'H3', 'H4', 'H5a', 'H5b', 'Ha', 'Hb'].map((id) => ({ id, el: 'H' }))),
  bonds: [
    { a: 'C1', b: 'C2', o: 2, ref: 'C3' }, { a: 'C2', b: 'C3', o: 1, ref: 'C1' }, { a: 'C3', b: 'C4', o: 2, ref: 'C2' }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C1', o: 1 },
    { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C3', b: 'H3', o: 1 }, { a: 'C4', b: 'H4', o: 1 }, { a: 'C5', b: 'H5a', o: 1 }, { a: 'C5', b: 'H5b', o: 1 },
    { a: 'Ca', b: 'Cb', o: 2, ref: 'Or' }, { a: 'Ca', b: 'Cc', o: 1 }, { a: 'Cb', b: 'Cd', o: 1 }, { a: 'Cc', b: 'Or', o: 1 }, { a: 'Cd', b: 'Or', o: 1 },
    { a: 'Cc', b: 'Oc', o: 2 }, { a: 'Cd', b: 'Od', o: 2 }, { a: 'Ca', b: 'Ha', o: 1 }, { a: 'Cb', b: 'Hb', o: 1 },
    { a: 'C1', b: 'Ca', o: 0 }, { a: 'C4', b: 'Cb', o: 0 },
  ],
  lps: [...lpC('Oc', 'Cc'), ...lpC('Od', 'Cd'), { id: 'or1', atom: 'Or', opp: ['Cc', 'Cd'] }, { id: 'or2', atom: 'Or', perp: ['Cc', 'Cd'] }],
  orbitals: [
    {
      id: 'fmo',
      lobes: [...HOMOup.flatMap(([a, ph, s]) => pz(a, ph, 0.55 + 0.45 * s, 0.4 + 0.25 * s)), ...LUMOup.flatMap(([a, ph, s]) => pz(a, ph, 0.55 + 0.45 * s, 0.4 + 0.25 * s))],
      nodes: [{ between: ['C2', 'C3'], f: 0.5, r: 0.7 }, { between: ['Ca', 'Cb'], f: 0.5, r: 0.7 }],
    },
  ],
  arrows: [
    { id: 'd1', from: { bond: ['C1', 'C2'], off: [0, 0.3, 0] }, to: { bond: ['C2', 'C3'], off: [0, 0.3, 0] }, side: [0, 1, 0.4], bend: 0.45 },
    { id: 'd2', from: { bond: ['C3', 'C4'] }, to: { bond: ['C4', 'Cb'] }, side: [-1, 0, 0], bend: 0.5 },
    { id: 'd3', from: { bond: ['Ca', 'Cb'] }, to: { bond: ['C1', 'Ca'] }, side: [1, 0, 0], bend: 0.5 },
  ],
  keyframes: frames(true),
  variantFactor: 'stereo',
  variants: { endo: frames(true), exo: { keyframes: frames(false), equation: '环戊二烯 + 马来酸酐 → 外型降冰片烯-2,3-二甲酸酐（次要产物 / 热力学更稳定）' } },
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.4, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.5, E: 0.78, type: 'TS', label: 'TS‡' },
      { id: 'P', x: 1, E: 0.08, type: 'P', label: '加合物' },
    ],
  },
  factors: [
    {
      id: 'stereo', label: '取向（Endo / exo）', def: 0,
      options: [
        { label: '内型（endo，本例）', variant: 'endo', text: '内型过渡态有次级轨道作用，能垒较低：动力学产物（Alder 内型规则）。' },
        { label: '外型（exo）', variant: 'exo', dE: { TS1: 0.04, P: -0.03 }, text: '外型过渡态没有次级轨道作用，能垒略高；但外型产物空阻小、更稳定（热力学产物）。长时间加热、反应可逆时外型比例上升。' },
      ],
    },
    {
      id: 'cond', label: '反应条件（Conditions）', def: 0,
      options: [
        { label: '加热（本例）', text: '[π4s+π2s] 是热允许的协同过程（Woodward–Hoffmann 规则）。' },
        { label: '光照', dE: { TS1: 0.45 }, text: '光照时一个电子被激发到双烯的 LUMO（ψ₃），它与亲双烯体轨道的相位在两端不再同时匹配，同面–同面 [4+2] 变为对称性禁阻；光化学条件下更常见的是 [2+2] 环加成。', jump: 'photo-2plus2' },
        { label: 'Lewis 酸（AlCl₃）', dE: { TS1: -0.12 }, text: 'Lewis 酸与羰基氧配位，降低亲双烯体的 LUMO，HOMO–LUMO 能差减小，反应加快，内型选择性通常也提高。' },
      ],
    },
    {
      id: 'dienophile', label: '亲双烯体（Dienophile）', def: 0,
      options: [
        { label: '马来酸酐（本例）', text: '两个羰基强吸电子，LUMO 很低，常温即可反应。' },
        { label: '丙烯酸甲酯', dE: { TS1: 0.08 }, text: '只有一个吸电子基，LUMO 较高，反应较慢。' },
        { label: '乙烯', dE: { TS1: 0.3 }, text: '没有吸电子基，LUMO 高，需要高温高压。' },
      ],
    },
  ],
  caveats: [
    '内型选择性的来源存在争议：经典解释是次级轨道作用；也有观点认为静电作用、溶剂化和空间效应同样重要，次级轨道作用的贡献可能被高估。本动画按主流教材的次级轨道作用解释。',
    '图中的分子轨道只画了 p 轨道系数的符号和大致大小，是定性示意；马来酸酐的 LUMO 符号取自六中心 π 体系的定性形状（待核实）。',
    '反应可逆（逆 Diels–Alder），较高温度下外型产物的比例会增加。',
  ],
};
export default rx;
