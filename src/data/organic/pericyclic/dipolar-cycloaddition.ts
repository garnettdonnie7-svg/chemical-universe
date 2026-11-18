import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill1, vadd, vdot, vfrom, vlen, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Z: Vec3 = [0, 0, 1];
const HA = 1;
const HB = 1;
/*
 * Phenyl azide (top, horizontal at height h) over phenylacetylene (below). N1 carries the phenyl, N3 is the terminal N.
 * Shown: the 1,4-regioisomer path — N1–C5(H) and N3–C4(Ph) bonds → 1,4-diphenyl-1H-1,2,3-triazole.
 */
function phenyl(ipso: Vec3, d: Vec3, hint: Vec3, pre: string): Pos {
  const v = vnorm(vsub(hint, vmul(d, vdot(hint, d))));
  const Cr = vfrom(ipso, d, 1.39);
  const o: Pos = {};
  for (let k = 0; k < 6; k++) {
    const th = k * 60 * D2R;
    const r = vnorm(vadd(vmul(d, -Math.cos(th)), vmul(v, Math.sin(th))));
    o[pre + 'C' + (k + 1)] = vfrom(Cr, r, 1.39);
    if (k) o[pre + 'H' + (k + 1)] = vfrom(Cr, r, 2.47);
  }
  return o;
}
/* reactants: azide nearly linear in the plane y = h; alkyne linear at y = h − gap */
function reactants(h: number, gap: number): Pos {
  const p: Pos = { N1: [1.2, h, -0.15], N2: [0.05, h, 0.05], N3: [-1.06, h, -0.12] };
  const dPh = bent(vnorm(vsub(p.N2, p.N1)), vnorm([0.2, 0, 1]), 117);
  Object.assign(p, phenyl(vfrom(p.N1, dPh, 1.42), dPh, Z, 'A'));
  const y = h - gap;
  p.C5 = [0.62, y, -1.25];
  p.C4 = [-0.6, y, -1.25];
  p.H5 = vfrom(p.C5, X, 1.06);
  Object.assign(p, phenyl(vfrom(p.C4, vmul(X, -1), 1.43), vmul(X, -1), Z, 'B'));
  return p;
}
/* product: planar triazole in the plane spanned by X and W */
const W = vnorm([0, 1, 0.9]);
const c0: Vec3 = [0, 0.75, -0.55];
const pv = (deg: number): Vec3 => vadd(c0, vadd(vmul(X, 1.15 * Math.cos(deg * D2R)), vmul(W, 1.15 * Math.sin(deg * D2R))));
const T: Pos = { N2: pv(90), N1: pv(18), C5: pv(-54), C4: pv(-126), N3: pv(162) };
const dA = fill1(T.N1, T.N2, T.C5);
const dB = fill1(T.C4, T.N3, T.C5);
const PROD: Pos = {
  ...T, ...phenyl(vfrom(T.N1, dA, 1.43), dA, vmul(W, HA), 'A'), H5: vfrom(T.C5, fill1(T.C5, T.C4, T.N1), 1.07), ...phenyl(vfrom(T.C4, dB, 1.47), dB, vmul(W, HB), 'B'),
};
const lerpPos = (A: Pos, B: Pos, t: number): Pos => {
  const o: Pos = {};
  for (const k in A) o[k] = vlerp(A[k], B[k], t);
  return o;
};
const far = reactants(2.6, 3.6);
const near = reactants(2.1, 2.6);
/* TS: skeleton interpolated; the phenyl rings are rebuilt (axis and plane interpolated) so they keep their shape */
const ts = lerpPos(near, PROD, 0.45);
const rebuild = (pre: string, at: string) => {
  const axR = vnorm(vsub(near[pre + 'C1'], near[at]));
  const axP = vnorm(vsub(PROD[pre + 'C1'], PROD[at]));
  const ax = vnorm(vlerp(axR, axP, 0.45));
  const hR = vnorm(vsub(near[pre + 'C2'], near[pre + 'C6']));
  const hP = vnorm(vsub(PROD[pre + 'C2'], PROD[pre + 'C6']));
  return phenyl(vfrom(ts[at], ax, vlen(vsub(near[pre + 'C1'], near[at]))), ax, vnorm(vlerp(hR, hP, 0.45)), pre);
};
Object.assign(ts, rebuild('A', 'N1'), rebuild('B', 'C4'));

const phAtoms = (pre: string) => [...[1, 2, 3, 4, 5, 6].map((k) => ({ id: pre + 'C' + k, el: 'C' })), ...[2, 3, 4, 5, 6].map((k) => ({ id: pre + 'H' + k, el: 'H' }))];
const phBonds = (pre: string, at: string) => [
  { a: at, b: pre + 'C1', o: 1 }, ...[1, 2, 3, 4, 5, 6].map((k) => ({ a: pre + 'C' + k, b: pre + 'C' + ((k % 6) + 1), o: k % 2 ? 2 : 1, ref: '@' + pre })),
  ...[2, 3, 4, 5, 6].map((k) => ({ a: pre + 'C' + k, b: pre + 'H' + k, o: 1 })),
];
const rx: Reaction = {
  id: 'dipolar-cycloaddition',
  module: 'pericyclic',
  netCharge: 0,
  equation: 'PhN₃ + PhC≡CH —△→ 1,4- 与 1,5-二苯基-1,2,3-三唑（约 1:1；图中画 1,4-异构体）',
  view: { target: [0, 0.9, -0.6], dir: [0.15, -0.6, 0.8], dist: 21 },
  atoms: [
    { id: 'N1', el: 'N' }, { id: 'N2', el: 'N' }, { id: 'N3', el: 'N' }, { id: 'C4', el: 'C' }, { id: 'C5', el: 'C' }, { id: 'H5', el: 'H' },
    ...phAtoms('A'), ...phAtoms('B'),
  ],
  bonds: [
    { a: 'N1', b: 'N2', o: 2 }, { a: 'N2', b: 'N3', o: 2 }, { a: 'C4', b: 'C5', o: 3 }, { a: 'C5', b: 'H5', o: 1 }, { a: 'N3', b: 'C4', o: 0 }, { a: 'C5', b: 'N1', o: 0 },
    ...phBonds('A', 'N1'), ...phBonds('B', 'C4'),
  ],
  centers: { A: ['AC1', 'AC2', 'AC3', 'AC4', 'AC5', 'AC6'], B: ['BC1', 'BC2', 'BC3', 'BC4', 'BC5', 'BC6'] },
  lps: [
    { id: 'n1', atom: 'N1', opp: ['N2', 'AC1'] }, { id: 'n2', atom: 'N2', opp: ['N1', 'N3'], on: 0 },
    { id: 'n3a', atom: 'N3', toward: 'C4' }, { id: 'n3b', atom: 'N3', away: 'N2' },
  ],
  orbitals: [
    {
      id: 'fmo',
      lobes: [...pz('N1', -1, 0.95, 0.56), ...pz('N3', 1, 0.95, 0.56), ...pz('C5', 1, 0.95, 0.56), ...pz('C4', -1, 0.95, 0.56)],
      nodes: [{ at: 'N2', normal: [1, 0, 0], r: 0.45 }, { between: ['C4', 'C5'], f: 0.5, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'n3a' }, to: { bond: ['N3', 'C4'] }, side: [-1, 0, 0], bend: 0.4 },
    { id: 'a2', from: { bond: ['C4', 'C5'] }, to: { bond: ['C5', 'N1'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'a3', from: { bond: ['N1', 'N2'] }, to: { atom: 'N2' }, side: [0, 1, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '苯基叠氮 + 苯乙炔（Reactants）', pos: far, q: { N2: '+', N3: '−' }, ep: 0,
      text: '叠氮是 1,3-偶极体（三个原子、四个 π 电子，类似烯丙基负离子），可写成 Ph–N=N⁺=N⁻ 等共振式。苯乙炔是亲偶极体（dipolarophile）。',
    },
    {
      title: '前线轨道匹配（FMO interaction）', pos: near, q: { N2: '+', N3: '−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['fmo'], ep: 0.3,
      text: '偶极体的两端 N1、N3 与炔的两个碳同时成键：[π4s+π2s] 环加成，与 Diels–Alder 一样是热允许的六电子过程。',
      orb: '偶极体 HOMO（类似烯丙基负离子的 ψ₂，中心 N2 为节点，两端反号）与炔 LUMO（π*）两端同相重叠。叠氮的 HOMO 与 LUMO 都会参与（II 型偶极体），两种取向的系数差别不大，所以热反应区域选择性差。',
    },
    {
      title: '过渡态（协同‡）', ts: true, pos: ts, bonds: { 'N3-C4': 0.5, 'C5-N1': 0.5, 'N1-N2': 1.5, 'C4-C5': 2.5 }, lp: { n3a: 0.5, n2: 0.5 }, q: { N2: 'δ+', N3: 'δ−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['fmo'], ep: 0.5,
      text: '两根新键同时形成（协同、同面–同面），叠氮从线形弯曲成环。',
    },
    {
      title: '1,4-二苯基-1,2,3-三唑（Product）', pos: PROD, bonds: { 'N3-C4': 1, 'C5-N1': 1, 'N1-N2': 1, 'C4-C5': 2 }, lp: { n3a: 0, n2: 1 }, ep: 1,
      text: '得到芳香性的 1,2,3-三唑（6 个 π 电子），反应强烈放热。热反应同时生成 1,5-异构体（约 1:1）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.45, type: 'R', label: '叠氮 + 炔' },
      { id: 'TS1', x: 0.5, E: 0.85, type: 'TS', label: 'TS‡' },
      { id: 'P', x: 1, E: 0.05, type: 'P', label: '三唑' },
    ],
  },
  factors: [
    {
      id: 'regio', label: '区域选择性 / 催化（Regiochemistry）', def: 0,
      options: [
        { label: '加热（本例）', text: '1,4- 与 1,5-异构体混合物（约 1:1），需要较高温度、较长时间。' },
        { label: 'Cu(I) 催化（CuAAC）', dE: { TS1: -0.3 }, text: '“点击化学”：经铜炔化物分步进行（不再是协同周环反应），室温即可，只得到 1,4-异构体（示意）。' },
        { label: 'Ru 催化（RuAAC）', dE: { TS1: -0.2 }, text: '经钌环中间体，主要得到 1,5-异构体（示意）。' },
      ],
    },
    {
      id: 'mech', label: '机理（部分有争议）', def: 0,
      options: [
        { label: '协同（Huisgen，本例）', text: '主流观点：一步协同，立体专一（烯烃的顺反构型保留在产物中）。' },
        { label: '双自由基（Firestone）', dE: { TS1: 0.05 }, text: '历史上曾提出分步的双自由基机理；立体专一性等实验结果支持协同机理（示意）。' },
      ],
    },
    {
      id: 'dipole', label: '其他 1,3-偶极体（Dipoles）', def: 0,
      options: [
        { label: '叠氮（本例）', text: '得到三唑（与烯烃得到三唑啉）。' },
        { label: '腈氧化物 / 硝酮', text: '分别得到异噁唑（啉）、异噁唑烷。' },
        { label: '臭氧', text: '臭氧化的第一步也是 1,3-偶极环加成（生成初级臭氧化物）。' },
        { label: 'Diels–Alder（对比）', text: '同为 [4+2] 型六电子热允许环加成。', jump: 'diels-alder' },
      ],
    },
  ],
  caveats: ['三唑环画成平面正五边形，键长键角为示意；叠氮在反应物中画成近线形。'],
};
export default rx;
