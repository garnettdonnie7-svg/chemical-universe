import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, fill1, fill2, tet3, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
/*
 * 2-Cyclohexen-1-one in the xz plane: C1 (C=O) 0°, C2 (α) 60°, C3 (β) 120°, C4 180°, C5 240°, C6 300°.
 * Ethylene (C7, C8) approaches the C2=C3 bond from above (+y). Path: hν → T₁ enone (1,2-biradical) → C3–C7 bond →
 * 1,4-biradical (C2•, C8•) → spin inversion + ring closure → bicyclo[4.2.0]octan-2-one.
 */
const ring = (dCC: number): Pos => {
  const p: Pos = {};
  ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'].forEach((id, k) => {
    const th = k * 60 * D2R;
    p[id] = [1.42 * Math.cos(th), id === 'C5' ? 0.3 : id === 'C6' ? -0.3 : 0, 1.42 * Math.sin(th)];
  });
  const m = vlerp(p.C2, p.C3, 0.5);
  const u = vnorm(vsub(p.C2, p.C3));
  p.C2 = vfrom(m, u, dCC / 2);
  p.C3 = vfrom(m, u, -dCC / 2);
  return p;
};
const pair = (p: Pos, C: string, a: string, b: string) => {
  const [u, v] = fill2(p[C], p[a], p[b]);
  return u[1] > v[1] ? [u, v] : [v, u];
};
function ringH(p: Pos): Pos {
  const o: Pos = { O: vfrom(p.C1, fill1(p.C1, p.C2, p.C6), 1.22) };
  for (const [C, a, b] of [['C4', 'C3', 'C5'], ['C5', 'C4', 'C6'], ['C6', 'C5', 'C1']]) {
    const [up, dn] = pair(p, C, a, b);
    o['H' + C[1] + 'a'] = vfrom(p[C], up, 1.09);
    o['H' + C[1] + 'b'] = vfrom(p[C], dn, 1.09);
  }
  return o;
}
/* ethylene: horizontal at height y above C2–C3 (C8 over C2, C7 over C3) */
function ethyleneFlat(p: Pos, y: number): Pos {
  const C8 = vadd(p.C2, [0, y, 0]);
  const C7 = vadd(p.C3, [0, y, 0]);
  const m = vlerp(C7, C8, 0.5);
  const u = vnorm(vsub(C8, C7));
  const o: Pos = { C7: vfrom(m, u, -0.67), C8: vfrom(m, u, 0.67) };
  const side = vnorm(vcross(u, Y));
  const hd = (s: number, t: number) => vnorm(vadd(vmul(u, 0.5 * s), vmul(side, 0.866 * t)));
  o.H7a = vfrom(o.C7, hd(-1, 1), 1.08);
  o.H7b = vfrom(o.C7, hd(-1, -1), 1.08);
  o.H8a = vfrom(o.C8, hd(1, 1), 1.08);
  o.H8b = vfrom(o.C8, hd(1, -1), 1.08);
  return o;
}
const sp2H = (p: Pos): Pos => ({ H2: vfrom(p.C2, fill1(p.C2, p.C1, p.C3), 1.08), H3: vfrom(p.C3, fill1(p.C3, p.C2, p.C4), 1.08) });
const RE = ring(1.34);
const RT = ring(1.47);
const RP = ring(1.56);
const F: Pos[] = [];
const r0: Pos = { ...RE, ...ringH(RE), ...sp2H(RE), ...ethyleneFlat(RE, 3.3) };
F.push(r0);
F.push({ ...r0 });
const r2: Pos = { ...RT, ...ringH(RT), ...sp2H(RT), ...ethyleneFlat(RT, 3.0) };
F.push(r2);
/* C7 on C3 (sp3 up direction); C8 placed on C7 at azimuth `az` from the C2 side (0 = eclipsing C2) */
const [up3] = pair(RT, 'C3', 'C2', 'C4');
const C7I = vfrom(RT.C3, up3, 1.54);
const hintC2 = vnorm(vsub(RT.C2, RT.C3));
function onC7(az: number, C7: Vec3): { C8: Vec3; h7: Vec3[] } {
  const t = tet3(up3, hintC2, az);
  return { C8: vfrom(C7, t[0], 1.5), h7: [t[1], t[2]] };
}
/* planar CH2 radical at C8, its p orbital pointing at C2 */
function ch2rad(C8: Vec3, C7: Vec3, toward: Vec3, ref: Vec3[]): Pos {
  const back = vnorm(vsub(C7, C8));
  const pd = vnorm(vsub(toward, C8));
  const perp = vnorm(vcross(pd, back));
  const c = Math.cos(120 * D2R);
  const s = Math.sin(120 * D2R);
  const d = [vnorm(vadd(vmul(back, c), vmul(perp, s))), vnorm(vadd(vmul(back, c), vmul(perp, -s)))];
  const [a, b] = vdot(d[0], ref[0]) + vdot(d[1], ref[1]) >= vdot(d[1], ref[0]) + vdot(d[0], ref[1]) ? d : [d[1], d[0]];
  return { H8a: vfrom(C8, a, 1.08), H8b: vfrom(C8, b, 1.08) };
}
/* TS2: ethylene's C7 approaching C3 */
const C7T = vfrom(RT.C3, up3, 2.2);
const C8T = vfrom(C7T, vnorm(vsub(vadd(RT.C2, [0, 3.0, 0]), C7T)), 1.4);
const e2 = ethyleneFlat(RT, 3.0);
const shift = vsub(C7T, e2.C7);
F.push({ ...RT, ...ringH(RT), ...sp2H(RT), C7: C7T, C8: C8T, H7a: vadd(e2.H7a, shift), H7b: vadd(e2.H7b, shift), H8a: vadd(e2.H8a, vsub(C8T, e2.C8)), H8b: vadd(e2.H8b, vsub(C8T, e2.C8)) });
/* I2: 1,4-biradical, C8 gauche (az 60°) */
const g = onC7(70, C7I);
const h3I = fill1(RT.C3, RT.C2, RT.C4, C7I);
const prevH7 = [vnorm(vsub(F[3].H7a, C7T)), vnorm(vsub(F[3].H7b, C7T))];
const orderH = (a: Vec3[], ref: Vec3[]) => (vdot(a[0], ref[0]) + vdot(a[1], ref[1]) >= vdot(a[1], ref[0]) + vdot(a[0], ref[1]) ? a : [a[1], a[0]]);
const h7I = orderH(g.h7, prevH7);
F.push({ ...RT, ...ringH(RT), H2: vfrom(RT.C2, fill1(RT.C2, RT.C1, RT.C3), 1.08), H3: vfrom(RT.C3, h3I, 1.09), C7: C7I, C8: g.C8, H7a: vfrom(C7I, h7I[0], 1.09), H7b: vfrom(C7I, h7I[1], 1.09), ...ch2rad(g.C8, C7I, RT.C2, [vnorm(vsub(F[3].H8a, F[3].C8)), vnorm(vsub(F[3].H8b, F[3].C8))]) });
/* TS3: C8 swings toward C2 */
const g3 = onC7(25, C7I);
const h7T = orderH(g3.h7, h7I);
F.push({ ...RT, ...ringH(RT), H2: vfrom(RT.C2, fill1(RT.C2, RT.C1, RT.C3), 1.08), H3: vfrom(RT.C3, h3I, 1.09), C7: C7I, C8: g3.C8, H7a: vfrom(C7I, h7T[0], 1.09), H7b: vfrom(C7I, h7T[1], 1.09), ...ch2rad(g3.C8, C7I, RT.C2, [vnorm(vsub(F[4].H8a, F[4].C8)), vnorm(vsub(F[4].H8b, F[4].C8))]) });
/* product: cyclobutane fused at C2–C3 (cis) */
const [up2P] = pair(RP, 'C2', 'C1', 'C3');
const [up3P] = pair(RP, 'C3', 'C2', 'C4');
let C8P = vfrom(RP.C2, up2P, 1.55);
let C7P = vfrom(RP.C3, up3P, 1.55);
{
  const m = vlerp(C7P, C8P, 0.5);
  const u = vnorm(vsub(C8P, C7P));
  C8P = vfrom(m, u, 0.78);
  C7P = vfrom(m, u, -0.78);
}
const P7 = orderH([...fill2(C7P, RP.C3, C8P)], h7T);
const prevH8 = [vnorm(vsub(F[5].H8a, F[5].C8)), vnorm(vsub(F[5].H8b, F[5].C8))];
const P8 = orderH([...fill2(C8P, RP.C2, C7P)], prevH8);
F.push({
  ...RP, ...ringH(RP), C7: C7P, C8: C8P, H7a: vfrom(C7P, P7[0], 1.09), H7b: vfrom(C7P, P7[1], 1.09), H8a: vfrom(C8P, P8[0], 1.09), H8b: vfrom(C8P, P8[1], 1.09),
  H2: vfrom(RP.C2, fill1(RP.C2, RP.C1, RP.C3, C8P), 1.09), H3: vfrom(RP.C3, fill1(RP.C3, RP.C2, RP.C4, C7P), 1.09),
});

const rx: Reaction = {
  id: 'photo-2plus2',
  module: 'pericyclic',
  netCharge: 0,
  equation: '2-环己烯-1-酮 + 乙烯 —hν→ 双环[4.2.0]辛-2-酮',
  view: { target: [0, 1.0, 0.4], dir: [0.35, 0.45, 1], dist: 16 },
  atoms: [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'C8'].map((id) => ({ id, el: 'C' })), { id: 'O', el: 'O' },
    ...['H2', 'H3', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b', 'H7a', 'H7b', 'H8a', 'H8b'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 2 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
    { a: 'C1', b: 'O', o: 2 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C3', b: 'H3', o: 1 },
    ...['4', '5', '6'].flatMap((k) => [{ a: 'C' + k, b: 'H' + k + 'a', o: 1 }, { a: 'C' + k, b: 'H' + k + 'b', o: 1 }]),
    { a: 'C7', b: 'C8', o: 2 }, { a: 'C7', b: 'H7a', o: 1 }, { a: 'C7', b: 'H7b', o: 1 }, { a: 'C8', b: 'H8a', o: 1 }, { a: 'C8', b: 'H8b', o: 1 },
    { a: 'C3', b: 'C7', o: 0 }, { a: 'C2', b: 'C8', o: 0 },
  ],
  lps: [
    { id: 'o1', atom: 'O', away: 'C1', ang: 60, az: 0, ref: 'C2' }, { id: 'o2', atom: 'O', away: 'C1', ang: 60, az: 180, ref: 'C2' },
    { id: 'c2R', atom: 'C2', dir: [0, 1, 0], e: 1, on: 0 }, { id: 'c3R', atom: 'C3', toward: 'C7', e: 1, on: 0 }, { id: 'c8R', atom: 'C8', toward: 'C2', e: 1, on: 0 },
  ],
  orbitals: [
    { id: 'add', lobes: [{ at: 'C3', toward: 'C7', len: 0.95, w: 0.56, ph: -1 }, { at: 'C3', away: 'C7', len: 0.75, w: 0.46, ph: 1 }, ...pz('C7', 1, 0.85, 0.52), ...pz('C8', 1, 0.85, 0.52)] },
    { id: 'close', lobes: [{ at: 'C2', toward: 'C8', len: 0.95, w: 0.56, ph: 1 }, { at: 'C2', away: 'C8', len: 0.75, w: 0.46, ph: -1 }, { at: 'C8', toward: 'C2', len: 0.95, w: 0.56, ph: 1 }, { at: 'C8', away: 'C2', len: 0.75, w: 0.46, ph: -1 }] },
  ],
  arrows: [
    { id: 'r1', from: { lp: 'c3R' }, to: { bond: ['C3', 'C7'] }, side: [1, 0, 0], bend: 0.4, half: true },
    { id: 'r2', from: { bond: ['C7', 'C8'] }, to: { bond: ['C3', 'C7'] }, side: [-1, 0, 0], bend: 0.4, half: true },
    { id: 'r3', from: { bond: ['C7', 'C8'] }, to: { atom: 'C8' }, side: [0, 1, 0], bend: 0.4, half: true },
    { id: 'k1', from: { lp: 'c2R' }, to: { bond: ['C2', 'C8'] }, side: [1, 0, 0], bend: 0.4, half: true },
    { id: 'k2', from: { lp: 'c8R' }, to: { bond: ['C2', 'C8'] }, side: [-1, 0, 0], bend: 0.4, half: true },
  ],
  keyframes: [
    {
      title: '2-环己烯酮 + 乙烯（基态）', pos: F[0], ep: 0, photo: 'hν：激发后经系间窜越到三线态 T₁（ππ*）',
      text: '简单烯烃之间的热 [2+2]（[π2s+π2s]）是对称性禁阻的；光照下允许。环己烯酮吸光后迅速系间窜越到寿命较长的三线态，反应从三线态开始，因此是分步的（存在争议的细节见影响因素）。',
    },
    {
      title: '激发与系间窜越（hν / ‡）', ts: true, pos: F[1], bonds: { 'C2-C3': 1.5 }, lp: { c2R: 0.5, c3R: 0.5 }, ep: 0.12,
      text: '光子能量把分子送到激发态（能量图中用“hν / ‡”表示，不是热活化的过渡态）。',
    },
    {
      title: '三线态烯酮（T₁，1,2-双自由基）', pos: F[2], bonds: { 'C2-C3': 1 }, lp: { c2R: 1, c3R: 1 }, radicals: ['C2', 'C3'], exceptions: { C2: 'radical', C3: 'radical' }, arrows: ['r1', 'r2', 'r3'], orbs: ['add'], ep: 0.24,
      text: 'T₁ 可近似看成 C2、C3 各带一个未成对电子（C=C 扭曲）。β-碳（C3）的单电子与乙烯 π 键作用，先形成一根 C–C 键（也有一部分先在 α-碳成键，待核实）。',
      orb: 'C3 上的 SOMO 与乙烯的 π 轨道同相重叠，形成第一根 σ 键，另一个电子留在乙烯的另一端碳上（鱼钩箭头表示单电子移动）。',
    },
    {
      title: '过渡态 2（TS2‡，第一根 C–C 键）', ts: true, pos: F[3], bonds: { 'C3-C7': 0.5, 'C7-C8': 1.5 }, lp: { c3R: 0.5, c8R: 0.5 }, arrows: ['r1', 'r2', 'r3'], orbs: ['add'], ep: 0.38,
      text: '自由基加成到乙烯上。',
    },
    {
      title: '三线态 1,4-双自由基', pos: F[4], bonds: { 'C3-C7': 1, 'C7-C8': 1 }, lp: { c3R: 0, c8R: 1 }, radicals: ['C2', 'C8'], exceptions: { C2: 'radical', C8: 'radical' }, arrows: ['k1', 'k2'], orbs: ['close'], ep: 0.55,
      text: '两个单电子自旋平行（三线态），不能立即成键：必须先系间窜越变成单线态。双自由基寿命较长，C7–C8 键可以旋转，所以烯烃原有的顺反构型可能丢失（立体专一性差）。',
    },
    {
      title: '过渡态 3（自旋翻转后闭环‡）', ts: true, pos: F[5], bonds: { 'C2-C8': 0.5 }, lp: { c2R: 0.5, c8R: 0.5 }, arrows: ['k1', 'k2'], orbs: ['close'], ep: 0.72,
      text: '系间窜越成为单线态双自由基后，两个单电子立即配对形成第二根 C–C 键（也可能断裂回到原料）。',
      orb: 'C2 与 C8 上的两个单占轨道同相重叠成 σ 键。',
    },
    {
      title: '双环[4.2.0]辛-2-酮（Product）', pos: F[6], bonds: { 'C2-C8': 1 }, lp: { c2R: 0, c8R: 0 }, ep: 1,
      text: '得到环丁烷与环己酮稠合的产物。环己烯酮的光 [2+2] 除了顺式稠合产物，还会生成相当比例的反式稠合产物（待核实）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.1, type: 'R', label: '烯酮 + 乙烯' },
      { id: 'TS1', x: 0.12, E: 0.95, type: 'TS', label: 'hν / ‡' },
      { id: 'I1', x: 0.24, E: 0.78, type: 'I', label: 'T₁ 烯酮' },
      { id: 'TS2', x: 0.38, E: 0.84, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.55, E: 0.62, type: 'I', label: '1,4-双自由基' },
      { id: 'TS3', x: 0.72, E: 0.66, type: 'TS', label: 'ISC / ‡' },
      { id: 'P', x: 1, E: 0.25, type: 'P', label: '环丁烷产物' },
    ],
  },
  factors: [
    {
      id: 'mech', label: '机理（存在争议）', def: 0,
      options: [
        { label: '三线态双自由基（本例）', text: '主流观点：环烯酮经 T₁ 分步加成，生成 1,4-双自由基，再系间窜越闭环。双自由基捕获实验支持这一点。' },
        { label: '协同 [π2s+π2s]（单线态）', dE: { TS2: 0.05 }, text: '对单线态激发的简单烯烃，同面–同面 [2+2] 是光化学允许的协同过程；但对烯酮，通常认为反应经三线态分步进行。早期还提出过“三线态激基复合物（exciplex）”中间体（存在争议，示意）。' },
      ],
    },
    {
      id: 'cond', label: '条件（Woodward–Hoffmann）', def: 0,
      options: [
        { label: '光照（本例）', text: '[π2+π2] 光化学允许。' },
        { label: '加热', dE: { TS1: 0.3 }, text: '[π2s+π2s] 热禁阻：普通烯烃加热不发生 [2+2]；烯酮是例外（[π2s+π2a]）。', jump: 'ketene-2plus2' },
      ],
    },
    {
      id: 'regio', label: '区域选择性（Regiochemistry）', def: 0,
      options: [
        { label: '乙烯（本例）', text: '对称烯烃，没有区域问题。' },
        { label: '取代烯烃', text: '富电子烯烃多得到“头对尾”产物、缺电子烯烃多得到“头对头”产物，但选择性常不高（待核实）。' },
      ],
    },
  ],
  caveats: ['T₁ 写成 C2、C3 上各有一个单电子的 1,2-双自由基，是常用的定性写法；激发态的电子结构没有画出。', '能量图中 “hν / ‡” 和 “ISC / ‡” 都不是普通的热活化过渡态，只表示能量位置。'],
};
export default rx;
