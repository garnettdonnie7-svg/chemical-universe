import type { AtomDef, BondDef, LpDef, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, bent, coneDir, lerp, merge, rotZ, tet3, vadd, vdot, vfrom, vlen, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { lp3, lp3Spec } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Z: Vec3 = [0, 0, 1];
const PD: Vec3 = [0, 0, 0];
const s3 = vnorm([1, 1, 0]); // aryl site
const s4 = vnorm([1, -1, 0]); // X / OH / aryl' site

/* PMe3 on direction u from Pd (P–Pd 2.30 Å); roll turns the PMe3 about the Pd–P axis */
function pme3(tag: string, u: Vec3, roll = 0): Pos {
  const P = vmul(vnorm(u), 2.3);
  const o: Pos = { ['P' + tag]: P };
  tet3(u, Z, roll).forEach((d, k) => {
    const c = `M${tag}${'abc'[k]}`;
    o[c] = vfrom(P, d, 1.82);
    tet3(d, Z, 60).forEach((h, j) => (o[c + (j + 1)] = vfrom(o[c], h, 1.09)));
  });
  return o;
}
/* aryl ring attached at ipso point C, ring extending along u; ring plane spanned by u and hint */
function aryl(pre: 'A' | 'T', C: Vec3, u: Vec3, hint: Vec3 = Z): Pos {
  const [U, V] = basis(u, hint);
  const c = vfrom(C, U, 1.39);
  const o: Pos = {};
  for (let k = 1; k <= 6; k++) {
    const a = (k - 1) * 60 * D2R;
    o[pre + k] = vadd(c, vadd(vmul(U, -1.39 * Math.cos(a)), vmul(V, 1.39 * Math.sin(a))));
  }
  const hs = pre === 'A' ? [2, 3, 4, 5, 6] : [2, 3, 5, 6];
  hs.forEach((k) => (o['H' + pre + k] = vfrom(o[pre + k], vsub(o[pre + k], c), 1.08)));
  if (pre === 'T') {
    o.TM = vfrom(o.T4, U, 1.51);
    tet3(U, hint, 30).forEach((h, j) => (o['HTM' + (j + 1)] = vfrom(o.TM, h, 1.09)));
  }
  return o;
}
/* aryl boronic acid / boronate: B position, n = direction from B towards the incoming O (or 0 for planar),
   e = in-plane direction of the B–C(aryl) bond; m = pyramidalisation (0 planar, 1 tetrahedral) */
function boron(B: Vec3, n: Vec3, e: Vec3, m: number, ringRoll?: number): Pos {
  const [N, E, W] = basis(n, e);
  const dirs = [0, 120, 240].map((g) => {
    const pl = vadd(vmul(E, Math.cos(g * D2R)), vmul(W, Math.sin(g * D2R)));
    const te = vadd(vmul(N, -1 / 3), vmul(pl, Math.sqrt(8 / 9)));
    return vnorm(vadd(vmul(pl, 1 - m), vmul(te, m)));
  });
  const o: Pos = { B, T1: vfrom(B, dirs[0], lerp(1.57, 1.62, m)), Ob1: vfrom(B, dirs[1], 1.37), Ob2: vfrom(B, dirs[2], 1.37) };
  o.Hb1 = vfrom(o.Ob1, bent(vnorm(vsub(B, o.Ob1)), N, 112), 0.96);
  o.Hb2 = vfrom(o.Ob2, bent(vnorm(vsub(B, o.Ob2)), N, 112), 0.96);
  return merge(o, aryl('T', o.T1, dirs[0], ringRoll === undefined ? N : coneDir(dirs[0], s3, 90, ringRoll)));
}

/* ligand sets: Pd–P directions per stage */
const D0: [Vec3, Vec3] = [[0, 1, 0], [0, -1, 0]];
const Dts: [Vec3, Vec3] = [[-Math.sin(25 * D2R), Math.cos(25 * D2R), 0], [-Math.sin(25 * D2R), -Math.cos(25 * D2R), 0]];
const Dre: [Vec3, Vec3] = [rotZ([-1, 0, 0], -60), rotZ([-1, 0, 0], 60)];

/**
 * Free geometric choices that do not affect the chemistry (ring rotations about their own axis,
 * where the incoming tolyl ring points). Picked offline by a clash search so that non-bonded
 * contacts stay at least ~1.8 Å (H···H).
 *  aRoll: rotation of the phenyl ring plane about the Pd–C(Ph) axis (0 = perpendicular to the PdP2C2 plane)
 *  tRoll: rotation of the tolyl ring plane about its own axis while it approaches / migrates
 *  qz:    height above Pd that the tolyl ipso carbon heads for before transmetalation
 */
export interface SuzukiGeo { aRoll: number; tRoll: number; qz: number; pShift: number }
export const GEO: SuzukiGeo = { aRoll: -20, tRoll: 150, qz: 3.2, pShift: 8 };

export function positions(G: SuzukiGeo): Pos[] {
// cis P–Pd–P opened to 100° (typical for cis-Pd(PR3)2 complexes; 90° makes the methyls collide);
// pShift turns the pair away from the O/B side
const Dcis: [Vec3, Vec3] = [rotZ([-1, 0, 0], -50 - G.pShift), rotZ([-1, 0, 0], 50 - G.pShift)];
/* O of Pd–OH: tetrahedral frame with Pd behind; t[0] up (towards incoming B), t[1] for H */
const Oh5 = vmul(s4, 2.05);
const tO = tet3(s4, Z);
const Hh5 = vfrom(Oh5, tO[1], 0.97);
const OHpark: Vec3 = [-1.2, -3.8, 3.2];
const BrGone: Vec3 = [-0.5, -6.8, 0.5];
/* the tolyl ipso carbon heads for a point above Pd, so that the ring points up and away from Pd;
   the ring plane is kept perpendicular to the Pd–O–B plane */
const Qup: Vec3 = [0.3, -0.3, G.qz];
const eB = (B: Vec3) => {
  const d = vsub(Qup, B);
  return vnorm(vsub(d, vmul(tO[0], vdot(d, tO[0]))));
};
const BF = vfrom(vmul(s4, 2.05), tet3(s4, Z)[0], 6.0);
const boronFar = boron(BF, vmul(tet3(s4, Z)[0], -1), eB(BF), 0, G.tRoll);
const B5 = vfrom(Oh5, tO[0], 3.0);
const B6 = vfrom(Oh5, tO[0], 2.0);
const B7 = vfrom(Oh5, tO[0], 1.52);
const boronOut = (B: Vec3): Pos => {
  // B(OH)3 leaving: trigonal planar with normal z
  const o: Pos = { B };
  [['Oh', 'Hh', 200], ['Ob1', 'Hb1', 320], ['Ob2', 'Hb2', 80]].forEach(([O, H, g]) => {
    const d = rotZ([1, 0, 0], g as number);
    o[O as string] = vfrom(B, d, 1.37);
    o[H as string] = vfrom(o[O as string], rotZ(d, 65), 0.96); // B–O–H 115°
  });
  return o;
};
const B9 = [0.6, -4.8, 4.4] as Vec3;
const T9 = aryl('T', vmul(s4, 2.03), s4, Z);
const A3 = aryl('A', vmul(s3, 2.02), s3, coneDir(s3, Z, 90, G.aRoll));

/* transmetalation TS: four-centre Pd–O–B–C; the ring axis points away from both Pd and B */
const tmTS = (() => {
  const T1: Vec3 = [1.1, -1.1, 1.56];
  const B: Vec3 = [2.45, -2.45, 1.7];
  const Oh: Vec3 = [1.65, -1.65, 0.45];
  const ax = vnorm(vadd(vnorm(vsub(T1, PD)), vnorm(vsub(T1, B))));
  const o = merge(aryl('T', T1, ax, coneDir(ax, s3, 90, G.tRoll)), { B, Oh, Hh: vfrom(Oh, vnorm([-0.3, -0.8, -0.5]), 0.97) });
  o.Ob1 = vfrom(B, vnorm([0.9, -0.1, 0.5]), 1.4);
  o.Ob2 = vfrom(B, vnorm([-0.1, -0.9, 0.5]), 1.4);
  o.Hb1 = vfrom(o.Ob1, [0.3, 0.5, 0.8], 0.96);
  o.Hb2 = vfrom(o.Ob2, [-0.5, -0.3, 0.8], 0.96);
  return o;
})();

/* non-ligand atoms of every keyframe, with the ligand set used in that frame */
const bodies: [Pos, [Vec3, Vec3]][] = [
  [merge({ Pd: PD }, aryl('A', [5.0, 1.6, 0.5], [0, 1, 0]), { Br: vfrom([5.0, 1.6, 0.5], [0, -1, 0], 1.9) }, boronFar, { Oh: OHpark, Hh: vfrom(OHpark, Z, 0.97) }), D0],
  [merge(aryl('A', [3.4, 0.95, 0], vnorm([0.5, 1, 0])), { Br: [3.2, -0.95, 0] }, boronFar, { Oh: OHpark, Hh: vfrom(OHpark, Z, 0.97) }), D0],
  [merge(aryl('A', [1.95, 1.25, 0], vnorm([0.45, 0.9, 0])), { Br: [2.15, -1.35, 0] }, boronFar, { Oh: OHpark, Hh: vfrom(OHpark, Z, 0.97) }), Dts],
  [merge(A3, { Br: vmul(s4, 2.5) }, boronFar, { Oh: [0.6, -0.6, 3.0], Hh: vfrom([0.6, -0.6, 3.0], vnorm([0.3, 0.3, 0.9]), 0.97) }), Dcis],
  [merge(A3, { Br: vmul(vnorm([0.62, -0.62, -0.48]), 2.85) }, boronFar, (() => { const O = vmul(vnorm([0.45, -0.45, 0.77]), 2.3); return { Oh: O, Hh: vfrom(O, vnorm([0.2, 0.5, 0.85]), 0.97) }; })()), Dcis],
  [merge(A3, { Br: BrGone }, boron(B5, vmul(tO[0], -1), eB(B5), 0, G.tRoll), { Oh: Oh5, Hh: Hh5 }), Dcis],
  [merge(A3, { Br: BrGone }, boron(B6, vmul(tO[0], -1), eB(B6), 0.45, G.tRoll), { Oh: Oh5, Hh: Hh5 }), Dcis],
  [merge(A3, { Br: BrGone }, boron(B7, vmul(tO[0], -1), eB(B7), 1, G.tRoll), { Oh: Oh5, Hh: Hh5 }), Dcis],
  [merge(A3, { Br: BrGone }, tmTS), Dcis],
  [merge(A3, { Br: BrGone }, T9, boronOut(B9)), Dcis],
  [merge(aryl('A', vmul(rotZ([1, 0, 0], 25), 2.12), rotZ([1, 0, 0], 25)), aryl('T', vmul(rotZ([1, 0, 0], -25), 2.12), rotZ([1, 0, 0], -25)), { Br: BrGone }, boronOut(B9)), Dre],
  [merge(aryl('A', [6.2, 0.745, 0], [0, 1, 0]), aryl('T', [6.2, -0.745, 0], [0, -1, 0], vnorm([0.64, 0, 0.77])), { Br: BrGone }, boronOut(B9)), D0],
];

/* PMe3 rotations: for each ligand set, the pair of rolls that keeps the methyl groups farthest
   from each other and from every other atom in all frames using that set (one choice per set,
   so methyls never spin during a step) */
function ligandsFor(D: [Vec3, Vec3]): Pos {
  const frames = bodies.filter(([, d]) => d === D).map(([b]) => Object.entries(b));
  // contact penalty: squared shortfall below 2.0 Å (H···H), 2.3 Å (H···X), 2.8 Å (X···X)
  const isH = (k: string) => k[0] === 'H' || /^M\d[abc]\d$/.test(k);
  const pen = (ka: string, p: Vec3, kb: string, q: Vec3) => {
    const lim = isH(ka) && isH(kb) ? 2.0 : isH(ka) || isH(kb) ? 2.3 : 2.8;
    const d = vlen(vsub(p, q));
    return d < lim ? (lim - d) ** 2 : 0;
  };
  let best = Infinity;
  let pick: Pos = {};
  for (let r1 = 0; r1 < 120; r1 += 5)
    for (let r2 = 0; r2 < 120; r2 += 5) {
      const L1 = pme3('1', D[0], r1);
      const L2 = pme3('2', D[1], r2);
      const a1 = Object.entries(L1).filter(([k]) => k[0] !== 'P');
      const a2 = Object.entries(L2).filter(([k]) => k[0] !== 'P');
      let s = 0;
      for (const [ka, p] of a1) for (const [kb, q] of a2) s += pen(ka, p, kb, q);
      for (const f of frames) for (const [kb, q] of f) for (const [ka, p] of [...a1, ...a2]) s += pen(ka, p, kb, q);
      if (s < best) {
        best = s;
        pick = merge(L1, L2);
      }
    }
  return pick;
}
const LIG = new Map<[Vec3, Vec3], Pos>([D0, Dcis, Dts, Dre].map((D) => [D, ligandsFor(D)]));
return bodies.map(([b, D]) => merge(LIG.get(D)!, b));
}
const P = positions(GEO);

/* ---------- atoms & bonds ---------- */
const atoms: AtomDef[] = [{ id: 'Pd', el: 'Pd' }];
const bonds: BondDef[] = [];
['1', '2'].forEach((t) => {
  atoms.push({ id: 'P' + t, el: 'P' });
  bonds.push({ a: 'Pd', b: 'P' + t, o: 1, dative: 'P' + t });
  ['a', 'b', 'c'].forEach((c) => {
    const C = `M${t}${c}`;
    atoms.push({ id: C, el: 'C' });
    bonds.push({ a: 'P' + t, b: C, o: 1 });
    [1, 2, 3].forEach((j) => {
      atoms.push({ id: C + j, el: 'H' });
      bonds.push({ a: C, b: C + j, o: 1 });
    });
  });
});
const ringAtoms = (pre: 'A' | 'T', hs: number[]) => {
  for (let k = 1; k <= 6; k++) atoms.push({ id: pre + k, el: 'C' });
  [2, 1, 2, 1, 2, 1].forEach((o, i) => bonds.push({ a: pre + (i + 1), b: pre + (((i + 1) % 6) + 1), o, ref: pre === 'A' ? '@ph' : '@tol' }));
  hs.forEach((k) => {
    atoms.push({ id: 'H' + pre + k, el: 'H' });
    bonds.push({ a: pre + k, b: 'H' + pre + k, o: 1 });
  });
};
ringAtoms('A', [2, 3, 4, 5, 6]);
ringAtoms('T', [2, 3, 5, 6]);
atoms.push({ id: 'TM', el: 'C' }, { id: 'HTM1', el: 'H' }, { id: 'HTM2', el: 'H' }, { id: 'HTM3', el: 'H' });
bonds.push({ a: 'T4', b: 'TM', o: 1 }, { a: 'TM', b: 'HTM1', o: 1 }, { a: 'TM', b: 'HTM2', o: 1 }, { a: 'TM', b: 'HTM3', o: 1 });
atoms.push({ id: 'Br', el: 'Br' }, { id: 'B', el: 'B' }, { id: 'Ob1', el: 'O' }, { id: 'Ob2', el: 'O' }, { id: 'Hb1', el: 'H' }, { id: 'Hb2', el: 'H' }, { id: 'Oh', el: 'O' }, { id: 'Hh', el: 'H' });
bonds.push(
  { a: 'A1', b: 'Br', o: 1 }, { a: 'Pd', b: 'A1', o: 0 }, { a: 'Pd', b: 'Br', o: 0 },
  { a: 'T1', b: 'B', o: 1 }, { a: 'B', b: 'Ob1', o: 1 }, { a: 'B', b: 'Ob2', o: 1 }, { a: 'Ob1', b: 'Hb1', o: 1 }, { a: 'Ob2', b: 'Hb2', o: 1 },
  { a: 'Oh', b: 'Hh', o: 1 }, { a: 'Pd', b: 'Oh', o: 0 }, { a: 'Oh', b: 'B', o: 0 }, { a: 'Pd', b: 'T1', o: 0 }, { a: 'A1', b: 'T1', o: 0 },
);

const lps: LpDef[] = [
  ...lp3('Br', 'A1'),
  { id: 'BrL4', atom: 'Br', toward: 'Pd', on: 0 },
  { id: 'ohA', atom: 'Oh', toward: 'Pd' },
  { id: 'ohB', atom: 'Oh', tet: ['Pd', 'Hh'], k: 0 },
  { id: 'ohC', atom: 'Oh', tet: ['Pd', 'Hh'], k: 1 },
  { id: 'ohD', atom: 'Oh', toward: 'Pd', on: 0 },
  { id: 'ob1a', atom: 'Ob1', tet: ['B', 'Hb1'], k: 0 }, { id: 'ob1b', atom: 'Ob1', tet: ['B', 'Hb1'], k: 1 },
  { id: 'ob2a', atom: 'Ob2', tet: ['B', 'Hb2'], k: 0 }, { id: 'ob2b', atom: 'Ob2', tet: ['B', 'Hb2'], k: 1 },
  { id: 'pdLP', atom: 'Pd', dir: [1, 0, 0] },
];

const pdNote = (t: string): NoteDef[] => [{ id: 'ox', at: 'Pd', off: [-0.9, 0, 1.4], text: t }];
const exc = { B: 'electron-deficient' as const };
const brIon = { Br: '−' };

const rx: Reaction = {
  id: 'suzuki',
  module: 'organometallic',
  netCharge: -1,
  equation: 'PhBr + 4-MeC₆H₄B(OH)₂ + HO⁻ →（Pd(PMe₃)₂ 催化）4-甲基联苯 + B(OH)₃ + Br⁻',
  view: { target: [1.2, -0.4, 1.8], dir: [1, 0.15, 0.55], dist: 24 },
  atoms,
  bonds,
  centers: { ph: ['A1', 'A2', 'A3', 'A4', 'A5', 'A6'], tol: ['T1', 'T2', 'T3', 'T4', 'T5', 'T6'] },
  lps,
  orbitals: [
    {
      id: 'oa',
      lobes: [
        { at: 'Pd', toward: 'A1', len: 1.0, w: 0.62, ph: 1 }, { at: 'Pd', toward: 'Br', len: 1.0, w: 0.62, ph: -1 },
        { at: 'A1', toward: 'Br', len: 0.55, w: 0.38, ph: 1 }, { at: 'Br', toward: 'A1', len: 0.65, w: 0.44, ph: -1 },
      ],
      nodes: [{ between: ['A1', 'Br'], f: 0.45, r: 0.6 }],
    },
    {
      id: 'tm1',
      lobes: [{ at: 'Oh', toward: 'B', len: 0.95, w: 0.55, ph: -1 }, { at: 'B', toward: 'Oh', len: 0.95, w: 0.6, ph: -1 }, { at: 'B', away: 'Oh', len: 0.95, w: 0.6, ph: 1 }],
      nodes: [{ between: ['Oh', 'B'], f: 1, r: 0.6 }],
    },
    { id: 'tm2', lobes: [{ between: ['B', 'T1'], w: 0.5, ph: 1 }, { at: 'Pd', toward: 'T1', len: 1.0, w: 0.6, ph: 1 }] },
    { id: 're', lobes: [{ between: ['Pd', 'A1'], w: 0.5, ph: 1 }, { between: ['Pd', 'T1'], w: 0.5, ph: 1 }] },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'pdLP' }, to: { bond: ['Pd', 'A1'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'a2', from: { bond: ['A1', 'Br'] }, to: { bond: ['Pd', 'Br'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'b1', from: { lp: 'ohA' }, to: { atom: 'Pd' }, side: [1, 1, 0] },
    { id: 'b2', from: { bond: ['Pd', 'Br'] }, to: { atom: 'Br' }, side: [1, 1, 0], bend: 0.45 },
    { id: 'c1', from: { lp: 'ohB' }, to: { atom: 'B' }, side: [1, 1, 0] },
    { id: 'c2', from: { bond: ['B', 'T1'] }, to: { bond: ['Pd', 'T1'] }, side: [-1, -1, 0.5], bend: 0.45 },
    { id: 'c3', from: { bond: ['Pd', 'Oh'] }, to: { atom: 'Oh' }, side: [1, 1, -1], bend: 0.45 },
    { id: 'e1', from: { bond: ['Pd', 'T1'] }, to: { bond: ['A1', 'T1'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'e2', from: { bond: ['Pd', 'A1'] }, to: { atom: 'Pd' }, side: [-1, 0, 1], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '反应物与 Pd(0) 催化剂', pos: P[0], q: { Oh: '−' }, notes: pdNote('Pd(0) · 14 e⁻'), exceptions: exc, ep: 0,
      text: '活性催化剂写作 Pd(0)L₂（L = 膦配体，此处用 PMe₃ 示意）：Pd(0) 为 d¹⁰，两个配体各提供 2 个电子，共 14 电子。底物为溴苯、4-甲苯硼酸和碱（HO⁻）。',
    },
    {
      title: '氧化加成（Oxidative addition）', pos: P[1], q: { Oh: '−' }, arrows: ['a1', 'a2'], orbs: ['oa'], notes: pdNote('Pd(0) · 14 e⁻'), exceptions: exc, ep: 0.08,
      text: 'Pd(0) 插入 C–Br 键：Pd 的 d 电子形成 Pd–C 键，C–Br 键的电子对转到 Pd–Br 键。',
      orb: 'Pd(0) 的满 d 轨道（示意）与 C–Br σ* 两端同相重叠（反馈），同时 C–Br σ 键向 Pd 的空轨道供电子；两种作用共同使 C–Br 断裂、Pd–C 与 Pd–Br 同时形成（三中心过渡态）。',
    },
    {
      title: '氧化加成过渡态（TS1‡）', ts: true, pos: P[2], bonds: { 'A1-Br': 0.5, 'Pd-A1': 0.5, 'Pd-Br': 0.5 }, lp: { pdLP: 0.4 }, q: { Oh: '−' }, arrows: ['a1', 'a2'], orbs: ['oa'], notes: pdNote('Pd(0)→Pd(II)'), ep: 0.16,
      text: 'C、Br 与 Pd 组成三中心过渡态，两个膦配体向后弯折。对芳基溴，这一步通常决速（随体系变化，待核实）。',
    },
    {
      title: '顺式 ArPd(II)(Br)L₂', pos: P[3], bonds: { 'A1-Br': 0, 'Pd-A1': 1, 'Pd-Br': 1 }, lp: { pdLP: 0 }, lpSpec: lp3Spec('Br', 'Pd'), q: { Oh: '−' }, arrows: ['b1', 'b2'], notes: pdNote('Pd(II) · 16 e⁻'), exceptions: exc, ep: 0.26,
      text: 'Pd 被氧化为 Pd(II)（d⁸，平面四边形，16 电子），Ar 与 Br 互为顺式。随后 HO⁻ 从平面上方进攻 Pd，取代 Br⁻（配体交换）。',
    },
    {
      title: '配体交换（TS2‡）', ts: true, pos: P[4], bonds: { 'Pd-Oh': 0.5, 'Pd-Br': 0.5 }, lp: { ohA: 0.4, BrL4: 0.4 }, q: { Oh: 'δ−', Br: 'δ−' }, arrows: ['b1', 'b2'], notes: pdNote('Pd(II) · 18 e⁻'), ep: 0.36,
      text: '缔合式取代：五配位的 18 电子过渡态，OH 进入、Br 离开。',
    },
    {
      title: 'ArPd(II)(OH)L₂（氧代钯中间体）', pos: P[5], bonds: { 'Pd-Oh': 1, 'Pd-Br': 0 }, lp: { ohA: 0, BrL4: 1 }, lpSpec: { ohB: { toward: 'B' }, ohC: { opp: ['Pd', 'Hh', 'B'] } }, q: brIon, arrows: ['c1'], orbs: ['tm1'], notes: pdNote('Pd(II) · 16 e⁻'), exceptions: exc, ep: 0.46,
      text: 'Pd–OH 的氧是 Lewis 碱，它的孤对电子进攻芳基硼酸中硼的空 p 轨道。',
      orb: 'O 的孤对电子（HOMO）进入硼的空 p 轨道（LUMO，节面穿过 B 核）：三配位硼是缺电子的 Lewis 酸，配位后形成四配位的硼酸盐。',
    },
    {
      title: 'O→B 配位（TS3‡）', ts: true, pos: P[6], bonds: { 'Oh-B': 0.5 }, lp: { ohB: 0.5 }, q: { Br: '−', Oh: 'δ+', B: 'δ−' }, arrows: ['c1'], orbs: ['tm1'], notes: pdNote('Pd(II) · 16 e⁻'), ep: 0.54,
      text: 'O–B 键形成，硼由平面三角形变为四面体。',
    },
    {
      title: 'Pd–O–B 加合物（Pre-transmetalation complex）', pos: P[7], bonds: { 'Oh-B': 1 }, lp: { ohB: 0 }, q: { Br: '−', Oh: '+', B: '−' }, arrows: ['c2', 'c3'], orbs: ['tm2'], notes: pdNote('Pd(II) · 16 e⁻'), exceptions: exc, ep: 0.62,
      text: '形成 Pd–O–B 桥连的加合物，硼带负电荷（“ate” 络合物），B–C 键被活化。随后甲苯基从 B 迁移到 Pd（转金属化）。',
      orb: 'B–C σ 键的电子向 Pd 的空轨道转移（示意）；四配位硼酸盐中的芳基更富电子，更容易迁移。',
    },
    {
      title: '转金属化（TS4‡）', ts: true, pos: P[8], bonds: { 'B-T1': 0.5, 'Pd-T1': 0.5, 'Pd-Oh': 0.5 }, lp: { ohD: 0.4 }, q: { Br: '−', B: 'δ−' }, arrows: ['c2', 'c3'], orbs: ['tm2'], notes: pdNote('Pd(II) · 16 e⁻'), ep: 0.72,
      text: '四中心过渡态 Pd–O–B–C：芳基–硼键断裂、芳基–钯键形成，同时 Pd–O 键断开。',
    },
    {
      title: '顺式 ArPd(II)Ar′L₂', pos: P[9], bonds: { 'B-T1': 0, 'Pd-T1': 1, 'Pd-Oh': 0 }, lp: { ohD: 1 }, lpSpec: { ohC: { tet: ['B', 'Hh'], k: 0 }, ohD: { tet: ['B', 'Hh'], k: 1 } }, q: brIon, arrows: ['e1', 'e2'], orbs: ['re'], notes: pdNote('Pd(II) · 16 e⁻'), exceptions: exc, ep: 0.82,
      text: '两个芳基都连在 Pd 上且互为顺式，B(OH)₃ 离去。只有顺式的两个基团才能发生还原消除。',
      orb: '两个 Pd–C σ 键在顺式位置上靠近，它们的成键电子可以直接组合成新的 C–C σ 键，Pd 收回一对电子。',
    },
    {
      title: '还原消除（TS5‡）', ts: true, pos: P[10], bonds: { 'Pd-A1': 0.5, 'Pd-T1': 0.5, 'A1-T1': 0.5 }, lp: { pdLP: 0.4 }, q: brIon, arrows: ['e1', 'e2'], orbs: ['re'], notes: pdNote('Pd(II)→Pd(0)'), ep: 0.9,
      text: 'C–C 键形成，两个 Pd–C 键断裂，C–Pd–C 角收小。',
    },
    {
      title: '产物与再生的 Pd(0)', pos: P[11], bonds: { 'Pd-A1': 0, 'Pd-T1': 0, 'A1-T1': 1 }, lp: { pdLP: 1 }, q: brIon, notes: pdNote('Pd(0) · 14 e⁻'), exceptions: exc, ep: 1,
      text: '得到 4-甲基联苯，Pd 回到 Pd(0)L₂（14 电子），重新进入催化循环。净反应消耗碱，生成 B(OH)₃ 与 Br⁻。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: 'Pd(0)' },
      { id: 'TS1', x: 0.16, E: 0.85, type: 'TS', label: 'OA‡' },
      { id: 'I1', x: 0.26, E: 0.3, type: 'I', label: 'Pd–Br' },
      { id: 'TS2', x: 0.36, E: 0.5, type: 'TS', label: '‡' },
      { id: 'I2', x: 0.46, E: 0.35, type: 'I', label: 'Pd–OH' },
      { id: 'TS3', x: 0.54, E: 0.45, type: 'TS', label: '‡' },
      { id: 'I3', x: 0.62, E: 0.32, type: 'I', label: 'Pd–O–B' },
      { id: 'TS4', x: 0.72, E: 0.62, type: 'TS', label: 'TM‡' },
      { id: 'I4', x: 0.82, E: 0.25, type: 'I', label: 'Pd(Ar)₂' },
      { id: 'TS5', x: 0.9, E: 0.45, type: 'TS', label: 'RE‡' },
      { id: 'P', x: 1, E: 0, type: 'P', label: '产物' },
    ],
  },
  cycle: {
    title: '催化循环（Catalytic cycle）',
    nodes: [
      { id: 'pd0', label: 'Pd(0)L₂', ox: 'Pd(0)', e: 14, ep: 0 },
      { id: 'oa', label: 'ArPd(Br)L₂', ox: 'Pd(II)', e: 16, ep: 0.26 },
      { id: 'oh', label: 'ArPd(OH)L₂', ox: 'Pd(II)', e: 16, ep: 0.46 },
      { id: 'ob', label: 'Pd–O–B 加合物', ox: 'Pd(II)', e: 16, ep: 0.62 },
      { id: 'tm', label: 'ArPdAr′L₂', ox: 'Pd(II)', e: 16, ep: 0.82 },
    ],
    steps: ['氧化加成', '配体交换', 'O→B 配位', '转金属化', '还原消除'],
  },
  factors: [
    {
      id: 'halide', label: '卤代芳烃（Aryl halide）', def: 1,
      options: [
        { label: 'ArI', dE: { TS1: -0.15 }, text: 'C–I 最弱，氧化加成最快；此时决速步可能变为转金属化。' },
        { label: 'ArBr（本例）', text: 'ArBr：常用底物，氧化加成较快。' },
        { label: 'ArCl', dE: { TS1: 0.25 }, text: 'C–Cl 强，氧化加成慢，需要富电子、大位阻的膦配体或 NHC 配体。' },
        { label: 'ArOTf', dE: { TS1: -0.05 }, text: '芳基三氟甲磺酸酯也能发生氧化加成，活性大致介于 ArI 与 ArBr 之间（随配体变化）。' },
      ],
    },
    {
      id: 'base', label: '碱（Base）', def: 0,
      options: [
        { label: 'HO⁻ / K₂CO₃ 水溶液（本例）', text: '碱把 Pd–Br 转为 Pd–OH（或把硼酸活化为硼酸盐），使转金属化可以进行。' },
        { label: '无碱', dE: { TS3: 0.3, TS4: 0.4 }, text: '没有碱时，硼酸的芳基几乎不能转移到 Pd 上，转金属化极慢，偶联基本不发生。' },
      ],
    },
    {
      id: 'ligand', label: '配体（Ligand）', def: 0,
      options: [
        { label: 'PMe₃ / PPh₃（本例示意）', text: '普通三芳基或三烷基膦。' },
        { label: '大位阻富电子膦（SPhos、P(t-Bu)₃）', dE: { TS1: -0.15, TS5: -0.1 }, text: '富电子配体使 Pd 更容易给出电子，加快氧化加成；大位阻促进还原消除，并有利于生成更活泼的单膦 Pd(0)L。' },
      ],
    },
  ],
  caveats: [
    '存在争议：转金属化的路径有两种主要观点：“氧代钯路径”（Pd–OH 与 ArB(OH)₂ 反应，本动画）和“硼酸盐路径”（ArB(OH)₃⁻ 与 Pd–X 反应）。动力学研究支持前者在常见水相碱性条件下占优，但具体路径随条件变化。',
    '实际活性物种常为单膦 Pd(0)L（12 电子）。氧化加成先得到顺式产物，常异构为反式，转金属化后还需回到顺式才能还原消除；图中省略了顺反异构，直接使用顺式配合物。',
    '为减少原子数，用 PMe₃ 代替 PPh₃，用 HO⁻ 代表碱。Pd 的 d 轨道只作示意；Lewis 形式电荷不用于 Pd，图中只标注氧化态和价电子数。',
    '图中顺式 L₂Pd 体系较拥挤：配体与芳环的取向只为避免原子重叠而选取，属示意；转金属化前后几帧中个别非键 H···H 距离仍短于范德华距离。',
    '决速步随卤素、配体和碱变化：对 ArBr、ArCl 常为氧化加成，对 ArI 可能是转金属化（待核实）。',
  ],
};
export default rx;
