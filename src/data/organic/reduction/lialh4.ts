import type { ArrowDef, AtomDef, BondDef, Keyframe, LpDef, LpMode, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { bent, tet3, vadd, vdot, vfrom, vlen, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, RING, addH, lerpPos, relax as relaxAll } from '../helpers.ts';

type Pos = Record<string, Vec3>;
type Path = 'ester' | 'amide';
const Y: Vec3 = [0, 1, 0];

/*
 * Benzene ring in the xz plane (normal +y), ipso C1 on +x, carbonyl C7 further out on +x, O1 toward +z, X (OEt or
 * NMe2) toward −z. Hydride donors: AlH4− "A" (first H−) and AlH4− "B" (second H−), both from the +y face along
 * the Bürgi–Dunitz direction; Li+ is omitted. H− transfer is drawn four-centred (Al–H → C, C=O π → O–Al), so the
 * alkoxide ends up as an aluminate. Ester: the aluminate expels EtO− → PhCHO → second H− → PhCH2O–AlH3−.
 * Amide: the N lone pair expels O–AlH3 (O−) → iminium → second H− → PhCH2NMe2.
 */
/* relax heavy atoms only: the fixed ring hydrogens are taken out and put back unchanged */
const RING_H = ['H2', 'H3', 'H4', 'H5', 'H6'];
const relax = (p: Record<string, Vec3>, b: DistC[], o: Parameters<typeof relaxAll>[2]) => {
  const heavyOnly = Object.fromEntries(Object.entries(p).filter(([k]) => !RING_H.includes(k)));
  const out = relaxAll(heavyOnly, b, o);
  RING_H.forEach((k) => p[k] && (out[k] = p[k]));
  return out;
};
const ringP: Pos = {};
for (let k = 1; k <= 6; k++) ringP['C' + k] = RING.Cp(k);
for (let k = 2; k <= 6; k++) ringP['H' + k] = vfrom(RING.Cp(k), RING.rh(k), 1.08);
const C7_0 = vfrom(ringP.C1, [1, 0, 0], 1.49);
const tri = (A: Vec3, a: number, B: Vec3, b: number, hint: Vec3): Vec3 => {
  const d = vlen(vsub(B, A));
  const u = vnorm(vsub(B, A));
  const x = (d * d + a * a - b * b) / (2 * d);
  const w = vnorm(vsub(hint, vmul(u, vdot(hint, u))));
  return vadd(vadd(A, vmul(u, x)), vmul(w, Math.sqrt(Math.max(0, a * a - x * x))));
};
/* Al hydrogens: 4 ids → the first along `axis`, the other three tetrahedral; 3 ids → tetrahedral (or trigonal if
   planar) around `axis`. The roll about the axis is chosen to match the previous placement of the same ids. */
let alMemo: Record<string, Vec3> = {};
const alH = (Al: Vec3, axis: Vec3, ids: string[], planar = false): Pos => {
  const o: Pos = {};
  const four = ids.length === 4;
  const rest = four ? ids.slice(1) : ids;
  const base = four ? vmul(axis, -1) : axis;
  let best: Vec3[] = [];
  let bs = -Infinity;
  for (let r = 0; r < 360; r += 5) {
    const t = tet3(base, Y, r).map((d) => (planar && !four ? vnorm(vsub(d, vmul(axis, vdot(d, axis)))) : d));
    const sc = t.reduce((acc, d, i) => acc + (alMemo[rest[i]] ? vdot(d, alMemo[rest[i]]) : 0), 0) - r * 1e-6;
    if (sc > bs) [bs, best] = [sc, t];
  }
  if (four) o[ids[0]] = vfrom(Al, axis, 1.58);
  best.forEach((d, i) => {
    o[rest[i]] = vfrom(Al, d, 1.58);
    alMemo[rest[i]] = d;
  });
  return o;
};

function build(path: Path) {
  alMemo = {};
  const X = path === 'ester' ? 'O2' : 'N';
  const sub = path === 'ester' ? ['Ce1', 'Ce2'] : ['Cn1', 'Cn2'];
  const fixed = Object.keys(ringP).filter((k) => k[0] === 'C');
  const memo: Record<string, Vec3> = {};
  const hsX: Record<string, string[]> = path === 'ester' ? { Ce1: ['He1', 'He2'], Ce2: ['He3', 'He4', 'He5'] } : { Cn1: ['Hn1', 'Hn2', 'Hn3'], Cn2: ['Hn4', 'Hn5', 'Hn6'] };
  const xB = (s: 'R' | 'T' | 'A' | 'P'): DistC[] => {
    /* bonds of the X substituent; s: R reactant, T tetrahedral, A aldehyde/iminium stage, P product */
    if (path === 'ester') {
      const b: DistC[] = [['O2', 'Ce1', 1.45], ['Ce1', 'Ce2', 1.52]];
      if (s === 'R') b.push(['C7', 'O2', 1.34]);
      if (s === 'T') b.push(['C7', 'O2', 1.43]);
      return b;
    }
    const b: DistC[] = [['N', 'Cn1', 1.46], ['N', 'Cn2', 1.46]];
    b.push(['C7', 'N', s === 'R' ? 1.36 : s === 'T' ? 1.47 : s === 'A' ? 1.29 : 1.47]);
    return b;
  };
  const coreB = (s: 'R' | 'T' | 'A' | 'P'): DistC[] => {
    const b: DistC[] = [['C1', 'C7', 1.49], ...xB(s)];
    if (path === 'ester') b.push(['C7', 'O1', s === 'R' || s === 'A' ? 1.22 : 1.42]);
    else if (s !== 'A' && s !== 'P') b.push(['C7', 'O1', s === 'R' ? 1.23 : 1.42]);
    return b;
  };
  /* reactant guess: planar acyl group in the ring plane */
  const g0: Pos = { ...ringP, C7: C7_0, O1: vfrom(C7_0, [0.5, 0, 0.866], 1.22), [X]: vfrom(C7_0, [0.5, 0, -0.866], 1.35) };
  g0[sub[0]] = vfrom(g0[X], [1, 0, path === 'ester' ? 0 : -0.3], 1.45);
  g0[sub[1]] = path === 'ester' ? vfrom(g0[sub[0]], [0.3, 0, -1], 1.52) : vfrom(g0[X], [-0.5, 0, -0.866], 1.46);
  /* tertiary benzamides are twisted: rotate the acyl group about C1–C7 (x axis) for the amide */
  const TW = path === 'amide' ? 70 : 0;
  const rx = (v: Vec3, c: Vec3): Vec3 => {
    const a = (TW * Math.PI) / 180;
    const d = vsub(v, c);
    return vadd(c, [d[0], d[1] * Math.cos(a) - d[2] * Math.sin(a), d[1] * Math.sin(a) + d[2] * Math.cos(a)]);
  };
  for (const k of ['O1', X, ...sub]) g0[k] = rx(g0[k], C7_0);
  const Yp: Vec3 = vsub(rx(vadd(C7_0, Y), C7_0), C7_0);
  const plane = (p: Pos) => Object.fromEntries(Object.entries(p).map(([k, v]) => [k, fixed.includes(k) || RING_H.includes(k) ? v : vsub(v, vmul(Yp, 0.8 * vdot(vsub(v, C7_0), Yp)))]));
  const R = relax(g0, coreB('R'), { fixed, iters: 1500, rep: 2.4 });
  const uCO = vnorm(vsub(R.O1, R.C7));
  const dAtt = bent(uCO, Yp, 107);
  /* tetrahedral intermediate: C7 pyramidal, H from +y */
  const tG: Pos = { ...R, O1: vadd(R.O1, vmul(Yp, -0.35)), [X]: vadd(R[X], vmul(Yp, -0.35)) };
  const T = relax(tG, coreB('T'), { fixed, iters: 1500, rep: 2.4 });
  /* aldehyde / iminium: planar again; for the ester the OEt has left, the H takes its in-plane slot */
  const aG: Pos = plane({ ...T });
  if (path === 'ester') {
    const away = vnorm(vadd(vsub(T.O2, T.C7), [0, 0.6, 0]));
    aG.O2 = vfrom(T.O2, away, 1.6);
    aG.Ce1 = vadd(T.Ce1, vmul(away, 1.6));
    aG.Ce2 = vadd(T.Ce2, vmul(away, 1.6));
  } else aG.O1 = vfrom(T.C7, vsub(T.O1, T.C7), 2.9);
  const A = relax(aG, coreB('A'), { fixed, iters: 1500, rep: 2.4 });
  const pG: Pos = { ...A, O1: path === 'ester' ? vadd(A.O1, vmul(Yp, -0.35)) : A.O1, [X]: path === 'ester' ? A[X] : vadd(A[X], vmul(Yp, -0.35)) };
  const P = relax(pG, coreB('P'), { fixed, iters: 1500, rep: 2.4 });

  /* hydrogens: C7 gets HA (k ≥ 2) and HB (k = 6) */
  const addAll = (p: Pos, s: 'R' | 'T' | 'A' | 'P', c7: string[]): Pos => {
    const hs: Record<string, string[]> = { ...hsX };
    if (c7.length) hs.C7 = c7;
    return addH(p, coreB(s).map(([a, b]) => [a, b] as [string, string]), hs, memo);
  };
  memo.HA = dAtt;
  memo.HB = dAtt;
  const F: Pos[] = [];
  /* Al units */
  const AlA_far = vfrom(R.C7, dAtt, 2.75 + 1.58);
  const AlB_park: Vec3 = vadd(R.C7, [4.2, 3.0, 4.0]);
  const alB0 = { AlB: AlB_park, ...alH(AlB_park, [0, -1, 0], ['HB', 'Hb2', 'Hb3', 'Hb4']) };
  F[0] = { ...addAll(R, 'R', []), AlA: AlA_far, ...alH(AlA_far, vmul(dAtt, -1), ['HA', 'Ha2', 'Ha3', 'Ha4']), ...alB0 };
  /* k2: aluminate on O1 (Al–O 1.85, AlH3 pointing away) */
  const T2 = addAll(T, 'T', ['HA']);
  const AlA_T = vfrom(T.O1, vnorm(vadd(vadd(vsub(T.O1, T.C7), vmul(Yp, 1.2)), [0.7, 0, 0])), 1.85);
  F[2] = { ...T2, AlA: AlA_T, ...alH(AlA_T, vnorm(vsub(AlA_T, T.O1)), ['Ha2', 'Ha3', 'Ha4']), ...alB0 };
  /* k4: aldehyde (ester) / iminium (amide) */
  const A4 = addAll(A, 'A', ['HA']);
  if (path === 'ester') {
    const AlA_A = vfrom(A.O1, vnorm(vadd(vadd(vsub(A.O1, A.C7), vmul(Yp, -1.1)), [-0.6, 0, 0])), 3.9);
    F[4] = { ...A4, AlA: AlA_A, ...alH(AlA_A, vnorm(vsub(AlA_A, A.O1)), ['Ha2', 'Ha3', 'Ha4'], true), ...alB0 };
  } else {
    const AlA_A = vfrom(A.O1, vnorm(vadd(vsub(A.O1, A.C7), vmul(Yp, 0.8))), 1.85);
    F[4] = { ...A4, AlA: AlA_A, ...alH(AlA_A, vnorm(vsub(AlA_A, A.O1)), ['Ha2', 'Ha3', 'Ha4']), ...alB0 };
  }
  /* second hydride: AlB comes in over the +y face; k5 = TS3 built below; k6 product */
  const dAtt2 = bent(vnorm(vsub(path === 'ester' ? A.O1 : A.N, A.C7)), Yp, path === 'ester' ? 107 : 98);
  const P6 = addAll(P, 'P', ['HA', 'HB']);
  let AlB_P: Vec3;
  if (path === 'ester') {
    AlB_P = vfrom(P.O1, vnorm(vadd(vadd(vsub(P.O1, P.C7), vmul(Yp, 1.2)), [0.7, 0, 0])), 1.85);
    F[6] = { ...P6, AlA: F[4].AlA, Ha2: F[4].Ha2, Ha3: F[4].Ha3, Ha4: F[4].Ha4, AlB: AlB_P, ...alH(AlB_P, vnorm(vsub(AlB_P, P.O1)), ['Hb2', 'Hb3', 'Hb4']) };
  } else {
    AlB_P = vfrom(P6.HB, dAtt2, 2.9);
    F[6] = { ...P6, AlA: F[4].AlA, Ha2: F[4].Ha2, Ha3: F[4].Ha3, Ha4: F[4].Ha4, AlB: AlB_P, ...alH(AlB_P, dAtt2, ['Hb2', 'Hb3', 'Hb4'], true) };
  }
  /* k4 → the incoming AlB4− sits above C7 in k4 already (so k4→k5 is short) */
  const AlB_near = vfrom(A.C7, dAtt2, 3.0 + 1.58);
  F[4] = { ...F[4], AlB: AlB_near, ...alH(AlB_near, vmul(dAtt2, -1), ['HB', 'Hb2', 'Hb3', 'Hb4']) };
  F[4].HB = vfrom(A.C7, dAtt2, 3.0);
  /* transition states */
  F[1] = lerpPos(F[0], F[2], 0.5);
  F[1].HA = vfrom(F[1].C7, dAtt, 1.5);
  F[1].AlA = tri(F[1].HA, 1.75, F[1].O1, 2.15, vadd(vadd(dAtt, Yp), path === 'amide' ? [0.5, 0, 0.5] : [0, 0, 0]));
  Object.assign(F[1], alH(F[1].AlA, vnorm(vsub(F[1].AlA, vlerp(F[1].HA, F[1].O1, 0.5))), ['Ha2', 'Ha3', 'Ha4']));
  F[3] = lerpPos(F[2], F[4], 0.5);
  F[3].HA = vfrom(F[3].C7, vsub(F[3].HA, F[3].C7), 1.09);
  F[5] = lerpPos(F[4], F[6], 0.5);
  F[5].HB = vfrom(F[5].C7, dAtt2, 1.5);
  F[5].HA = vfrom(F[5].C7, vsub(F[5].HA, F[5].C7), 1.09);
  if (path === 'ester') {
    F[5].AlB = tri(F[5].HB, 1.75, F[5].O1, 2.15, vadd(dAtt2, Yp));
    Object.assign(F[5], alH(F[5].AlB, vnorm(vsub(F[5].AlB, vlerp(F[5].HB, F[5].O1, 0.5))), ['Hb2', 'Hb3', 'Hb4']));
  } else {
    F[5].AlB = vfrom(F[5].HB, dAtt2, 1.75);
    Object.assign(F[5], alH(F[5].AlB, dAtt2, ['Hb2', 'Hb3', 'Hb4']));
  }
  return F;
}

function body(path: Path): Partial<ReactionBody> {
  const F = build(path);
  const ester = path === 'ester';
  const X = ester ? 'O2' : 'N';
  const atoms: AtomDef[] = [
    ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7'].map((id) => ({ id, el: 'C' })), ...['H2', 'H3', 'H4', 'H5', 'H6'].map((id) => ({ id, el: 'H' })),
    { id: 'O1', el: 'O' },
    ...(ester
      ? [{ id: 'O2', el: 'O' }, { id: 'Ce1', el: 'C' }, { id: 'Ce2', el: 'C' }, ...['He1', 'He2', 'He3', 'He4', 'He5'].map((id) => ({ id, el: 'H' }))]
      : [{ id: 'N', el: 'N' }, { id: 'Cn1', el: 'C' }, { id: 'Cn2', el: 'C' }, ...['Hn1', 'Hn2', 'Hn3', 'Hn4', 'Hn5', 'Hn6'].map((id) => ({ id, el: 'H' }))]),
    { id: 'AlA', el: 'Al', lab: 'Al' }, ...['HA', 'Ha2', 'Ha3', 'Ha4'].map((id) => ({ id, el: 'H' })),
    { id: 'AlB', el: 'Al', lab: 'Al' }, ...['HB', 'Hb2', 'Hb3', 'Hb4'].map((id) => ({ id, el: 'H' })),
  ];
  const hb = (C: string, ids: string[]) => ids.map((h) => ({ a: C, b: h, o: 1 }));
  const bonds: BondDef[] = [
    ...RING.ringBonds([2, 1, 2, 1, 2, 1]), ...[2, 3, 4, 5, 6].map((k) => ({ a: 'C' + k, b: 'H' + k, o: 1 })),
    { a: 'C1', b: 'C7', o: 1 }, { a: 'C7', b: 'O1', o: 2, ref: 'C1' }, { a: 'C7', b: X, o: 1 },
    ...(ester
      ? [{ a: 'O2', b: 'Ce1', o: 1 }, { a: 'Ce1', b: 'Ce2', o: 1 }, ...hb('Ce1', ['He1', 'He2']), ...hb('Ce2', ['He3', 'He4', 'He5'])]
      : [{ a: 'N', b: 'Cn1', o: 1 }, { a: 'N', b: 'Cn2', o: 1 }, ...hb('Cn1', ['Hn1', 'Hn2', 'Hn3']), ...hb('Cn2', ['Hn4', 'Hn5', 'Hn6'])]),
    ...hb('AlA', ['HA', 'Ha2', 'Ha3', 'Ha4']), ...hb('AlB', ['HB', 'Hb2', 'Hb3', 'Hb4']),
    { a: 'C7', b: 'HA', o: 0 }, { a: 'C7', b: 'HB', o: 0 }, { a: 'O1', b: 'AlA', o: 0 }, { a: 'O1', b: 'AlB', o: 0 },
  ];
  const lps: LpDef[] = [
    { id: 'o1', atom: 'O1', away: 'C7', ang: 60, az: 90, ref: 'C1' }, { id: 'o2', atom: 'O1', away: 'C7', ang: 60, az: 270, ref: 'C1' },
    { id: 'o3', atom: 'O1', away: 'AlA', ang: 0, on: 0 },
    ...(ester
      ? [{ id: 'x1', atom: 'O2', tet: ['C7', 'Ce1'] as [string, string], k: 0 as const }, { id: 'x2', atom: 'O2', tet: ['C7', 'Ce1'] as [string, string], k: 1 as const }, { id: 'x3', atom: 'O2', away: 'Ce1', ang: 0, on: 0 }]
      : [{ id: 'nL', atom: 'N', perp: ['Cn1', 'Cn2'] as [string, string] }]),
  ];
  const arrows: ArrowDef[] = [
    { id: 'a1', from: { bond: ['AlA', 'HA'] }, to: { bond: ['C7', 'HA'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'a2', from: { bond: ['C7', 'O1'] }, to: { bond: ['O1', 'AlA'] }, side: [1, 0, 0], bend: 0.45 },
    ...(ester
      ? [
          { id: 'b1', from: { bond: ['O1', 'AlA'] }, to: { bond: ['C7', 'O1'] }, side: [1, 0, 0], bend: 0.45 } as ArrowDef,
          { id: 'b2', from: { bond: ['C7', 'O2'] }, to: { atom: 'O2' }, side: [1, 0, 0], bend: 0.45 } as ArrowDef,
          { id: 'c2', from: { bond: ['C7', 'O1'] }, to: { bond: ['O1', 'AlB'] }, side: [1, 0, 0], bend: 0.45 } as ArrowDef,
        ]
      : [
          { id: 'b1', from: { lp: 'nL' }, to: { bond: ['C7', 'N'] }, side: [0, 1, 0] } as ArrowDef,
          { id: 'b2', from: { bond: ['C7', 'O1'] }, to: { atom: 'O1' }, side: [1, 0, 0], bend: 0.45 } as ArrowDef,
          { id: 'c2', from: { bond: ['C7', 'N'] }, to: { atom: 'N' }, side: [1, 0, 0], bend: 0.45 } as ArrowDef,
        ]),
    { id: 'c1', from: { bond: ['AlB', 'HB'] }, to: { bond: ['C7', 'HB'] }, side: [1, 0, 0], bend: 0.45 },
  ];
  const tet: Record<string, LpMode> = { o1: { tet: ['C7', 'AlA'], k: 0 }, o2: { tet: ['C7', 'AlA'], k: 1 } };
  const ald: Record<string, LpMode> = { o1: { away: 'C7', ang: 60, az: 90, ref: 'C1' }, o2: { away: 'C7', ang: 60, az: 270, ref: 'C1' } };
  const etO: Record<string, LpMode> = { x1: { away: 'Ce1', ang: 70.5, az: 0 }, x2: { away: 'Ce1', ang: 70.5, az: 120 }, x3: { away: 'Ce1', ang: 70.5, az: 240 } };
  const prodB: Record<string, LpMode> = { o1: { tet: ['C7', 'AlB'], k: 0 }, o2: { tet: ['C7', 'AlB'], k: 1 } };
  const oAl: Record<string, LpMode> = { o1: { away: 'AlA', ang: 70.5, az: 0 }, o2: { away: 'AlA', ang: 70.5, az: 120 }, o3: { away: 'AlA', ang: 70.5, az: 240 } };
  const nAm: Record<string, LpMode> = { nL: { opp: ['C7', 'Cn1', 'Cn2'] } };
  const keyframes: Keyframe[] = ester
    ? [
        { title: '苯甲酸乙酯 + AlH₄⁻', pos: F[0], q: { AlA: '−', AlB: '−' }, arrows: ['a1', 'a2'], orbs: ['lumo'], ep: 0, text: 'LiAlH₄ 的 Al–H 键极性比 B–H 大，是更强的负氢供体，能还原酯。负氢沿约 107° 进攻酯羰基碳（Li⁺ 未画出）。', orb: 'Al–H σ（HOMO）与酯 C=O π*（LUMO）重叠；酯的 π* 因 OEt 的给电子共轭而较高，所以需要 LiAlH₄ 这样强的负氢试剂（定性示意）。' },
        { title: '过渡态 1（TS1‡，第一次负氢转移，决速）', ts: true, pos: F[1], bonds: { 'AlA-HA': 0.5, 'C7-HA': 0.5, 'C7-O1': 1.5, 'O1-AlA': 0.5 }, q: { AlA: 'δ−', AlB: '−' }, arrows: ['a1', 'a2'], orbs: ['lumo'], ep: 0.15, text: '四中心过渡态：H 转移到 C 上，同时羰基 O 与 Al 成键（图中这样表示 Al 对 O 的配位）。' },
        { title: '四面体中间体（铝酸盐）', pos: F[2], bonds: { 'AlA-HA': 0, 'C7-HA': 1, 'C7-O1': 1, 'O1-AlA': 1 }, lpSpec: tet, q: { AlA: '−', AlB: '−' }, arrows: ['b1', 'b2'], ep: 0.3, text: '酯的四面体中间体带有好的离去基团 EtO⁻：O 上的电子回推，C=O 重新形成，EtO⁻ 离去。' },
        { title: '过渡态 2（TS2‡，EtO⁻ 离去）', ts: true, pos: F[3], bonds: { 'O1-AlA': 0.5, 'C7-O1': 1.5, 'C7-O2': 0.5 }, lp: { x3: 0.5 }, lpSpec: tet, q: { AlB: '−', O2: 'δ−' }, exceptions: {}, arrows: ['b1', 'b2'], ep: 0.42, text: '四面体中间体塌缩。' },
        { title: '苯甲醛 + EtO⁻ + AlH₃', pos: F[4], bonds: { 'O1-AlA': 0, 'C7-O1': 2, 'C7-O2': 0 }, lp: { x3: 1 }, lpSpec: { ...ald, ...etO }, q: { O2: '−', AlB: '−' }, arrows: ['c1', 'c2'], ep: 0.54, text: '生成的醛比原来的酯更容易被还原（羰基没有 OR 给电子），所以无法停在醛这一步，立即被第二个负氢还原。' },
        { title: '过渡态 3（TS3‡，第二次负氢转移）', ts: true, pos: F[5], bonds: { 'AlB-HB': 0.5, 'C7-HB': 0.5, 'C7-O1': 1.5, 'O1-AlB': 0.5 }, lpSpec: { ...etO }, q: { O2: '−', AlB: 'δ−' }, arrows: ['c1', 'c2'], ep: 0.68, text: '与第一步相同的负氢转移。' },
        { title: '苄氧基铝酸盐（水解前）', pos: F[6], bonds: { 'AlB-HB': 0, 'C7-HB': 1, 'C7-O1': 1, 'O1-AlB': 1 }, lpSpec: { ...prodB, ...etO }, q: { O2: '−', AlB: '−' }, ep: 1, text: '酸性水溶液后处理（H₃O⁺）水解 O–Al 键，得到苄醇和乙醇。一分子酯消耗两个负氢。' },
      ]
    : [
        { title: 'N,N-二甲基苯甲酰胺 + AlH₄⁻', pos: F[0], q: { AlA: '−', AlB: '−' }, arrows: ['a1', 'a2'], orbs: ['lumo'], ep: 0, text: '酰胺是最难还原的羰基化合物之一（N 的孤对电子与 C=O 共轭），LiAlH₄ 可以还原它。', orb: 'Al–H σ（HOMO）与酰胺 C=O π*（LUMO）重叠；N 的强给电子共轭使 π* 很高，反应需要加热（定性示意）。' },
        { title: '过渡态 1（TS1‡，负氢转移，决速）', ts: true, pos: F[1], bonds: { 'AlA-HA': 0.5, 'C7-HA': 0.5, 'C7-O1': 1.5, 'O1-AlA': 0.5 }, q: { AlA: 'δ−', AlB: '−' }, arrows: ['a1', 'a2'], orbs: ['lumo'], ep: 0.15, text: '四中心过渡态：H 转移到 C 上，O 与 Al 成键。' },
        { title: '四面体中间体（铝酸盐）', pos: F[2], bonds: { 'AlA-HA': 0, 'C7-HA': 1, 'C7-O1': 1, 'O1-AlA': 1 }, lpSpec: { ...tet, ...nAm }, q: { AlA: '−', AlB: '−' }, arrows: ['b1', 'b2'], ep: 0.3, text: '与酯不同：Me₂N⁻ 是极差的离去基团，而 O 与 Al 相连后变成好的离去基团。于是 N 的孤对电子推出 O–Al。' },
        { title: '过渡态 2（TS2‡，O–Al 离去）', ts: true, pos: F[3], bonds: { 'C7-O1': 0.5, 'C7-N': 1.5 }, lp: { nL: 0.5, o3: 0.5 }, lpSpec: { ...tet, ...nAm }, q: { AlA: '−', AlB: '−', N: 'δ+', O1: 'δ−' }, arrows: ['b1', 'b2'], ep: 0.44, text: 'C–O 键断裂，C=N⁺ 形成。' },
        { title: '亚胺正离子 + [H₃Al–O]²⁻', pos: F[4], bonds: { 'C7-O1': 0, 'C7-N': 2 }, lp: { nL: 0, o3: 1 }, lpSpec: oAl, q: { N: '+', O1: '−', AlA: '−', AlB: '−' }, arrows: ['c1', 'c2'], ep: 0.56, text: '亚胺正离子（Iminium）比原来的酰胺活泼得多，立即接受第二个负氢。' },
        { title: '过渡态 3（TS3‡，第二次负氢转移）', ts: true, pos: F[5], bonds: { 'AlB-HB': 0.5, 'C7-HB': 0.5, 'C7-N': 1.5 }, lp: { nL: 0.5 }, lpSpec: oAl, q: { N: 'δ+', O1: '−', AlA: '−', AlB: 'δ−' }, arrows: ['c1', 'c2'], ep: 0.7, text: '负氢加到 C=N⁺ 的碳上，N 恢复孤对电子。' },
        { title: 'N,N-二甲基苄胺 + AlH₃', pos: F[6], bonds: { 'AlB-HB': 0, 'C7-HB': 1, 'C7-N': 1 }, lp: { nL: 1 }, lpSpec: { ...oAl, nL: { opp: ['C7', 'Cn1', 'Cn2'] } }, q: { O1: '−', AlA: '−' }, exceptions: {}, ep: 1, text: '羰基 O 被完全除去，C=O 变成 CH₂：酰胺被还原为胺（而不是醇）。' },
      ];
  const lumo = {
    id: 'lumo',
    lobes: [
      { between: ['AlA', 'HA'] as [string, string], w: 0.42, ph: 1 as const }, { at: 'C7', toward: 'HA', len: 1.0, w: 0.58, ph: 1 as const }, { at: 'C7', away: 'HA', len: 0.8, w: 0.5, ph: -1 as const },
      { at: 'O1', par: ['C7', 'HA'] as [string, string], len: 0.65, w: 0.44, ph: -1 as const }, { at: 'O1', par: ['HA', 'C7'] as [string, string], len: 0.65, w: 0.44, ph: 1 as const },
    ],
    nodes: [{ between: ['C7', 'O1'] as [string, string], f: 0.45, r: 0.45 }],
  };
  return {
    equation: ester ? '苯甲酸乙酯 + LiAlH₄ →（Et₂O；H₃O⁺ 后处理）苄醇 + 乙醇（图中 Li⁺ 未画出）' : 'N,N-二甲基苯甲酰胺 + LiAlH₄ →（THF，加热；后处理）N,N-二甲基苄胺',
    netCharge: -2,
    view: { target: [2.6, 1.0, 0], dir: [0.1, 0.62, 0.78], dist: 18 },
    atoms, bonds, centers: { ring: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'] }, lps, orbitals: [lumo], arrows, keyframes,
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.6, type: 'R', label: ester ? '酯 + AlH₄⁻' : '酰胺 + AlH₄⁻' },
        { id: 'TS1', x: 0.15, E: ester ? 0.85 : 0.9, type: 'TS', label: 'TS1‡（决速）' },
        { id: 'I1', x: 0.3, E: 0.35, type: 'I', label: '四面体中间体' },
        { id: 'TS2', x: ester ? 0.42 : 0.44, E: ester ? 0.52 : 0.62, type: 'TS', label: 'TS2‡' },
        { id: 'I2', x: ester ? 0.54 : 0.56, E: ester ? 0.42 : 0.5, type: 'I', label: ester ? '醛' : '亚胺正离子' },
        { id: 'TS3', x: ester ? 0.68 : 0.7, E: 0.6, type: 'TS', label: 'TS3‡' },
        { id: 'P', x: 1, E: 0.08, type: 'P', label: ester ? '醇盐' : '胺' },
      ],
    },
    caveats: [
      'Li⁺ 未画出；Al 对羰基 O 的配位用四中心过渡态和 O–Al 键表示。',
      ester ? 'EtO⁻ 实际会与 AlH₃ 结合；后处理（水解 O–Al）只在说明中描述。' : '离去的 O 实际以 Li / Al 的氧化物 / 氢氧化物形式存在，图中画成 [H₃Al–O]²⁻。',
    ],
  };
}

const EST = body('ester');
const rx: Reaction = {
  id: 'lialh4',
  module: 'reduction',
  ...(EST as ReactionBody),
  factors: [
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '酯（本例）', variant: '', text: '四面体中间体排出 EtO⁻，生成的醛被继续还原：酯 → 伯醇。' },
        { label: '叔酰胺', variant: 'amide', text: '四面体中间体排出 O（与 Al 相连），经亚胺正离子：酰胺 → 胺。' },
      ],
    },
    {
      id: 'reag', label: '负氢试剂（Hydride reagent）', def: 0,
      options: [
        { label: 'LiAlH₄（本例）', text: '强负氢供体，还原酯、酰胺、羧酸、腈等；遇水剧烈放 H₂，须在无水醚中使用。' },
        { label: 'NaBH₄', dE: { TS1: 0.3 }, text: '一般不还原酯和酰胺（示意）。', jump: 'nabh4' },
        { label: 'DIBAL-H（−78 °C）', text: '低温下四面体中间体稳定、不塌缩，后处理得到醛。', jump: 'dibal' },
      ],
    },
  ],
  variantFactor: 'sub',
  variants: { amide: body('amide') },
};
export default rx;
