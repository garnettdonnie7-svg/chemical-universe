import type { AtomDef, BondDef, Keyframe, LpDef, LpMode, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill1, fill2, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, addH, relax } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Robinson annulation of 2-methylcyclohexanone with methyl vinyl ketone (KOH / EtOH, drawn with EtO⁻ / EtOH),
 * shown in two stages (variants):
 *  '' Michael addition: the more substituted (thermodynamic) enolate C1=C2–O1⁻ attacks the β-carbon Ca of MVK from
 *     the axial face of C2; the MVK enolate is C-protonated by EtOH → 2-methyl-2-(3-oxobutyl)cyclohexanone.
 *  'aldol' intramolecular aldol condensation: EtO⁻ removes H from the side-chain CH3 (Cd); the enolate closes the
 *     six-membered ring on the ring carbonyl C1; O-protonation; second deprotonation at Cd; E1cB loss of HO⁻ →
 *     4a-methyl-4,4a,5,6,7,8-hexahydronaphthalen-2(3H)-one.
 * Built with the ring in the xy plane (z up) and rotated at the end so that y is up: (x, y, z) -> (x, z, -y).
 */
const SB = -55;
const rot = (v: Vec3): Vec3 => [v[0], v[2], -v[1]];
const RING = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'];
const seed: Pos = {};
RING.forEach((k, i) => {
  const a = i * 60 * D2R;
  seed[k] = [1.45 * Math.cos(a), 1.45 * Math.sin(a), i % 2 ? -0.25 : 0.25];
});
seed.O1 = vfrom(seed.C1, [1, 0, 0], 1.22);
seed.Cme = vfrom(seed.C2, vnorm(vadd(vmul(vnorm([seed.C2[0], seed.C2[1], 0]), 0.94), [0, 0, 0.33])), 1.53);
const CCr: DistC[] = [['C3', 'C4', 1.53], ['C4', 'C5', 1.53], ['C5', 'C6', 1.53], ['C2', 'Cme', 1.53]];
const pairs = (b: DistC[]) => b.map(([a, c]) => [a, c] as [string, string]);
const RING_H: Record<string, string[]> = { C3: ['H3a', 'H3b'], C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'], C6: ['H6a', 'H6b'], Cme: ['Hm1', 'Hm2', 'Hm3'] };
const toY = (F: Pos[]) => F.map((f) => Object.fromEntries(Object.entries(f).map(([k, v]) => [k, rot(v)])) as Pos);
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const B2 = (a: string, b: string) => [a, b] as [string, string];
function nerf(a: Vec3, b: Vec3, c: Vec3, len: number, ang: number, dih: number): Vec3 {
  const bc = vnorm(vsub(c, b));
  const n = vnorm(vcross(vsub(b, a), bc));
  const m = vcross(n, bc);
  const A = ang * D2R;
  const T = dih * D2R;
  return vadd(c, vadd(vmul(bc, -len * Math.cos(A)), vadd(vmul(m, len * Math.sin(A) * Math.cos(T)), vmul(n, len * Math.sin(A) * Math.sin(T)))));
}

/* ---------------- stage 1: Michael addition ---------------- */
function michael(): Partial<ReactionBody> {
  const memo: Record<string, Vec3> = {};
  const bE: DistC[] = [...CCr, ['C1', 'C2', 1.36], ['C2', 'C3', 1.51], ['C6', 'C1', 1.51], ['C1', 'O1', 1.29]];
  const bK: DistC[] = [...CCr, ['C1', 'C2', 1.53], ['C2', 'C3', 1.54], ['C6', 'C1', 1.51], ['C1', 'O1', 1.22]];
  const E = relax(seed, bE, { ang: { C1: 120, C2: 120 } });
  let n = vnorm(vcross(vsub(E.C1, E.C2), vsub(E.C3, E.C2)));
  if (n[2] > 0) n = vmul(n, -1);
  const Kseed = { ...E, Ca: vfrom(E.C2, n, 1.55) };
  const K = relax(Kseed, [...bK, ['C2', 'Ca', 1.55]]);
  const nK = vnorm(vsub(K.Ca, K.C2));
  /* MVK in a plane perpendicular to the attack axis; chain axis points outward from the ring */
  const D = [3.3, 2.2, 1.54, 1.54, 1.54];
  const AB = [1.34, 1.4, 1.5, 1.5, 1.53];
  const BC = [1.47, 1.42, 1.37, 1.42, 1.51];
  const CO = [1.22, 1.25, 1.29, 1.25, 1.22];
  const F: Pos[] = [];
  let pxI: Vec3 = [0, 0, 1];
  /* staggered side chain (I1 onward): Cb anti to C3, Cc anti to C2 */
  const stag = (p: Pos, s: number) => {
    p.Cb = nerf(p.C3, p.C2, p.Ca, AB[s], 113, 180);
    p.Cc = nerf(p.C2, p.Ca, p.Cb, BC[s], s === 2 ? 122 : 113, 180);
    p.Oc = nerf(p.Ca, p.Cb, p.Cc, CO[s], 122, 180);
    p.Cd = nerf(p.Ca, p.Cb, p.Cc, 1.51, 117, 0);
  };
  const ref: Pos = { ...K, Ca: vfrom(K.C2, nK, D[2]) };
  stag(ref, 2);
  let pxR = vnorm(vcross(vsub(ref.Ca, ref.Cb), vsub(ref.Cc, ref.Cb)));
  {
    const cen = vmul(vadd(vadd(ref.C1, ref.C2), vadd(ref.C4, ref.C5)), 0.25);
    if (vdot(pxR, vsub(ref.Cb, cen)) < 0) pxR = vmul(pxR, -1);
  }
  for (let s = 0; s < 5; s++) {
    const ring = s === 0 ? E : s === 1 ? Object.fromEntries(Object.keys(E).map((k) => [k, vlerp(E[k], K[k], 0.35)])) as Pos : K;
    const ax = s === 0 ? n : s === 1 ? vnorm(vadd(n, nK)) : nK;
    const p: Pos = { ...ring };
    p.Ca = vfrom(p.C2, ax, D[s]);
    /* MVK chain direction in the plane ⟂ attack axis, aligned with the staggered chain it becomes (small motion) */
    const r0 = vsub(ref.Cc, ref.Ca);
    const a = vnorm(vsub(r0, vmul(ax, vdot(r0, ax))));
    const w0 = vcross(ax, a);
    const w = vdot(w0, vsub(ref.Cd, ref.Cc)) >= 0 ? w0 : vmul(w0, -1);
    const c30 = Math.cos(30 * D2R);
    const s30 = 0.5;
    p.Cb = vfrom(p.Ca, vadd(vmul(a, c30), vmul(w, -s30)), AB[s]);
    p.Cc = vfrom(p.Cb, vadd(vmul(a, c30), vmul(w, s30)), BC[s]);
    p.Oc = vfrom(p.Cc, vadd(vmul(a, c30), vmul(w, -s30)), CO[s]);
    p.Cd = vfrom(p.Cc, w, 1.51);
    let px = pxR;
    if (s >= 2) {
      /* after C–C bond formation the side chain relaxes to a staggered zig-zag */
      stag(p, s);
      /* protonation face of the MVK enolate: normal of the Ca–Cb–Cc plane, away from the ring */
      px = vnorm(vcross(vsub(p.Ca, p.Cb), vsub(p.Cc, p.Cb)));
      const cen = vmul(vadd(vadd(p.C1, p.C2), vadd(p.C4, p.C5)), 0.25);
      if (vdot(px, vsub(p.Cb, cen)) < 0) px = vmul(px, -1);
      if (s === 2) pxI = px;
      else px = pxI;
    }
    /* EtOH on the open face of Cb */
    const dX = [3.2, 3.1, 3.0, 2.62, 3.05][s];
    /* before the C–C bond forms, the EtOH already waits where it will protonate Cb */
    p.Ox = s <= 1 ? vfrom(ref.Cb, pxR, 5) : vfrom(p.Cb, px, dX);
    p.Hx = s === 3 ? vfrom(p.Cb, px, 1.36) : s === 4 ? vfrom(p.Cb, px, 1.09) : vfrom(p.Ox, vmul(px, -1), 0.97);
    p.Cx1 = vfrom(p.Ox, bent(vmul(px, -1), a, 108), 1.43);
    p.Cx2 = nerf(p.Cb, p.Ox, p.Cx1, 1.52, 109.5, 180);
    const heavy: [string, string][] = [...pairs(s <= 1 ? bE : bK), ['Ca', 'Cb'], ['Cb', 'Cc'], ['Cc', 'Oc'], ['Cc', 'Cd'], ['Ox', 'Cx1'], ['Cx1', 'Cx2']];
    if (s >= 1) heavy.push(['C2', 'Ca']);
    if (s === 0) {
      /* vinyl CH2 of MVK: in the MVK plane, 120° from Ca→Cb */
      const u = vnorm(vsub(p.Cb, p.Ca));
      const r = (t: number): Vec3 => vadd(vmul(u, Math.cos(t * D2R)), vmul(vcross(ax, u), Math.sin(t * D2R)));
      p.Ha1 = vfrom(p.Ca, r(120), 1.08);
      p.Ha2 = vfrom(p.Ca, r(-120), 1.08);
    }
    if (s === 4) heavy.push(['Cb', 'Hx']);
    F[s] = addH(p, heavy, { ...RING_H, ...(s === 0 ? {} : { Ca: ['Ha1', 'Ha2'] }), Cb: ['Hb1'], Cd: ['Hd1', 'Hd2', 'Hd3'], Cx1: ['Hx1', 'Hx2'], Cx2: ['Hx3', 'Hx4', 'Hx5'] }, memo);
  }
  const G = toY(F);
  const atoms: AtomDef[] = [
    ...[...RING, 'O1', 'Cme', 'Ca', 'Cb', 'Cc', 'Oc', 'Cd', 'Ox', 'Cx1', 'Cx2'].map((id) => ({ id, el: id[0] === 'O' ? 'O' : 'C' })),
    ...[...Object.values(RING_H).flat(), 'Ha1', 'Ha2', 'Hb1', 'Hd1', 'Hd2', 'Hd3', 'Hx', 'Hx1', 'Hx2', 'Hx3', 'Hx4', 'Hx5'].map((id) => ({ id, el: 'H' })),
  ];
  const bonds: BondDef[] = [
    { a: 'C1', b: 'C2', o: 2 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
    { a: 'C1', b: 'O1', o: 1 }, { a: 'C2', b: 'Cme', o: 1 }, ...Object.entries(RING_H).flatMap(([c, h]) => hb(c, h)),
    { a: 'C2', b: 'Ca', o: 0 }, { a: 'Ca', b: 'Cb', o: 2 }, { a: 'Cb', b: 'Cc', o: 1 }, { a: 'Cc', b: 'Oc', o: 2 }, { a: 'Cc', b: 'Cd', o: 1 },
    ...hb('Ca', ['Ha1', 'Ha2']), ...hb('Cb', ['Hb1']), ...hb('Cd', ['Hd1', 'Hd2', 'Hd3']),
    { a: 'Ox', b: 'Hx', o: 1 }, { a: 'Cb', b: 'Hx', o: 0 }, { a: 'Ox', b: 'Cx1', o: 1 }, { a: 'Cx1', b: 'Cx2', o: 1 }, ...hb('Cx1', ['Hx1', 'Hx2']), ...hb('Cx2', ['Hx3', 'Hx4', 'Hx5']),
  ];
  const lps: LpDef[] = [
    { id: 'o1', atom: 'O1', away: 'C1', ang: 60, az: 0, ref: 'C2' }, { id: 'o2', atom: 'O1', away: 'C1', ang: 60, az: 180, ref: 'C2' },
    { id: 'o3', atom: 'O1', away: 'C1', ang: 90, az: 90, ref: 'C2' },
    { id: 'c1', atom: 'Oc', away: 'Cc', ang: 60, az: 0, ref: 'Cd' }, { id: 'c2', atom: 'Oc', away: 'Cc', ang: 60, az: 180, ref: 'Cd' },
    { id: 'c3', atom: 'Oc', away: 'Cc', ang: 90, az: 90, ref: 'Cd', on: 0 },
    { id: 'x1', atom: 'Ox', tet: ['Hx', 'Cx1'], k: 0 }, { id: 'x2', atom: 'Ox', tet: ['Hx', 'Cx1'], k: 1 }, { id: 'x3', atom: 'Ox', toward: 'Hx', on: 0 },
  ];
  const LPX: Record<string, LpMode> = { x1: { away: 'Cx1', ang: 70.5, az: 120, ref: 'Hx' }, x2: { away: 'Cx1', ang: 70.5, az: 240, ref: 'Hx' }, x3: { away: 'Cx1', ang: 70.5, az: 0, ref: 'Hx' } };
  const keyframes: Keyframe[] = [
    {
      title: '热力学烯醇负离子 + 甲基乙烯基酮（MVK）', pos: G[0], q: { O1: '−' }, arrows: ['m1', 'm2', 'm3', 'm4'], orbs: ['mich'], ep: 0,
      text: '在 KOH / EtOH（平衡条件）下，2-甲基环己酮主要以取代较多的 C1=C2 烯醇负离子反应（见 C01）。MVK 是 Michael 受体：C=C 与 C=O 共轭，β-碳亲电。',
      orb: '烯醇负离子的 HOMO（C2 上系数大）与 MVK 的 LUMO（π*，β-碳 Ca 上系数最大，定性示意）同相重叠：软的亲核试剂进行 1,4-加成（共轭加成）。',
    },
    {
      title: '过渡态 TS1‡（Michael 加成，C–C 键形成）', ts: true, pos: G[1], bonds: { 'C2-Ca': 0.5, 'C1-C2': 1.5, 'C1-O1': 1.5, 'Ca-Cb': 1.5, 'Cb-Cc': 1.5, 'Cc-Oc': 1.5 },
      lp: { o3: 0.5, c3: 0.5 }, q: { O1: 'δ−', Oc: 'δ−' }, arrows: ['m1', 'm2', 'm3', 'm4'], orbs: ['mich'], ep: 0.25,
      text: 'C2 从直立方向进攻 MVK 的 β-碳；新生成的季碳中心立体化学不受控制（外消旋）。',
    },
    {
      title: 'MVK 部分的烯醇负离子', pos: G[2], bonds: { 'C2-Ca': 1, 'C1-C2': 1, 'C1-O1': 2, 'Ca-Cb': 1, 'Cb-Cc': 2, 'Cc-Oc': 1 }, lp: { o3: 0, c3: 1 },
      lpSpec: { o1: { away: 'C1', ang: 60, az: 0, ref: 'C2' }, o2: { away: 'C1', ang: 60, az: 180, ref: 'C2' } }, q: { Oc: '−' }, arrows: ['p1', 'p2', 'p3'], ep: 0.5,
      text: '负电荷转移到 MVK 的羰基氧上（新的烯醇负离子），环酮的 C=O 恢复。',
    },
    {
      title: '过渡态 TS2‡（EtOH 使碳质子化）', ts: true, pos: G[3], bonds: { 'Cb-Cc': 1.5, 'Cc-Oc': 1.5, 'Cb-Hx': 0.5, 'Ox-Hx': 0.5 }, lp: { c3: 0.5, x3: 0.5 },
      q: { Oc: 'δ−', Ox: 'δ−' }, arrows: ['p1', 'p2', 'p3'], ep: 0.75, text: '溶剂 EtOH 把质子交给 α-碳（Cb），再生 EtO⁻（催化）。',
    },
    {
      title: '1,5-二酮 + EtO⁻', pos: G[4], bonds: { 'Cb-Cc': 1, 'Cc-Oc': 2, 'Cb-Hx': 1, 'Ox-Hx': 0 }, lp: { c3: 0, x3: 1 }, lpSpec: LPX, q: { Ox: '−' }, ep: 1,
      text: '得到 2-甲基-2-(3-氧代丁基)环己酮：两个羰基处于 1,5-关系，可以发生分子内羟醛缩合闭成六元环（切换“阶段”查看）。',
    },
  ];
  return {
    equation: '2-甲基环己酮烯醇负离子 + CH₂=CHCOCH₃ →（EtOH）2-甲基-2-(3-氧代丁基)环己酮 + EtO⁻（K⁺ 未画出）',
    netCharge: -1,
    atoms, bonds, lps, keyframes,
    orbitals: [
      {
        id: 'mich',
        lobes: [
          { at: 'C2', toward: 'Ca', len: 0.95, w: 0.55, ph: 1 }, { at: 'C2', away: 'Ca', len: 0.75, w: 0.48, ph: -1 },
          { at: 'Ca', toward: 'C2', len: 0.9, w: 0.52, ph: 1 }, { at: 'Ca', away: 'C2', len: 0.7, w: 0.46, ph: -1 },
          { at: 'Cb', par: ['C2', 'Ca'], len: 0.45, w: 0.32, ph: 1 }, { at: 'Cb', par: ['Ca', 'C2'], len: 0.45, w: 0.32, ph: -1 },
          { at: 'Cc', par: ['C2', 'Ca'], len: 0.65, w: 0.42, ph: 1 }, { at: 'Cc', par: ['Ca', 'C2'], len: 0.65, w: 0.42, ph: -1 },
          { at: 'Oc', par: ['C2', 'Ca'], len: 0.5, w: 0.36, ph: -1 }, { at: 'Oc', par: ['Ca', 'C2'], len: 0.5, w: 0.36, ph: 1 },
        ],
        nodes: [{ between: ['Ca', 'Cb'], f: 0.5, r: 0.4 }, { between: ['Cc', 'Oc'], f: 0.45, r: 0.4 }],
      },
    ],
    arrows: [
      { id: 'm1', from: { lp: 'o3' }, to: { bond: B2('C1', 'O1') } },
      { id: 'm2', from: { bond: B2('C1', 'C2') }, to: { bond: B2('C2', 'Ca') }, bend: 0.45 },
      { id: 'm3', from: { bond: B2('Ca', 'Cb') }, to: { bond: B2('Cb', 'Cc') }, bend: 0.45 },
      { id: 'm4', from: { bond: B2('Cc', 'Oc') }, to: { atom: 'Oc' }, bend: 0.45 },
      { id: 'p1', from: { lp: 'c3' }, to: { bond: B2('Cc', 'Oc') } },
      { id: 'p2', from: { bond: B2('Cb', 'Cc') }, to: { bond: B2('Cb', 'Hx') }, bend: 0.45 },
      { id: 'p3', from: { bond: B2('Ox', 'Hx') }, to: { atom: 'Ox' }, bend: 0.45 },
    ],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.5, type: 'R', label: '烯醇负离子 + MVK' },
        { id: 'TS1', x: 0.25, E: 0.74, type: 'TS', label: 'TS1‡（Michael）' },
        { id: 'I1', x: 0.5, E: 0.36, type: 'I', label: '新的烯醇负离子' },
        { id: 'TS2', x: 0.75, E: 0.46, type: 'TS', label: 'TS2‡' },
        { id: 'P', x: 1, E: 0.24, type: 'P', label: '1,5-二酮' },
      ],
    },
    view: { target: [1.5, -1.2, 0.5], dir: [0.4, 0.45, 0.8], dist: 19 },
  };
}

/* ---------------- stage 2: intramolecular aldol condensation ---------------- */
function aldolStage(): Partial<ReactionBody> {
  const memo: Record<string, Vec3> = {};
  /* bicyclic seed: ring B (C1–C2–Ca–Cb–Cc–Cd) built as a chair on the axial C2–Ca bond */
  const s0: Pos = { ...seed };
  s0.Ca = vfrom(s0.C2, [0, 0, -1], 1.53);
  s0.Cb = nerf(s0.C1, s0.C2, s0.Ca, 1.53, 112, SB);
  s0.Cc = nerf(s0.C2, s0.Ca, s0.Cb, 1.52, 112, -SB);
  s0.Cd = nerf(s0.Ca, s0.Cb, s0.Cc, 1.5, 116, SB);
  s0.Oc = nerf(s0.Ca, s0.Cb, s0.Cc, 1.22, 122, SB + 180);
  const RINGA: DistC[] = [...CCr, ['C2', 'C3', 1.54], ['C6', 'C1', 1.51], ['C2', 'Ca', 1.54], ['Ca', 'Cb', 1.53], ['Cb', 'Cc', 1.51]];
  /* per state: C1–C2, C1–O1, Cc–Oc, Cc–Cd, C1–Cd (bonded from I2 on) */
  const ST = [
    { c12: 1.52, co1: 1.22, coc: 1.22, ccd: 1.51, d: 3.0, sp2: ['C1', 'Cc'] },
    { c12: 1.52, co1: 1.22, coc: 1.25, ccd: 1.44, d: 3.0, sp2: ['C1', 'Cc'] },
    { c12: 1.52, co1: 1.22, coc: 1.28, ccd: 1.38, d: 2.95, sp2: ['C1', 'Cc', 'Cd'] },
    { c12: 1.53, co1: 1.27, coc: 1.25, ccd: 1.44, d: 2.2, sp2: ['Cc'] },
    { c12: 1.55, co1: 1.38, coc: 1.22, ccd: 1.52, d: 1.56, sp2: ['Cc'] },
    { c12: 1.55, co1: 1.4, coc: 1.22, ccd: 1.52, d: 1.55, sp2: ['Cc'] },
    { c12: 1.55, co1: 1.43, coc: 1.22, ccd: 1.52, d: 1.54, sp2: ['Cc'] },
    { c12: 1.55, co1: 1.44, coc: 1.25, ccd: 1.45, d: 1.53, sp2: ['Cc'] },
    { c12: 1.55, co1: 1.46, coc: 1.28, ccd: 1.39, d: 1.51, sp2: ['Cc', 'Cd'] },
    { c12: 1.54, co1: 1.95, coc: 1.25, ccd: 1.42, d: 1.43, sp2: ['Cc', 'Cd', 'C1'] },
    { c12: 1.52, co1: 3.0, coc: 1.22, ccd: 1.46, d: 1.35, sp2: ['Cc', 'Cd', 'C1'] },
  ];
  const F: Pos[] = [];
  let prev = s0;
  ST.forEach((t, s) => {
    const b: DistC[] = [...RINGA, ['C1', 'C2', t.c12], ['Cc', 'Oc', t.coc], ['Cc', 'Cd', t.ccd], ...(s <= 8 ? ([['C1', 'O1', t.co1]] as DistC[]) : [])];
    if (s >= 4) b.push(['C1', 'Cd', t.d]);
    const extra: DistC[] = s <= 3 ? [['C1', 'Cd', t.d]] : [];
    if (s >= 9) extra.push(['C1', 'O1', t.co1]);
    /* keep C1–O1 roughly perpendicular to the Cc–Cd–C1 plane (Cc–Cd–C1–O1 ≈ ±90°) so that it lines up with the
       carbanion p orbital in the E1cB step */
    if (s >= 3) extra.push(['O1', 'Cc', s >= 9 ? 3.9 : 3.2]);
    const ang: Record<string, number> = {};
    t.sp2.forEach((k) => (ang[k] = 120));
    const r = relax(prev, b, { extra, ang, iters: 1500, ring: s >= 4 ? ['C1', 'C2', 'Ca', 'Cb', 'Cc', 'Cd'] : [] });
    F[s] = r;
    prev = r;
  });
  /* hydrogens: ring A, Me, Ca/Cb; Cd hydrogens and the transferring ones by hand */
  const hv = (s: number): [string, string][] => {
    const h: [string, string][] = [...pairs(RINGA), ['C1', 'C2'], ['Cc', 'Oc'], ['Cc', 'Cd']];
    if (s <= 8) h.push(['C1', 'O1']);
    if (s >= 3) h.push(['C1', 'Cd']);
    return h;
  };
  const G: Pos[] = F.map((p, s) => addH(p, hv(s), { ...RING_H, Ca: ['Ha1', 'Ha2'], Cb: ['Hb1', 'Hb2'] }, memo));
  /* Cd: in R a methyl; Hd3 = the H whose C–H is most perpendicular to the Cc=Oc plane, on the open (−) side */
  const nC = (p: Pos) => vnorm(vcross(vsub(p.Oc, p.Cc), vsub(p.Cb, p.Cc)));
  {
    const p = G[0];
    let nn = nC(p);
    const cen = vmul(vadd(p.C1, p.C2), 0.5);
    if (vdot(nn, vsub(p.Cd, cen)) < 0) nn = vmul(nn, -1);
    const u = vnorm(vsub(p.Cd, p.Cc));
    const d3 = vnorm(vadd(vmul(u, Math.cos(70.5 * D2R)), vmul(nn, Math.sin(70.5 * D2R))));
    const e = vnorm(vcross(u, nn));
    const tw = (t: number) => vnorm(vadd(vmul(u, Math.cos(70.5 * D2R)), vmul(vadd(vmul(nn, Math.cos(t * D2R)), vmul(e, Math.sin(t * D2R))), Math.sin(70.5 * D2R))));
    p.Hd3 = vfrom(p.Cd, d3, 1.09);
    p.Hd1 = vfrom(p.Cd, tw(120), 1.09);
    p.Hd2 = vfrom(p.Cd, tw(-120), 1.09);
    memo.u3 = d3;
  }
  const u3 = memo.u3;
  G[1].Hd3 = vfrom(G[1].Cd, u3, 1.38);
  /* TS1, I1: remaining CH2 (in the Cc plane for the enolate) */
  for (const s of [1, 2]) {
    const p = G[s];
    const u = vnorm(vsub(p.Cc, p.Cd));
    let nn = nC(p);
    const r = (t: number): Vec3 => vadd(vmul(u, Math.cos(t * D2R)), vmul(vcross(nn, u), Math.sin(t * D2R)));
    const pyr = s === 1 ? vmul(u3, -0.25) : [0, 0, 0] as Vec3;
    let a = vnorm(vadd(r(120), pyr));
    let c = vnorm(vadd(r(-120), pyr));
    if (vdot(a, vsub(G[0].Hd1, G[0].Cd)) < vdot(c, vsub(G[0].Hd1, G[0].Cd))) [a, c] = [c, a];
    p.Hd1 = vfrom(p.Cd, a, 1.08);
    p.Hd2 = vfrom(p.Cd, c, 1.08);
    nn = nn;
  }
  /* TS2..I3: CH2 on the sp3 Cd (fill2), Hd2 = the one more perpendicular to the Cc=Oc plane (removed in step 4) */
  for (let s = 3; s <= 6; s++) {
    const p = G[s];
    let [a, c] = fill2(p.Cd, p.Cc, p.C1);
    const nn = nC(p);
    if (Math.abs(vdot(a, nn)) > Math.abs(vdot(c, nn))) [a, c] = [c, a];
    p.Hd1 = vfrom(p.Cd, a, 1.09);
    p.Hd2 = vfrom(p.Cd, c, 1.09);
  }
  const u2 = vnorm(vsub(G[6].Hd2, G[6].Cd));
  G[7].Hd2 = vfrom(G[7].Cd, u2, 1.38);
  for (let s = 7; s <= 10; s++) {
    const p = G[s];
    p.Hd1 = vfrom(p.Cd, s === 7 ? fill1(p.Cd, p.Cc, p.C1, p.Hd2) : fill1(p.Cd, p.Cc, p.C1), 1.08);
  }
  /* EtO⁻ / EtOH (Ox): R, TS1 at Hd3; I1 EtOH; I2–I3 H-bonded to O1 (gives Hd3 to O1); TS4–P at Hd2 */
  const O1dir = (p: Pos) => vnorm(vsub(p.O1, p.C1));
  G[0].Ox = vfrom(G[0].Cd, u3, 1.09 + 1.95);
  G[1].Ox = vfrom(G[1].Cd, u3, 1.38 + 1.28);
  G[2].Ox = vfrom(G[2].Cd, u3, 3.1);
  G[2].Hd3 = vfrom(G[2].Ox, vmul(u3, -1), 0.97);
  /* to O1: approach along a direction bent off the C1–O1 axis toward the open face */
  const wO = (p: Pos) => vnorm(vadd(O1dir(p), vmul(u3, 0.8)));
  [3, 4, 5, 6].forEach((s, i) => {
    const p = G[s];
    const d = wO(p);
    p.Ox = vfrom(p.O1, d, [3.2, 2.7, 2.45, 2.65][i]);
    p.Hd3 = s === 3 ? vfrom(p.Ox, vsub(p.O1, p.Ox), 0.97) : vfrom(p.O1, d, [1.72, 1.22, 0.98][i - 1]);
  });
  G[7].Ox = vfrom(G[7].Cd, u2, 1.38 + 1.28);
  for (const s of [8, 9, 10]) {
    const p = G[s];
    p.Ox = vfrom(p.Cd, u2, 3.05);
    p.Hd2 = vfrom(p.Ox, vmul(u2, -1), 0.97);
  }
  /* leaving HO⁻ keeps its H; Hd3 rides on O1 */
  const hRel = vsub(G[6].Hd3, G[6].O1);
  for (let s = 7; s <= 10; s++) G[s].Hd3 = vadd(G[s].O1, hRel);
  G.forEach((p, s) => {
    const toH = s <= 2 ? vsub(p.Hd3, p.Ox) : s <= 6 ? vsub(s <= 3 ? p.O1 : p.Hd3, p.Ox) : vsub(p.Hd2, p.Ox);
    p.Cx1 = vfrom(p.Ox, bent(vnorm(toH), [0, 0, -1], 112), 1.43);
    p.Cx2 = nerf(p.Cd, p.Ox, p.Cx1, 1.52, 109.5, 180);
    Object.assign(p, addH(p, [['Ox', 'Cx1'], ['Cx1', 'Cx2']], { Cx1: ['Hx1', 'Hx2'], Cx2: ['Hx3', 'Hx4', 'Hx5'] }, memo));
  });
  const H = toY(G);
  const atoms: AtomDef[] = [
    ...[...RING, 'O1', 'Cme', 'Ca', 'Cb', 'Cc', 'Oc', 'Cd', 'Ox', 'Cx1', 'Cx2'].map((id) => ({ id, el: id[0] === 'O' ? 'O' : 'C' })),
    ...[...Object.values(RING_H).flat(), 'Ha1', 'Ha2', 'Hb1', 'Hb2', 'Hd1', 'Hd2', 'Hd3', 'Hx1', 'Hx2', 'Hx3', 'Hx4', 'Hx5'].map((id) => ({ id, el: 'H' })),
  ];
  const bonds: BondDef[] = [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
    { a: 'C1', b: 'O1', o: 2 }, { a: 'C2', b: 'Cme', o: 1 }, ...Object.entries(RING_H).flatMap(([c, h]) => hb(c, h)),
    { a: 'C2', b: 'Ca', o: 1 }, { a: 'Ca', b: 'Cb', o: 1 }, { a: 'Cb', b: 'Cc', o: 1 }, { a: 'Cc', b: 'Oc', o: 2 }, { a: 'Cc', b: 'Cd', o: 1 }, { a: 'C1', b: 'Cd', o: 0 },
    ...hb('Ca', ['Ha1', 'Ha2']), ...hb('Cb', ['Hb1', 'Hb2']), ...hb('Cd', ['Hd1', 'Hd2', 'Hd3']),
    { a: 'Ox', b: 'Hd3', o: 0 }, { a: 'O1', b: 'Hd3', o: 0 }, { a: 'Ox', b: 'Hd2', o: 0 },
    { a: 'Ox', b: 'Cx1', o: 1 }, { a: 'Cx1', b: 'Cx2', o: 1 }, ...hb('Cx1', ['Hx1', 'Hx2']), ...hb('Cx2', ['Hx3', 'Hx4', 'Hx5']),
  ];
  const lps: LpDef[] = [
    { id: 'c1', atom: 'Oc', away: 'Cc', ang: 60, az: 0, ref: 'Cb' }, { id: 'c2', atom: 'Oc', away: 'Cc', ang: 60, az: 180, ref: 'Cb' },
    { id: 'c3', atom: 'Oc', away: 'Cc', ang: 90, az: 90, ref: 'Cb', on: 0 },
    { id: 'o1', atom: 'O1', away: 'C1', ang: 60, az: 0, ref: 'C2' }, { id: 'o2', atom: 'O1', away: 'C1', ang: 60, az: 180, ref: 'C2' },
    { id: 'o3', atom: 'O1', away: 'C1', ang: 90, az: 90, ref: 'C2', on: 0 },
    { id: 'x1', atom: 'Ox', away: 'Cx1', ang: 70.5, az: 0, ref: 'Hd3' }, { id: 'x2', atom: 'Ox', away: 'Cx1', ang: 70.5, az: 120, ref: 'Hd3' }, { id: 'x3', atom: 'Ox', away: 'Cx1', ang: 70.5, az: 240, ref: 'Hd3' },
  ];
  const tet = (a: string, b: string, ids: [string, string]): Record<string, LpMode> => ({ [ids[0]]: { tet: [a, b], k: 0 }, [ids[1]]: { tet: [a, b], k: 1 } });
  const cone = (from: string, ref: string, ids: [string, string, string]): Record<string, LpMode> => ({
    [ids[0]]: { away: from, ang: 70.5, az: 0, ref }, [ids[1]]: { away: from, ang: 70.5, az: 120, ref }, [ids[2]]: { away: from, ang: 70.5, az: 240, ref },
  });
  const T = [
    '1,5-二酮 + EtO⁻', '过渡态 TS1‡（侧链甲基去质子化）', '甲基酮烯醇负离子 + EtOH', '过渡态 TS2‡（分子内进攻，成六元环）', '环状烷氧负离子', '过渡态 TS3‡（O-质子化）',
    'β-羟基酮（双环）+ EtO⁻', '过渡态 TS4‡（再次 α-去质子化）', '烯醇负离子（E1cB 中间体）', '过渡态 TS5‡（HO⁻ 离去）', '八氢萘酮（Robinson 环化产物）',
  ];
  const X = [
    'EtO⁻ 可以在多个 α-位去质子化，但只有侧链末端甲基的烯醇负离子进攻环上羰基能形成无张力的六元环；其他烯醇负离子的反应可逆或生成张力环，最终被平衡淘汰。',
    '被夺取的 C–H 与侧链 C=O 的 π 体系平行。',
    '甲基酮的烯醇负离子；它与环上的羰基相距合适，可以闭成六元环。',
    '分子内羟醛加成：末端碳以 Bürgi–Dunitz 角进攻环羰基碳，C=O 的 π 电子移到氧上，生成双环骨架。',
    '新的六元环形成（两个环共用 C1–C2 键）。',
    '烷氧负离子从 EtOH 夺取质子，再生 EtO⁻。',
    'β-羟基酮。加热下继续脱水（E1cB）。',
    'EtO⁻ 夺取羰基与 C1 之间的 α-H（与 C=O 的 π 体系平行的那个）。',
    '烯醇负离子；碳负离子的 p 轨道与 C1–OH 键之间的取向决定消除的难易（定性示意）。',
    'HO⁻ 离去，形成与 C=O 共轭的四取代 C=C；脱水把整个可逆序列拉向产物。',
    '4a-甲基-4,4a,5,6,7,8-六氢萘-2(3H)-酮：新环上的 α,β-不饱和酮。若起始物为 2-甲基环己-1,3-二酮，则得到 Wieland–Miescher 酮（甾体合成的重要原料）。',
  ];
  const Q: Record<string, string>[] = [
    { Ox: '−' }, { Ox: 'δ−', Oc: 'δ−' }, { Oc: '−' }, { Oc: 'δ−', O1: 'δ−' }, { O1: '−' }, { O1: 'δ−', Ox: 'δ−' },
    { Ox: '−' }, { Ox: 'δ−', Oc: 'δ−' }, { Oc: '−' }, { Oc: 'δ−', O1: 'δ−' }, { O1: '−' },
  ];
  const keyframes: Keyframe[] = [
    { title: T[0], pos: H[0], q: Q[0], arrows: ['d1', 'd2', 'd3'], ep: 0, text: X[0] },
    { title: T[1], ts: true, pos: H[1], bonds: { 'Cd-Hd3': 0.5, 'Ox-Hd3': 0.5, 'Cc-Cd': 1.5, 'Cc-Oc': 1.5 }, lp: { x1: 0.5, c3: 0.5 }, q: Q[1], arrows: ['d1', 'd2', 'd3'], ep: 0.1, text: X[1] },
    { title: T[2], pos: H[2], bonds: { 'Cd-Hd3': 0, 'Ox-Hd3': 1, 'Cc-Cd': 2, 'Cc-Oc': 1 }, lp: { x1: 0, c3: 1 }, lpSpec: tet('Cx1', 'Hd3', ['x2', 'x3']), q: Q[2], arrows: ['e1', 'e2', 'e3'], orbs: ['ring'], ep: 0.2, text: X[2], orb: '甲基酮烯醇负离子的 HOMO（末端碳系数大）与环羰基的 π* 同相重叠（定性示意）；分子内反应使两者的相遇概率很高。' },
    { title: T[3], ts: true, pos: H[3], bonds: { 'C1-Cd': 0.5, 'Cc-Cd': 1.5, 'Cc-Oc': 1.5, 'C1-O1': 1.5 }, lp: { c3: 0.5, o3: 0.5 }, q: Q[3], arrows: ['e1', 'e2', 'e3'], orbs: ['ring'], ep: 0.3, text: X[3] },
    { title: T[4], pos: H[4], bonds: { 'C1-Cd': 1, 'Cc-Cd': 1, 'Cc-Oc': 2, 'C1-O1': 1 }, lp: { c3: 0, o3: 1 }, lpSpec: cone('C1', 'Hd3', ['o3', 'o1', 'o2']), q: Q[4], arrows: ['f1', 'f2'], ep: 0.4, text: X[4] },
    { title: T[5], ts: true, pos: H[5], bonds: { 'O1-Hd3': 0.5, 'Ox-Hd3': 0.5 }, lp: { o3: 0.5, x1: 0.5 }, lpSpec: cone('Cx1', 'Hd2', ['x1', 'x2', 'x3']), q: Q[5], arrows: ['f1', 'f2'], ep: 0.5, text: X[5] },
    { title: T[6], pos: H[6], bonds: { 'O1-Hd3': 1, 'Ox-Hd3': 0 }, lp: { o3: 0, x1: 1 }, lpSpec: tet('C1', 'Hd3', ['o1', 'o2']), q: Q[6], arrows: ['g1', 'g2', 'g3'], ep: 0.6, text: X[6] },
    { title: T[7], ts: true, pos: H[7], bonds: { 'Cd-Hd2': 0.5, 'Ox-Hd2': 0.5, 'Cc-Cd': 1.5, 'Cc-Oc': 1.5 }, lp: { x1: 0.5, c3: 0.5 }, q: Q[7], arrows: ['g1', 'g2', 'g3'], ep: 0.7, text: X[7] },
    { title: T[8], pos: H[8], bonds: { 'Cd-Hd2': 0, 'Ox-Hd2': 1, 'Cc-Cd': 2, 'Cc-Oc': 1 }, lp: { x1: 0, c3: 1 }, lpSpec: tet('Cx1', 'Hd2', ['x2', 'x3']), q: Q[8], arrows: ['h1', 'h2', 'h3'], orbs: ['e1cb'], ep: 0.8, text: X[8], orb: '碳负离子 p 轨道与 C1–OH 的 σ* 重叠（定性示意）：推出 HO⁻，形成新的 C=C。' },
    { title: T[9], ts: true, pos: H[9], bonds: { 'C1-O1': 0.5, 'C1-Cd': 1.5, 'Cc-Cd': 1.5, 'Cc-Oc': 1.5 }, lp: { c3: 0.5, o3: 0.5 }, lpSpec: cone('Hd3', 'C1', ['o3', 'o1', 'o2']), q: Q[9], arrows: ['h1', 'h2', 'h3'], orbs: ['e1cb'], ep: 0.9, text: X[9] },
    { title: T[10], pos: H[10], bonds: { 'C1-O1': 0, 'C1-Cd': 2, 'Cc-Cd': 1, 'Cc-Oc': 2 }, lp: { c3: 0, o3: 1 }, q: Q[10], ep: 1, text: X[10] },
  ];
  const ids = ['R', 'TS1', 'I1', 'TS2', 'I2', 'TS3', 'I3', 'TS4', 'I4', 'TS5', 'P'];
  const E = [0.44, 0.66, 0.6, 0.72, 0.5, 0.56, 0.4, 0.62, 0.54, 0.76, 0.18];
  const L = ['1,5-二酮', 'TS1‡', '烯醇负离子', 'TS2‡（成环）', '烷氧负离子', 'TS3‡', 'β-羟基酮', 'TS4‡', '烯醇负离子', 'TS5‡', '环己烯酮产物'];
  return {
    equation: '2-甲基-2-(3-氧代丁基)环己酮 →（EtO⁻ / EtOH，加热，−H₂O）4a-甲基-4,4a,5,6,7,8-六氢萘-2(3H)-酮',
    netCharge: -1,
    atoms, bonds, lps, keyframes,
    orbitals: [
      {
        id: 'ring',
        lobes: [
          { at: 'Cd', par: ['Cd', 'C1'], len: 0.9, w: 0.52, ph: 1 }, { at: 'Cd', par: ['C1', 'Cd'], len: 0.7, w: 0.46, ph: -1 },
          { at: 'C1', par: ['C1', 'Cd'], len: 0.85, w: 0.5, ph: 1 }, { at: 'C1', par: ['Cd', 'C1'], len: 0.65, w: 0.44, ph: -1 },
          { at: 'O1', par: ['C1', 'Cd'], len: 0.5, w: 0.36, ph: -1 }, { at: 'O1', par: ['Cd', 'C1'], len: 0.5, w: 0.36, ph: 1 },
        ],
        nodes: [{ between: ['C1', 'O1'], f: 0.45, r: 0.42 }],
      },
      {
        id: 'e1cb',
        lobes: [
          { at: 'Cd', perp: ['Cc', 'C1'], len: 0.85, w: 0.5, ph: 1 }, { at: 'Cd', perp: ['C1', 'Cc'], len: 0.7, w: 0.44, ph: -1 },
          { at: 'C1', away: 'O1', len: 0.8, w: 0.48, ph: 1 }, { at: 'C1', toward: 'O1', len: 0.45, w: 0.32, ph: -1 },
          { at: 'O1', toward: 'C1', len: 0.5, w: 0.36, ph: 1 }, { at: 'O1', away: 'C1', len: 0.65, w: 0.42, ph: -1 },
        ],
        nodes: [{ between: ['C1', 'O1'], f: 0.45, r: 0.45 }],
      },
    ],
    arrows: [
      { id: 'd1', from: { lp: 'x1' }, to: { atom: 'Hd3' } },
      { id: 'd2', from: { bond: B2('Cd', 'Hd3') }, to: { bond: B2('Cc', 'Cd') }, bend: 0.45 },
      { id: 'd3', from: { bond: B2('Cc', 'Oc') }, to: { atom: 'Oc' }, bend: 0.45 },
      { id: 'e1', from: { lp: 'c3' }, to: { bond: B2('Cc', 'Oc') } },
      { id: 'e2', from: { bond: B2('Cc', 'Cd') }, to: { bond: B2('C1', 'Cd') }, bend: 0.45 },
      { id: 'e3', from: { bond: B2('C1', 'O1') }, to: { atom: 'O1' }, bend: 0.45 },
      { id: 'f1', from: { lp: 'o3' }, to: { atom: 'Hd3' } },
      { id: 'f2', from: { bond: B2('Ox', 'Hd3') }, to: { atom: 'Ox' }, bend: 0.45 },
      { id: 'g1', from: { lp: 'x1' }, to: { atom: 'Hd2' } },
      { id: 'g2', from: { bond: B2('Cd', 'Hd2') }, to: { bond: B2('Cc', 'Cd') }, bend: 0.45 },
      { id: 'g3', from: { bond: B2('Cc', 'Oc') }, to: { atom: 'Oc' }, bend: 0.45 },
      { id: 'h1', from: { lp: 'c3' }, to: { bond: B2('Cc', 'Oc') } },
      { id: 'h2', from: { bond: B2('Cc', 'Cd') }, to: { bond: B2('C1', 'Cd') }, bend: 0.45 },
      { id: 'h3', from: { bond: B2('C1', 'O1') }, to: { atom: 'O1' }, bend: 0.45 },
    ],
    profile: { points: ids.map((id, i) => ({ id, x: i / 10, E: E[i], type: (i === 0 ? 'R' : i === 10 ? 'P' : i % 2 ? 'TS' : 'I') as 'R' | 'TS' | 'I' | 'P', label: L[i] })) },
    view: { target: [0.8, -1.2, 0.6], dir: [0.4, 0.45, 0.8], dist: 19 },
  };
}

const M = michael();
const rx: Reaction = {
  id: 'robinson',
  module: 'carbonyl',
  ...(M as ReactionBody),
  caveats: ['KOH / EtOH 画成 EtO⁻ / EtOH；K⁺ 未画出。', '产物季碳为外消旋，图中只画一种对映体；各步能量高低为定性示意。'],
  variantFactor: 'stage',
  variants: { aldol: aldolStage() },
  factors: [
    {
      id: 'stage', label: '阶段（Stage）', def: 0,
      options: [
        { label: '① Michael 加成', variant: '', text: '烯醇负离子对 α,β-不饱和酮的 1,4-加成，生成 1,5-二酮。', jump: 'michael' },
        { label: '② 分子内羟醛缩合', variant: 'aldol', text: '侧链甲基酮的烯醇负离子进攻环上的羰基，闭成六元环，再经 E1cB 脱水得到共轭环己烯酮。', jump: 'aldol' },
      ],
    },
    {
      id: 'enol', label: '烯醇化位置（Regiochemistry）', def: 0,
      options: [
        { label: '热力学条件（KOH / EtOH，本例）', text: '平衡条件下取代较多的烯醇负离子反应，新环连在带甲基的 C2 上，生成带角甲基的稠环。', jump: 'enolate-control' },
        { label: '烯胺（Stork）', text: '用烯胺代替烯醇负离子时，Michael 加成发生在取代较少的一侧。', jump: 'stork-enamine' },
      ],
    },
    {
      id: 'acc', label: 'Michael 受体', def: 0,
      options: [
        { label: '甲基乙烯基酮（本例）', text: 'MVK 容易聚合，有时用 Mannich 碱（季铵盐）在反应中原位消除生成 MVK。', jump: 'mannich' },
        { label: '丙烯酸乙酯', dE: { TS1: 0.06 }, text: '酯的 β-碳亲电性稍弱，Michael 加成较慢；产物不能再进行同样的羟醛闭环。' },
      ],
    },
  ],
};
export default rx;
