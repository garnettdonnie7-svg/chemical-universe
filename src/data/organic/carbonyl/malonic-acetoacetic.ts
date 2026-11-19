import type { AtomDef, BondDef, Keyframe, LpDef, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, bent, fill1, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Malonic ester synthesis, two stages shown as two variants:
 *  '' (alkylation): diethyl malonate + EtO⁻ → enolate + EtOH; enolate + BnBr (SN2 at the benzylic CH2) → diethyl
 *     benzylmalonate + Br⁻. The enolate plane is xz (y up); BnBr comes from +y, EtO⁻ from −y.
 *  'decarb' (after ester hydrolysis): benzylmalonic acid → six-membered cyclic TS (H to the other C=O, C–C bond
 *     breaking, CO2 leaving) → 1,1-enediol + CO2 → water-relayed tautomerisation → 3-phenylpropanoic acid.
 *     The breaking C2–C3 bond is kept perpendicular to the C1 carboxyl plane (it overlaps the C=O π*).
 */
function nerf(a: Vec3, b: Vec3, c: Vec3, len: number, ang: number, dih: number): Vec3 {
  const bc = vnorm(vsub(c, b));
  const n = vnorm(vcross(vsub(b, a), bc));
  const m = vcross(n, bc);
  const A = ang * D2R;
  const T = dih * D2R;
  return vadd(c, vadd(vmul(bc, -len * Math.cos(A)), vadd(vmul(m, len * Math.sin(A) * Math.cos(T)), vmul(n, len * Math.sin(A) * Math.sin(T)))));
}
/* three substituents of X at angle th from axis u, azimuth from `hint` */
const umb = (X: Vec3, u: Vec3, th: number, d: number[], roll: number, ids: string[], hint: Vec3 = [1, 0, 0]): Pos => {
  const [, e1, e2] = basis(u, hint);
  const o: Pos = {};
  ids.forEach((id, k) => {
    const ph = (roll + 120 * k) * D2R;
    const s = Math.sin(th * D2R);
    o[id] = vfrom(X, vadd(vmul(u, Math.cos(th * D2R)), vadd(vmul(e1, s * Math.cos(ph)), vmul(e2, s * Math.sin(ph)))), d[k]);
  });
  return o;
};
/* phenyl ring on ipso Cp1 bonded to Cx; ring plane contains Cx→Cp1 and `inPlane` */
const phenyl = (o: Pos, Cx: string, inPlane: Vec3) => {
  const u = vnorm(vsub(o.Cp1, o[Cx]));
  const v = vnorm(vsub(inPlane, vmul(u, vdot(inPlane, u))));
  const c = vfrom(o.Cp1, u, 1.39);
  for (let j = 1; j <= 6; j++) {
    const a = (j - 1) * 60 * D2R;
    o['Cp' + j] = vadd(c, vadd(vmul(u, -1.39 * Math.cos(a)), vmul(v, 1.39 * Math.sin(a))));
    if (j > 1) o['Hp' + j] = vfrom(o['Cp' + j], vsub(o['Cp' + j], c), 1.08);
  }
};
const PH_ATOMS: AtomDef[] = [...[1, 2, 3, 4, 5, 6].map((j) => ({ id: 'Cp' + j, el: 'C' })), ...[2, 3, 4, 5, 6].map((j) => ({ id: 'Hp' + j, el: 'H' }))];
const PH_BONDS: BondDef[] = [
  { a: 'Cp1', b: 'Cp2', o: 2, ref: '@ring' }, { a: 'Cp2', b: 'Cp3', o: 1 }, { a: 'Cp3', b: 'Cp4', o: 2, ref: '@ring' }, { a: 'Cp4', b: 'Cp5', o: 1 }, { a: 'Cp5', b: 'Cp6', o: 2, ref: '@ring' }, { a: 'Cp6', b: 'Cp1', o: 1 },
  ...[2, 3, 4, 5, 6].map((j) => ({ a: 'Cp' + j, b: 'Hp' + j, o: 1 })),
];
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));

/* ---------- alkylation ---------- */
function alkylation(): Partial<ReactionBody> {
  const memo: Record<string, Vec3> = {};
  /* tilt of the C2 substituents: +19.5° (sp3, H2 removed from below), 0 (enolate), −19.5° (sp3, Cb added from above) */
  const TILT = [19.5, 12, 0, -6, -19.5, -19.5];
  const dir = (th: number, t: number): Vec3 => [Math.cos(th * D2R) * Math.cos(t * D2R), Math.sin(t * D2R), Math.sin(th * D2R) * Math.cos(t * D2R)];
  const CC = [1.52, 1.47, 1.41, 1.44, 1.53, 1.53];
  const CO1 = [1.21, 1.24, 1.26, 1.24, 1.21, 1.21];
  const F: Pos[] = TILT.map((t, s) => {
    const p: Pos = { C2: [0, 0, 0] };
    p.C1 = vfrom(p.C2, dir(210, t), CC[s]);
    p.C3 = vfrom(p.C2, dir(330, t), s === 2 || s === 3 ? 1.41 : CC[s]);
    p.Hc1 = vfrom(p.C2, dir(90, t), 1.09);
    /* ester groups, coplanar with the C2 plane; carbonyl O on the side away from Hc1 */
    for (const [C, O, Oe, E1, E2, sgn] of [['C1', 'O1', 'O1e', 'Ce1', 'Cf1', 1], ['C3', 'O3', 'O3e', 'Ce3', 'Cf3', -1]] as const) {
      const lenO = C === 'C1' ? CO1[s] : 1.21;
      p[O] = nerf(p.Hc1, p.C2, p[C], lenO, 125, 180);
      p[Oe] = nerf(p.Hc1, p.C2, p[C], 1.35, 111, 0);
      p[E1] = nerf(p.C2, p[C], p[Oe], 1.45, 116, 180);
      p[E2] = nerf(p[C], p[Oe], p[E1], 1.52, 109.5, 180 * sgn);
    }
    return p;
  });
  /* base and electrophile */
  const down: Vec3 = [0, -1, 0];
  const Hc2 = (s: number) => vfrom(F[s].C2, down, s === 1 ? 1.38 : 1.09);
  F[0].Hc2 = Hc2(0);
  F[1].Hc2 = Hc2(1);
  F[0].Ox = vfrom(F[0].C2, down, 1.09 + 1.95);
  F[1].Ox = vfrom(F[1].C2, down, 1.38 + 1.28);
  F[2].Ox = vfrom(F[2].C2, down, 3.1);
  for (let s = 3; s < 6; s++) F[s].Ox = vadd(F[2].Ox, [0, -0.8, 1.6]);
  for (let s = 2; s < 6; s++) F[s].Hc2 = vfrom(F[s].Ox, vsub(F[2].C2, F[2].Ox), 0.97);
  F.forEach((p) => {
    p.Cx1 = vfrom(p.Ox, bent(vnorm(vsub(p.Hc2, p.Ox)), [1, 0, 0], 110), 1.42);
    p.Cx2 = nerf(p.Hc2, p.Ox, p.Cx1, 1.52, 109.5, 180);
  });
  /* BnBr above C2: SN2 at Cb (umbrella inversion) */
  const CB = [5.3, 5.3, 5.0, 2.2, 1.54, 1.54];
  const BR = [1.97, 1.97, 1.97, 2.5, 3.4, 5.2];
  const TH = [109.5, 109.5, 109.5, 91, 70.5, 70.5];
  F.forEach((p, s) => {
    p.Cb = vfrom(p.C2, [0, 1, 0], CB[s]);
    p.Br = vfrom(p.Cb, [0, 1, 0], BR[s]);
    Object.assign(p, umb(p.Cb, [0, 1, 0], TH[s], [1.09, 1.09, 1.5], 0, ['Hb1', 'Hb2', 'Cp1'], [1, 0, 0]));
    phenyl(p, 'Cb', [1, 0, 0]);
  });
  const heavy: [string, string][] = [['C2', 'C1'], ['C2', 'C3'], ['C1', 'O1e'], ['O1e', 'Ce1'], ['Ce1', 'Cf1'], ['C3', 'O3e'], ['O3e', 'Ce3'], ['Ce3', 'Cf3'], ['Ox', 'Cx1'], ['Cx1', 'Cx2']];
  const HS = { Ce1: ['He1', 'He2'], Cf1: ['Hf1', 'Hf2', 'Hf3'], Ce3: ['He3', 'He4'], Cf3: ['Hf4', 'Hf5', 'Hf6'], Cx1: ['Hx1', 'Hx2'], Cx2: ['Hx3', 'Hx4', 'Hx5'] };
  const G = F.map((p) => addH(p, heavy, HS, memo));
  const atoms: AtomDef[] = [
    ...['C1', 'C2', 'C3', 'O1', 'O3', 'O1e', 'O3e', 'Ce1', 'Cf1', 'Ce3', 'Cf3', 'Ox', 'Cx1', 'Cx2', 'Cb', 'Br'].map((id) => ({ id, el: id === 'Br' ? 'Br' : id[0] === 'O' ? 'O' : 'C' })),
    ...['Hc1', 'Hc2', 'Hb1', 'Hb2', ...Object.values(HS).flat()].map((id) => ({ id, el: 'H' })),
    ...PH_ATOMS,
  ];
  const bonds: BondDef[] = [
    { a: 'C2', b: 'C1', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C1', b: 'O1', o: 2 }, { a: 'C3', b: 'O3', o: 2 }, { a: 'C1', b: 'O1e', o: 1 }, { a: 'C3', b: 'O3e', o: 1 },
    { a: 'O1e', b: 'Ce1', o: 1 }, { a: 'Ce1', b: 'Cf1', o: 1 }, { a: 'O3e', b: 'Ce3', o: 1 }, { a: 'Ce3', b: 'Cf3', o: 1 },
    { a: 'C2', b: 'Hc1', o: 1 }, { a: 'C2', b: 'Hc2', o: 1 }, { a: 'Ox', b: 'Hc2', o: 0 }, { a: 'Ox', b: 'Cx1', o: 1 }, { a: 'Cx1', b: 'Cx2', o: 1 },
    { a: 'C2', b: 'Cb', o: 0 }, { a: 'Cb', b: 'Br', o: 1 }, { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, { a: 'Cb', b: 'Cp1', o: 1 },
    ...Object.entries(HS).flatMap(([c, hs]) => hb(c, hs)), ...PH_BONDS,
  ];
  const lps: LpDef[] = [
    { id: 'o11', atom: 'O1', away: 'C1', ang: 60, az: 0, ref: 'O1e' }, { id: 'o12', atom: 'O1', away: 'C1', ang: 60, az: 180, ref: 'O1e' }, { id: 'o13', atom: 'O1', away: 'C1', ang: 90, az: 90, ref: 'O1e', on: 0 },
    { id: 'o31', atom: 'O3', away: 'C3', ang: 60, az: 0, ref: 'O3e' }, { id: 'o32', atom: 'O3', away: 'C3', ang: 60, az: 180, ref: 'O3e' },
    { id: 'e11', atom: 'O1e', tet: ['C1', 'Ce1'], k: 0 }, { id: 'e12', atom: 'O1e', tet: ['C1', 'Ce1'], k: 1 },
    { id: 'e31', atom: 'O3e', tet: ['C3', 'Ce3'], k: 0 }, { id: 'e32', atom: 'O3e', tet: ['C3', 'Ce3'], k: 1 },
    { id: 'x1', atom: 'Ox', toward: 'Hc2' }, { id: 'x2', atom: 'Ox', away: 'Cx1', ang: 70.5, az: 120, ref: 'Hc2' }, { id: 'x3', atom: 'Ox', away: 'Cx1', ang: 70.5, az: 240, ref: 'Hc2' },
    { id: 'b1', atom: 'Br', away: 'Cb', ang: 70.5, az: 0, hint: [1, 0, 0] }, { id: 'b2', atom: 'Br', away: 'Cb', ang: 70.5, az: 120, hint: [1, 0, 0] }, { id: 'b3', atom: 'Br', away: 'Cb', ang: 70.5, az: 240, hint: [1, 0, 0] },
    { id: 'b4', atom: 'Br', toward: 'Cb', on: 0 },
  ];
  const keyframes: Keyframe[] = [
    {
      title: '丙二酸二乙酯 + EtO⁻ + BnBr', pos: G[0], q: { Ox: '−' }, arrows: ['d1', 'd2', 'd3'], orbs: ['deprot'], ep: 0,
      text: '丙二酸二乙酯的 CH₂ 夹在两个酯基之间，pKa ≈ 13，比 EtOH（≈ 16）酸性强，EtO⁻ 可以把它基本完全去质子化。',
      orb: '被夺取的 C–H 与两个酯 C=O 的 π* 平行（定性示意），生成的负电荷离域到两个羰基氧上。',
    },
    { title: '过渡态 TS1‡（去质子化）', ts: true, pos: G[1], bonds: { 'C2-Hc2': 0.5, 'Ox-Hc2': 0.5, 'C1-C2': 1.5, 'C1-O1': 1.5 }, lp: { x1: 0.5, o13: 0.5 }, q: { Ox: 'δ−', O1: 'δ−' }, arrows: ['d1', 'd2', 'd3'], orbs: ['deprot'], ep: 0.2, text: '质子转移给 EtO⁻。' },
    {
      title: '丙二酸酯烯醇负离子 + EtOH', pos: G[2], bonds: { 'C2-Hc2': 0, 'Ox-Hc2': 1, 'C1-C2': 2, 'C1-O1': 1 }, lp: { x1: 0, o13: 1 }, lpSpec: { x2: { tet: ['Cx1', 'Hc2'], k: 0 }, x3: { tet: ['Cx1', 'Hc2'], k: 1 } }, q: { O1: '−' }, arrows: ['n1', 'n2', 'n3'], orbs: ['sn2'], ep: 0.4,
      text: '稳定的烯醇负离子（图中画出负电荷在 O1 上的共振式），整个 O=C–C=C–O 体系共平面。',
      orb: '烯醇负离子的 HOMO（中心碳上系数大）从垂直于平面的方向进攻 C–Br 的 σ*（碳上背面一叶，定性示意）。',
    },
    { title: '过渡态 TS2‡（SN2）', ts: true, pos: G[3], bonds: { 'C2-Cb': 0.5, 'Cb-Br': 0.5, 'C1-C2': 1.5, 'C1-O1': 1.5 }, lp: { o13: 0.5, b4: 0.4 }, q: { O1: 'δ−', Br: 'δ−' }, arrows: ['n1', 'n2', 'n3'], orbs: ['sn2'], ep: 0.6, text: '苄基碳上的 SN2：背面进攻，Br⁻ 离去；苄位的 SN2 被相邻 π 体系加速。' },
    { title: '苄基丙二酸二乙酯 + Br⁻', pos: G[4], bonds: { 'C2-Cb': 1, 'Cb-Br': 0, 'C1-C2': 1, 'C1-O1': 2 }, lp: { o13: 0, b4: 1 }, q: { Br: '−' }, ep: 0.85, text: '新的 C–C 键形成。中心碳上还剩一个 H，可以再去质子化、再烷基化（二烷基化）。' },
    { title: '产物', pos: G[5], q: { Br: '−' }, ep: 1, text: '下一步：酸性水溶液中加热，两个酯基水解成羧酸，丙二酸结构再经六元环过渡态脱羧（切换“阶段”查看）。' },
  ];
  return {
    equation: 'CH₂(CO₂Et)₂ + NaOEt → 烯醇负离子；+ PhCH₂Br → PhCH₂CH(CO₂Et)₂ + Br⁻（Na⁺ 未画出）',
    netCharge: -1,
    atoms, bonds, lps, keyframes,
    orbitals: [
      { id: 'deprot', lobes: [{ between: ['C2', 'Hc2'], w: 0.42, ph: 1 }, { at: 'C1', dir: [0, -1, 0], len: 0.75, w: 0.46, ph: 1 }, { at: 'C1', dir: [0, 1, 0], len: 0.65, w: 0.42, ph: -1 }, { at: 'C3', dir: [0, -1, 0], len: 0.75, w: 0.46, ph: 1 }, { at: 'C3', dir: [0, 1, 0], len: 0.65, w: 0.42, ph: -1 }] },
      {
        id: 'sn2',
        lobes: [{ at: 'C2', dir: [0, 1, 0], len: 0.95, w: 0.55, ph: 1 }, { at: 'C2', dir: [0, -1, 0], len: 0.75, w: 0.48, ph: -1 }, { at: 'Cb', toward: 'C2', len: 0.9, w: 0.52, ph: 1 }, { at: 'Cb', toward: 'Br', len: 0.45, w: 0.32, ph: -1 }, { at: 'Br', toward: 'Cb', len: 0.55, w: 0.4, ph: -1 }, { at: 'Br', away: 'Cb', len: 0.8, w: 0.52, ph: 1 }],
        nodes: [{ between: ['Cb', 'Br'], f: 0.42, r: 0.6 }],
      },
    ],
    arrows: [
      { id: 'd1', from: { lp: 'x1' }, to: { atom: 'Hc2' } },
      { id: 'd2', from: { bond: ['C2', 'Hc2'] }, to: { bond: ['C1', 'C2'] }, bend: 0.45 },
      { id: 'd3', from: { bond: ['C1', 'O1'] }, to: { atom: 'O1' }, bend: 0.45 },
      { id: 'n1', from: { lp: 'o13' }, to: { bond: ['C1', 'O1'] } },
      { id: 'n2', from: { bond: ['C1', 'C2'] }, to: { bond: ['C2', 'Cb'] }, bend: 0.45 },
      { id: 'n3', from: { bond: ['Cb', 'Br'] }, to: { atom: 'Br' }, bend: 0.5 },
    ],
    centers: { ring: ['Cp1', 'Cp2', 'Cp3', 'Cp4', 'Cp5', 'Cp6'] },
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.45, type: 'R', label: '丙二酸二乙酯 + EtO⁻' },
        { id: 'TS1', x: 0.2, E: 0.58, type: 'TS', label: 'TS1‡' },
        { id: 'I1', x: 0.4, E: 0.36, type: 'I', label: '烯醇负离子' },
        { id: 'TS2', x: 0.6, E: 0.72, type: 'TS', label: 'TS2‡（SN2）' },
        { id: 'P', x: 1, E: 0.14, type: 'P', label: '苄基丙二酸二乙酯' },
      ],
    },
    view: { target: [0, 0.8, -0.4], dir: [0.3, 0.3, 0.9], dist: 20 },
  };
}

/* ---------- decarboxylation ---------- */
function decarb(): Partial<ReactionBody> {
  const memo: Record<string, Vec3> = {};
  /* frames: R (diacid + H2O), TS1 (6-membered cyclic), I1 (enediol + CO2), TS2 (water relay), P (acid) */
  const F: Pos[] = [];
  const C2C3 = [1.54, 2.0, 3.2, 3.6, 3.9];
  const C1C2 = [1.52, 1.44, 1.36, 1.43, 1.51];
  const C1O1 = [1.22, 1.28, 1.36, 1.29, 1.22];
  const HANG = [109.5, 113, 121, 115, 109.5];
  const TD = [90, 90, 90, 90, 90];
  for (let s = 0; s < 5; s++) {
    const p: Pos = {};
    p.C1 = [0, 0, 0];
    p.C2 = [C1C2[s], 0, 0];
    /* C1 carboxyl in the xz plane */
    p.O1 = vfrom(p.C1, [Math.cos(122 * D2R), 0, Math.sin(122 * D2R)], C1O1[s]);
    p.O1h = vfrom(p.C1, [Math.cos(-118 * D2R), 0, Math.sin(-118 * D2R)], s === 2 ? 1.36 : 1.33);
    p.H1h = nerf(p.C2, p.C1, p.O1h, 0.97, 108, 180);
    /* C2: C3 perpendicular to the C1 plane (dihedral 90), Cb and Hc1 at 90 ∓ 120; they flatten to 0 / 180 in the enol */
    const flat = s === 2 ? 1 : s === 1 || s === 3 ? 0.5 : 0;
    const tCb = -30 - 30 * flat;
    const tH = 210 - 30 * flat;
    p.C3 = nerf(p.O1, p.C1, p.C2, C2C3[s], s === 0 ? 108 : 104, TD[s]);
    p.Cb = nerf(p.O1, p.C1, p.C2, 1.51, HANG[s], tCb);
    p.Hc1 = nerf(p.O1, p.C1, p.C2, 1.09, HANG[s], tH);
    F[s] = p;
  }
  /* C3 carboxyl: O3h turned toward O1 so that H3h can bridge (six-membered ring) */
  const r0 = F[0];
  let best = 0;
  let bd = 1e9;
  for (let d = -180; d < 180; d += 5) {
    const q = nerf(r0.C1, r0.C2, r0.C3, 1.32, 112, d);
    const dd = Math.hypot(...vsub(q, r0.O1));
    if (dd < bd) {
      bd = dd;
      best = d;
    }
  }
  for (let s = 0; s < 5; s++) {
    const p = F[s];
    if (s === 0) {
      p.O3h = nerf(p.C1, p.C2, p.C3, 1.32, 112, best);
      p.O3 = nerf(p.C1, p.C2, p.C3, 1.21, 124, best + 180);
    } else {
      /* CO2: O3h–C3–O3 straightens out; moves away along C2→C3 */
      const a = vnorm(vsub(F[0].O3, F[0].O3h));
      const bend = s === 1 ? 0.5 : 1;
      const mid = p.C3;
      const t = vnorm(vsub(p.C3, p.C2));
      const ax = vnorm(vadd(vmul(a, 1), vmul(t, 0.0)));
      const o3h0 = vadd(mid, vsub(F[0].O3h, F[0].C3));
      const o30 = vadd(mid, vsub(F[0].O3, F[0].C3));
      p.O3h = vlerp(o3h0, vfrom(mid, vmul(ax, -1), 1.17), bend);
      p.O3 = vlerp(o30, vfrom(mid, ax, 1.17), bend);
    }
  }
  /* H3h: O3h → O1 (TS1), then O1 → water (TS2) */
  F[0].H3h = vfrom(F[0].O3h, vsub(F[0].O1, F[0].O3h), 0.99);
  F[1].H3h = vlerp(F[1].O3h, F[1].O1, 0.5);
  /* enol O–H points (in the C1 plane) away from C1, toward where the water sits */
  F[2].H3h = nerf(F[2].C2, F[2].C1, F[2].O1, 0.98, 110, 0);
  /* water: relay between the enol O–H and the π face of C2 (+y side of the C1 plane is where C3 was, so use −y) */
  const ny: Vec3 = vnorm(vcross(vsub(F[2].O1, F[2].C1), vsub(F[2].C2, F[2].C1)));
  const face = vdot(ny, vsub(F[0].C3, F[0].C2)) > 0 ? vmul(ny, -1) : ny;
  const W = (p: Pos, f: number): Vec3 => vadd(vadd(vlerp(p.O1, p.C2, 0.45), vmul(face, 2.4)), vmul(vnorm(vsub(p.O1, p.C1)), f));
  F[0].Ow = W(F[0], 1.6);
  F[1].Ow = W(F[1], 1.4);
  F[2].Ow = W(F[2], 1.2);
  F[3].Ow = W(F[3], 1.0);
  F[4].Ow = W(F[4], 1.4);
  for (let s = 0; s < 2; s++) {
    F[s].Hw1 = vfrom(F[s].Ow, vsub(F[2].C2, F[s].Ow), 0.97);
    F[s].Hw2 = vfrom(F[s].Ow, bent(vnorm(vsub(F[s].Hw1, F[s].Ow)), vmul(face, 1), 104.5), 0.97);
  }
  F[2].Hw1 = vfrom(F[2].Ow, vsub(F[2].C2, F[2].Ow), 0.97);
  F[2].Hw2 = vfrom(F[2].Ow, bent(vnorm(vsub(F[2].Hw1, F[2].Ow)), face, 104.5), 0.97);
  F[3].Hw1 = vlerp(F[3].Ow, F[3].C2, 0.5);
  F[3].H3h = vlerp(F[3].O1, F[3].Ow, 0.45);
  F[3].Hw2 = vfrom(F[3].Ow, bent(vnorm(vsub(F[3].Hw1, F[3].Ow)), face, 104.5), 0.97);
  F[4].Hw1 = vfrom(F[4].C2, fill1(F[4].C2, F[4].C1, F[4].Cb, F[4].Hc1), 1.09);
  F[4].H3h = vfrom(F[4].Ow, vsub(F[4].O1, F[4].Ow), 0.97);
  F[4].Hw2 = vfrom(F[4].Ow, bent(vnorm(vsub(F[4].H3h, F[4].Ow)), face, 104.5), 0.97);
  /* benzyl */
  F.forEach((p) => {
    p.Cp1 = nerf(p.C1, p.C2, p.Cb, 1.51, 113, 180);
    Object.assign(p, addH(p, [['C2', 'Cb'], ['Cb', 'Cp1'], ['C1', 'C2']], { Cb: ['Hb1', 'Hb2'] }, memo));
    phenyl(p, 'Cb', vsub(p.C2, p.Cb));
  });
  const atoms: AtomDef[] = [
    ...['C1', 'C2', 'C3', 'O1', 'O1h', 'O3', 'O3h', 'Cb', 'Ow'].map((id) => ({ id, el: id[0] === 'O' ? 'O' : 'C' })),
    ...['H1h', 'H3h', 'Hc1', 'Hb1', 'Hb2', 'Hw1', 'Hw2'].map((id) => ({ id, el: 'H' })),
    ...PH_ATOMS,
  ];
  const bonds: BondDef[] = [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C1', b: 'O1', o: 2 }, { a: 'C1', b: 'O1h', o: 1 }, { a: 'O1h', b: 'H1h', o: 1 },
    { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'O3', o: 2 }, { a: 'C3', b: 'O3h', o: 1 }, { a: 'O3h', b: 'H3h', o: 1 }, { a: 'O1', b: 'H3h', o: 0 },
    { a: 'C2', b: 'Hc1', o: 1 }, { a: 'C2', b: 'Cb', o: 1 }, { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, { a: 'Cb', b: 'Cp1', o: 1 },
    { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'C2', b: 'Hw1', o: 0 }, { a: 'Ow', b: 'H3h', o: 0 },
    ...PH_BONDS,
  ];
  const lps: LpDef[] = [
    { id: 'o11', atom: 'O1', away: 'C1', ang: 60, az: 0, ref: 'O1h' }, { id: 'o12', atom: 'O1', away: 'C1', ang: 60, az: 180, ref: 'O1h' },
    { id: 'h11', atom: 'O1h', tet: ['C1', 'H1h'], k: 0 }, { id: 'h12', atom: 'O1h', tet: ['C1', 'H1h'], k: 1 },
    { id: 'o31', atom: 'O3', away: 'C3', ang: 60, az: 0, ref: 'O3h' }, { id: 'o32', atom: 'O3', away: 'C3', ang: 60, az: 180, ref: 'O3h' },
    { id: 'h31', atom: 'O3h', tet: ['C3', 'H3h'], k: 0 }, { id: 'h32', atom: 'O3h', tet: ['C3', 'H3h'], k: 1 },
    { id: 'w1', atom: 'Ow', tet: ['Hw1', 'Hw2'], k: 0 }, { id: 'w2', atom: 'Ow', tet: ['Hw1', 'Hw2'], k: 1 },
  ];
  const keyframes: Keyframe[] = [
    {
      title: '苄基丙二酸（水解后）+ H₂O', pos: F[0], arrows: ['c1', 'c2', 'c3'], orbs: ['cyc'], ep: 0,
      text: '两个酯基在酸性水溶液中水解成羧酸（图中略去）。β-位有羰基的羧酸（丙二酸、β-酮酸）加热时容易脱羧：一个 COOH 的 O–H 与另一个 C=O 形成分子内氢键，构成六元环。',
      orb: '要断裂的 C2–C3 σ 键与 C1=O1 的 π* 平行（垂直于羧基平面，定性示意），所以 C–C 键的电子可以流入 C1=O1，形成 C=C。',
    },
    {
      title: '过渡态 TS1‡（六元环协同脱羧）', ts: true, pos: F[1], bonds: { 'O3h-H3h': 0.5, 'O1-H3h': 0.5, 'C2-C3': 0.5, 'C1-C2': 1.5, 'C1-O1': 1.5, 'C3-O3h': 1.5 }, arrows: ['c1', 'c2', 'c3'], orbs: ['cyc'], ep: 0.25,
      text: '协同的周环过程：O–H 的 H 转移到另一个羰基氧上，C2–C3 键断裂，CO₂ 离去，同时生成 C=C。只有两个羰基处于 1,3-关系时才能形成这种六元环。',
    },
    {
      title: '1,1-烯二醇 + CO₂', pos: F[2], bonds: { 'O3h-H3h': 0, 'O1-H3h': 1, 'C2-C3': 0, 'C1-C2': 2, 'C1-O1': 1, 'C3-O3h': 2 },
      lpSpec: { o11: { tet: ['C1', 'H3h'], k: 0 }, o12: { tet: ['C1', 'H3h'], k: 1 }, o31: { away: 'C3', ang: 60, az: 90, ref: 'C2' }, o32: { away: 'C3', ang: 60, az: 270, ref: 'C2' }, h32: { away: 'C3', ang: 60, az: 90, ref: 'O1' }, h31: { away: 'C3', ang: 60, az: 270, ref: 'O1' } },
      arrows: ['t1', 't2', 't3'], ep: 0.5,
      text: 'CO₂ 放出（熵增，不可逆）。得到的是羧酸的烯醇形式（1,1-烯二醇），它随后互变异构成羧酸。',
    },
    { title: '过渡态 TS2‡（水协助的互变异构）', ts: true, pos: F[3], bonds: { 'O1-H3h': 0.5, 'Ow-H3h': 0.5, 'Ow-Hw1': 0.5, 'C2-Hw1': 0.5, 'C1-C2': 1.5, 'C1-O1': 1.5 }, arrows: ['t1', 't2', 't3'], ep: 0.75, text: '图中用一个水分子同时接受 O–H 的质子并把另一个质子交给 C2（示意）；实际在酸性水溶液中多为分步：先 C-质子化，再 O-去质子化。' },
    {
      title: '3-苯基丙酸 + H₂O', pos: F[4], bonds: { 'O1-H3h': 0, 'Ow-H3h': 1, 'Ow-Hw1': 0, 'C2-Hw1': 1, 'C1-C2': 1, 'C1-O1': 2 },
      lpSpec: { o11: { away: 'C1', ang: 60, az: 0, ref: 'O1h' }, o12: { away: 'C1', ang: 60, az: 180, ref: 'O1h' }, w1: { tet: ['H3h', 'Hw2'], k: 0 }, w2: { tet: ['H3h', 'Hw2'], k: 1 } },
      ep: 1, text: '净结果：丙二酸二乙酯的 CH₂ 相当于“CH₂COOH”的合成等价物——RX → RCH₂COOH。乙酰乙酸乙酯同理得到甲基酮 RCH₂COCH₃。',
    },
  ];
  return {
    equation: 'PhCH₂CH(CO₂H)₂（由酯水解得到）→（加热）PhCH₂CH₂CO₂H + CO₂',
    netCharge: 0,
    atoms, bonds, lps, keyframes,
    orbitals: [
      {
        id: 'cyc',
        lobes: [{ between: ['C2', 'C3'], w: 0.45, ph: 1 }, { at: 'C1', toward: 'C3', len: 0.8, w: 0.48, ph: 1 }, { at: 'C1', away: 'C3', len: 0.6, w: 0.42, ph: -1 }, { at: 'O1', perp: ['C1', 'O1h'], len: 0.55, w: 0.38, ph: -1 }, { at: 'O1', perp: ['O1h', 'C1'], len: 0.55, w: 0.38, ph: 1 }],
        nodes: [{ between: ['C1', 'O1'], f: 0.45, r: 0.42 }],
      },
    ],
    arrows: [
      { id: 'c1', from: { bond: ['O3h', 'H3h'] }, to: { bond: ['C3', 'O3h'] }, bend: 0.45 },
      { id: 'c2', from: { bond: ['C2', 'C3'] }, to: { bond: ['C1', 'C2'] }, bend: 0.45 },
      { id: 'c3', from: { bond: ['C1', 'O1'] }, to: { bond: ['O1', 'H3h'] }, bend: 0.45 },
      { id: 't1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C2', 'Hw1'] }, bend: 0.45 },
      { id: 't2', from: { bond: ['Ow', 'Hw1'] }, to: { bond: ['Ow', 'H3h'] }, bend: 0.45 },
      { id: 't3', from: { bond: ['O1', 'H3h'] }, to: { bond: ['C1', 'O1'] }, bend: 0.45 },
    ],
    centers: { ring: ['Cp1', 'Cp2', 'Cp3', 'Cp4', 'Cp5', 'Cp6'] },
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.5, type: 'R', label: '苄基丙二酸' },
        { id: 'TS1', x: 0.25, E: 0.86, type: 'TS', label: '六元环 TS1‡' },
        { id: 'I1', x: 0.5, E: 0.42, type: 'I', label: '烯二醇 + CO₂' },
        { id: 'TS2', x: 0.75, E: 0.62, type: 'TS', label: 'TS2‡' },
        { id: 'P', x: 1, E: 0.12, type: 'P', label: '3-苯基丙酸 + CO₂' },
      ],
    },
    view: { target: [0.8, 0.3, 0], dir: [0.35, 0.45, 0.82], dist: 18 },
  };
}

const ALK = alkylation();
const rx: Reaction = {
  id: 'malonic-acetoacetic',
  module: 'carbonyl',
  ...(ALK as ReactionBody),
  caveats: ['Na⁺ 未画出；酯水解的多个步骤略去，“脱羧”阶段从二酸开始。', '各步能量高低为定性示意。'],
  factors: [
    {
      id: 'stage', label: '阶段（Stage）', def: 0,
      options: [
        { label: '① 去质子化与烷基化', variant: '', text: '丙二酸酯烯醇负离子对卤代烃做 SN2 烷基化（伯、仲卤代烃；叔卤代烃会发生消除）。' },
        { label: '② 水解后加热脱羧', variant: 'decarb', text: '1,3-二羰基的羧酸经六元环过渡态失去 CO₂，再互变异构为羧酸。' },
      ],
    },
    {
      id: 'sub', label: '起始物（Starting material）', def: 0,
      options: [
        { label: '丙二酸二乙酯 → 羧酸', text: '最终产物 RCH₂CO₂H（取代乙酸）。' },
        { label: '乙酰乙酸乙酯 → 甲基酮', dE: { TS1: -0.02 }, text: '乙酰乙酸乙酯（pKa ≈ 11）同样烷基化；水解得到 β-酮酸，脱羧经同样的六元环过渡态，最终得到 RCH₂COCH₃。' },
      ],
    },
    {
      id: 'rx', label: '烷基化试剂（Alkyl halide）', def: 0,
      options: [
        { label: '苄基 / 伯卤代烃', text: 'SN2 顺利。' },
        { label: '叔卤代烃', dE: { TS2: 0.35 }, text: '空间位阻使 SN2 不能进行，烯醇负离子作为碱引起 E2 消除。', jump: 'e2' },
      ],
    },
  ],
  variantFactor: 'stage',
  variants: { decarb: decarb() },
};
export default rx;
