import type { AtomDef, BondDef, CycleDef, LpDef, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, fill2, tet3, vadd, vcross, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Tsuji–Trost allylic alkylation: cyclohex-2-enyl acetate + Na⁺ ⁻CH(CO2Me)2 →（Pd(PPh3)4）
 * 3-(malonyl)cyclohexene + NaOAc, with net retention (two inversions).
 * Steps: η²-coordination of Pd(0)L2 on the face anti to OAc → ionization (Pd displaces OAc⁻ with inversion,
 *        η³-allyl Pd(II)⁺) → soft nucleophile attacks the allyl terminus from the face anti to Pd (second inversion)
 *        → η²-product → decomplexation. PPh3 drawn as PMe3.
 * The ring lies near the xy plane; OAc and the nucleophile are on the −z face, Pd on the +z face.
 */
const Z: Vec3 = [0, 0, 1];
const dir = (a: number, r = 1): Vec3 => [r * Math.cos(a * D2R), r * Math.sin(a * D2R), 0];
const lerpV = (a: Vec3, b: Vec3, t: number): Vec3 => vadd(vmul(a, 1 - t), vmul(b, t));
function nerf(a: Vec3, b: Vec3, c: Vec3, len: number, ang: number, dih: number): Vec3 {
  const bc = vnorm(vsub(c, b));
  const n = vnorm(vcross(vsub(b, a), bc));
  const m = vcross(n, bc);
  const A = ang * D2R;
  const T = dih * D2R;
  return vadd(c, vadd(vmul(bc, -len * Math.cos(A)), vadd(vmul(m, len * Math.sin(A) * Math.cos(T)), vmul(n, len * Math.sin(A) * Math.sin(T)))));
}

/* ring: C2 at 90°, C1 at 150°, C3 at 30°; C4–C6 CH2, C5 puckered towards +z (away from the −z face) */
const RING: Pos = {
  C2: dir(90, 1.42), C1: dir(150, 1.45), C3: dir(30, 1.45), C6: vadd(dir(210, 1.47), [0, 0, 0.25]), C4: vadd(dir(-30, 1.47), [0, 0, 0.25]), C5: vadd(dir(270, 1.47), [0, 0, 0.55]),
};
/* sp3 carbon: of the two free tetrahedral directions, the one towards −z (down) and the other (up) */
const sp3 = (c: string, a: string, b: string, R: Pos) => {
  const [d1, d2] = fill2(R[c], R[a], R[b]);
  return d1[2] < d2[2] ? { dn: d1, up: d2 } : { dn: d2, up: d1 };
};
const C1s = sp3('C1', 'C2', 'C6', RING);
const C3s = sp3('C3', 'C2', 'C4', RING);
const sp2Up = (c: string, a: string, b: string, R: Pos): Vec3 => vnorm(vsub(vmul(vadd(R[a], R[b]), 0.5), R[c])).map((v) => -v) as Vec3;

/* acetate on C1 (−z face) */
const acetate = (Oa: Vec3, C1: Vec3): Pos => {
  const u = vnorm(vsub(Oa, C1));
  const perp = vnorm(vcross(u, vnorm(vcross(u, [1, 0, 0]))));
  const Cac = vfrom(Oa, vadd(vmul(u, 0.45), vmul(perp, 0.89)), 1.34);
  const Oc = nerf(C1, Oa, Cac, 1.21, 123, 0);
  const Cme = nerf(C1, Oa, Cac, 1.5, 111, 180);
  return { Oa, Cac, Oc, Cme };
};
/* malonate: Cn with H and two CO2Me; axis = direction from Cn towards C3; pyr 0 (planar anion) → 1 (sp3) */
function malonate(Cn: Vec3, axis: Vec3, pyr: number): Pos {
  const A = vnorm(axis);
  const [p, q] = [vnorm(vcross(A, [1, 0, 0])), vnorm(vcross(A, vnorm(vcross(A, [1, 0, 0]))))];
  const d = (g: number) => vnorm(vadd(vmul(vadd(vmul(p, Math.cos(g * D2R)), vmul(q, Math.sin(g * D2R))), 0.943 * pyr + (1 - pyr)), vmul(A, -0.333 * pyr)));
  const o: Pos = { Cn, Hn: vfrom(Cn, d(0), 1.09), Ce1: vfrom(Cn, d(120), 1.5), Ce2: vfrom(Cn, d(240), 1.5) };
  for (const k of ['1', '2']) {
    const Ce = o['Ce' + k];
    const flip = k === '2' ? 180 : 0;
    o['Od' + k] = nerf(o.Hn, Cn, Ce, 1.21, 124, flip);
    o['Os' + k] = nerf(o.Hn, Cn, Ce, 1.34, 112, 180 + flip);
    o['Cs' + k] = nerf(Cn, Ce, o['Os' + k], 1.44, 116, 180);
  }
  return o;
}

/* Pd positions */
const mid = (a: Vec3, b: Vec3) => vmul(vadd(a, b), 0.5);
const PdEta2a = vadd(mid(RING.C2, RING.C3), [0.15, 0.3, 2.08]);
const PdEta3 = vadd(vmul(vadd(vadd(RING.C1, RING.C2), RING.C3), 1 / 3), [0, 0.35, 1.95]);
const PdEta2b = vadd(mid(RING.C1, RING.C2), [-0.15, 0.3, 2.08]);
const PdFar: Vec3 = vadd(PdEta2a, [0.4, 0.8, 3.2]);
const PA = 70;
const RL1 = 40;
const RL2 = 80;
const ligs = (Pd: Vec3): Pos => {
  const o: Pos = { Pd };
  const dirs: Vec3[] = [vnorm([-Math.sin(PA * D2R), 0.45, Math.cos(PA * D2R)]), vnorm([Math.sin(PA * D2R), 0.45, Math.cos(PA * D2R)])];
  dirs.forEach((u, i) => {
    const t = String(i + 1);
    const P = vfrom(Pd, u, 2.3);
    o['P' + t] = P;
    tet3(u, Z, i ? RL2 : RL1).forEach((d, k) => {
      const c = `M${t}${'abc'[k]}`;
      o[c] = vfrom(P, d, 1.82);
      tet3(d, Z, 60).forEach((h, j) => (o[c + (j + 1)] = vfrom(o[c], h, 1.09)));
    });
  });
  return o;
};

/* ---------- frames ---------- */
const OaOn = vfrom(RING.C1, C1s.dn, 1.45);
const OaOff = vadd(RING.C1, [-1.4, -0.6, -3.4]);
const NaR: Vec3 = [0, 0, 0];
const NA_MAL = NaR;
const CnR: Vec3 = [1.8, 0.2, -4.9];
const CnT = vfrom(RING.C3, C3s.dn, 2.25);
const CnP = vfrom(RING.C3, C3s.dn, 1.55);
const H1On = vfrom(RING.C1, C1s.up, 1.09);
const H3On = vfrom(RING.C3, C3s.up, 1.09);
const H1sp2 = vfrom(RING.C1, sp2Up('C1', 'C2', 'C6', RING), 1.08);
const H3sp2 = vfrom(RING.C3, sp2Up('C3', 'C2', 'C4', RING), 1.08);
interface Fr { Pd: Vec3; Oa: Vec3; Cn: Vec3; pyr: number; H1: Vec3; H3: Vec3; Na: Vec3 }
const FR: Fr[] = [
  { Pd: PdFar, Oa: OaOn, Cn: CnR, pyr: 0, H1: H1On, H3: H3sp2, Na: NaR },
  { Pd: lerpV(PdFar, PdEta2a, 0.55), Oa: OaOn, Cn: CnR, pyr: 0, H1: H1On, H3: H3sp2, Na: NaR },
  { Pd: PdEta2a, Oa: OaOn, Cn: CnR, pyr: 0, H1: H1On, H3: H3sp2, Na: NaR },
  { Pd: lerpV(PdEta2a, PdEta3, 0.6), Oa: vfrom(RING.C1, C1s.dn, 2.1), Cn: CnR, pyr: 0, H1: lerpV(H1On, H1sp2, 0.5), H3: H3sp2, Na: NaR },
  { Pd: PdEta3, Oa: OaOff, Cn: lerpV(CnR, CnT, 0.4), pyr: 0, H1: H1sp2, H3: H3sp2, Na: NaR },
  { Pd: lerpV(PdEta3, PdEta2b, 0.45), Oa: OaOff, Cn: CnT, pyr: 0.5, H1: H1sp2, H3: lerpV(H3sp2, H3On, 0.5), Na: NaR },
  { Pd: PdEta2b, Oa: OaOff, Cn: CnP, pyr: 1, H1: H1sp2, H3: H3On, Na: NaR },
  { Pd: lerpV(PdEta2b, vadd(PdEta2b, [-0.5, 0.9, 3.0]), 0.55), Oa: OaOff, Cn: CnP, pyr: 1, H1: H1sp2, H3: H3On, Na: NaR },
  { Pd: vadd(PdEta2b, [-0.5, 0.9, 3.0]), Oa: OaOff, Cn: CnP, pyr: 1, H1: H1sp2, H3: H3On, Na: NaR },
];
const memo: Record<string, Vec3> = {};
const P = FR.map((f) => {
  const o: Pos = { ...RING, ...ligs(f.Pd), ...acetate(f.Oa, RING.C1), ...malonate(f.Cn, vsub(RING.C3, f.Cn), f.pyr), H1: f.H1, H3: f.H3 };
  /* Na⁺: behind the malonate while it is an anion, then next to the acetate oxygens */
  o.Na = f.Na === NA_MAL ? vfrom(o.Cn, vsub(o.Cn, RING.C3), 2.9) : ((): Vec3 => {
          let n = vnorm(vcross(vsub(o.Oa, o.Cac), vsub(o.Oc, o.Cac)));
          if (n[2] > 0) n = vmul(n, -1);
          const m = vmul(vadd(o.Oa, o.Oc), 0.5);
          return vadd(vfrom(m, vsub(m, o.Cac), 0.9), vmul(n, 1.9));
        })();
  o.H2 = vfrom(RING.C2, sp2Up('C2', 'C1', 'C3', RING), 1.08);
  return addH(
    o,
    [['C3', 'C4'], ['C4', 'C5'], ['C5', 'C6'], ['C6', 'C1'], ['Cac', 'Cme'], ['Os1', 'Cs1'], ['Os2', 'Cs2']],
    { C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'], C6: ['H6a', 'H6b'], Cme: ['Hc1', 'Hc2', 'Hc3'], Cs1: ['Hs1', 'Hs2', 'Hs3'], Cs2: ['Hs4', 'Hs5', 'Hs6'] },
    memo,
  );
});

/* ---------- atoms & bonds ---------- */
const atoms: AtomDef[] = [{ id: 'Pd', el: 'Pd' }, { id: 'Na', el: 'Na' }];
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
['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Cac', 'Cme', 'Cn', 'Ce1', 'Ce2', 'Cs1', 'Cs2'].forEach((id) => atoms.push({ id, el: 'C' }));
['Oa', 'Oc', 'Od1', 'Od2', 'Os1', 'Os2'].forEach((id) => atoms.push({ id, el: 'O' }));
['H1', 'H2', 'H3', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b', 'Hc1', 'Hc2', 'Hc3', 'Hn', 'Hs1', 'Hs2', 'Hs3', 'Hs4', 'Hs5', 'Hs6'].forEach((id) => atoms.push({ id, el: 'H' }));
bonds.push(
  { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 2 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
  { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C3', b: 'H3', o: 1 },
  { a: 'C4', b: 'H4a', o: 1 }, { a: 'C4', b: 'H4b', o: 1 }, { a: 'C5', b: 'H5a', o: 1 }, { a: 'C5', b: 'H5b', o: 1 }, { a: 'C6', b: 'H6a', o: 1 }, { a: 'C6', b: 'H6b', o: 1 },
  { a: 'C1', b: 'Oa', o: 1 }, { a: 'Oa', b: 'Cac', o: 1 }, { a: 'Cac', b: 'Oc', o: 2 }, { a: 'Cac', b: 'Cme', o: 1 }, { a: 'Cme', b: 'Hc1', o: 1 }, { a: 'Cme', b: 'Hc2', o: 1 }, { a: 'Cme', b: 'Hc3', o: 1 },
  { a: 'Cn', b: 'Hn', o: 1 }, { a: 'Cn', b: 'Ce1', o: 1 }, { a: 'Cn', b: 'Ce2', o: 1 },
  { a: 'Ce1', b: 'Od1', o: 2 }, { a: 'Ce1', b: 'Os1', o: 1 }, { a: 'Os1', b: 'Cs1', o: 1 }, { a: 'Ce2', b: 'Od2', o: 2 }, { a: 'Ce2', b: 'Os2', o: 1 }, { a: 'Os2', b: 'Cs2', o: 1 },
  { a: 'Cs1', b: 'Hs1', o: 1 }, { a: 'Cs1', b: 'Hs2', o: 1 }, { a: 'Cs1', b: 'Hs3', o: 1 }, { a: 'Cs2', b: 'Hs4', o: 1 }, { a: 'Cs2', b: 'Hs5', o: 1 }, { a: 'Cs2', b: 'Hs6', o: 1 },
  { a: 'Pd', b: 'C1', o: 0 }, { a: 'Pd', b: 'C2', o: 0 }, { a: 'Pd', b: 'C3', o: 0 }, { a: 'C3', b: 'Cn', o: 0 },
);
const esterLps = (k: string): LpDef[] => [
  { id: `od${k}a`, atom: 'Od' + k, away: 'Ce' + k, ang: 60, az: 0, ref: 'Os' + k }, { id: `od${k}b`, atom: 'Od' + k, away: 'Ce' + k, ang: 60, az: 180, ref: 'Os' + k },
  { id: `os${k}a`, atom: 'Os' + k, tet: ['Ce' + k, 'Cs' + k], k: 0 }, { id: `os${k}b`, atom: 'Os' + k, tet: ['Ce' + k, 'Cs' + k], k: 1 },
];
const lps: LpDef[] = [
  { id: 'oa1', atom: 'Oa', tet: ['C1', 'Cac'], k: 0 }, { id: 'oa2', atom: 'Oa', tet: ['C1', 'Cac'], k: 1 }, { id: 'oa3', atom: 'Oa', toward: 'C1', on: 0 },
  { id: 'oc1', atom: 'Oc', away: 'Cac', ang: 60, az: 0, ref: 'Oa' }, { id: 'oc2', atom: 'Oc', away: 'Cac', ang: 60, az: 180, ref: 'Oa' },
  { id: 'cnLP', atom: 'Cn', toward: 'C3' },
  ...esterLps('1'),
  ...esterLps('2'),
];
const nt = (t: string): NoteDef[] => [{ id: 'ox', at: 'Pd', off: [0, 1.6, 1.2], text: t }];
const qR = { Na: '+', Cn: '−' };

const cycle: CycleDef = {
  title: '催化循环（Catalytic cycle）',
  nodes: [
    { id: 'pd0', label: 'Pd(0)L₂', ox: 'Pd(0)', e: 14, ep: 0 },
    { id: 'eta2', label: 'η²-烯烃 Pd(0)', ox: 'Pd(0)', e: 16, ep: 0.24 },
    { id: 'eta3', label: '[η³-烯丙基 PdL₂]⁺', ox: 'Pd(II)', e: 16, ep: 0.5 },
    { id: 'prod', label: 'η²-产物 Pd(0)', ox: 'Pd(0)', e: 16, ep: 0.76 },
  ],
  steps: ['反面 η² 配位', '离子化（第一次翻转）', '亲核进攻（第二次翻转）', '产物解离'],
};

const rx: Reaction = {
  id: 'tsuji-trost',
  module: 'organometallic',
  netCharge: 0,
  equation: '乙酸环己-2-烯酯 + Na⁺ ⁻CH(CO₂Me)₂ →（Pd(PPh₃)₄）3-[CH(CO₂Me)₂]环己烯 + NaOAc（构型保持；PPh₃ 画成 PMe₃）',
  view: { target: [0.4, 0.4, -0.8], dir: [0.45, -0.7, 0.55], dist: 24 },
  atoms,
  bonds,
  centers: { allyl: ['C1', 'C2', 'C3'] },
  lps,
  orbitals: [
    {
      id: 'ion',
      lobes: [
        { at: 'Pd', toward: 'C1', len: 0.9, w: 0.55, ph: 1 },
        { at: 'C1', away: 'Oa', len: 0.6, w: 0.4, ph: 1 }, { at: 'C1', toward: 'Oa', len: 0.5, w: 0.36, ph: -1 }, { at: 'Oa', toward: 'C1', len: 0.55, w: 0.38, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'Oa'], f: 0.45, r: 0.45 }],
    },
    {
      id: 'allyl',
      lobes: [
        { at: 'C1', dir: [0, 0, -1], len: 0.65, w: 0.42, ph: 1 }, { at: 'C1', dir: Z, len: 0.65, w: 0.42, ph: -1 },
        { at: 'C3', dir: [0, 0, -1], len: 0.65, w: 0.42, ph: -1 }, { at: 'C3', dir: Z, len: 0.65, w: 0.42, ph: 1 },
        { at: 'Cn', toward: 'C3', len: 0.8, w: 0.48, ph: -1 },
      ],
      nodes: [{ at: 'C2', normal: [1, 0, 0], r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'k1', from: { bond: ['C2', 'C3'] }, to: { atom: 'Pd' }, bend: 0.4 },
    { id: 'o1', from: { bond: ['C2', 'C3'] }, to: { bond: ['C1', 'C2'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'o2', from: { bond: ['C1', 'Oa'] }, to: { atom: 'Oa' }, bend: 0.45 },
    { id: 'n1', from: { lp: 'cnLP' }, to: { bond: ['C3', 'Cn'] }, bend: 0.35 },
    { id: 'n2', from: { bond: ['C2', 'C3'] }, to: { bond: ['C1', 'C2'] }, side: [0, 0, -1], bend: 0.45 },
    { id: 'd1', from: { bond: ['Pd', 'C2'] }, to: { bond: ['C1', 'C2'] }, bend: 0.4 },
  ],
  keyframes: [
    {
      title: '乙酸环己烯酯 + Pd(0)L₂ + 丙二酸酯钠', pos: P[0], q: qR, arrows: ['k1'], notes: nt('Pd(0) · 14 e⁻'), ep: 0,
      text: 'OAc 在环的下面（−z 面）。Pd(0)L₂ 从上面（与离去基相反的一面）靠近 C=C。',
    },
    { title: 'η² 配位（TS1‡）', ts: true, pos: P[1], bonds: { 'Pd-C2': 0.25, 'Pd-C3': 0.25 }, q: qR, arrows: ['k1'], notes: nt('Pd(0)'), ep: 0.12, text: 'Pd 与 C=C 的上表面结合。' },
    {
      title: 'η²-烯烃 Pd(0) 络合物', pos: P[2], bonds: { 'Pd-C2': 0.5, 'Pd-C3': 0.5, 'C2-C3': 1.5 }, q: qR, arrows: ['o1', 'o2'], orbs: ['ion'], notes: nt('Pd(0) · 16 e⁻'), ep: 0.24,
      text: 'Pd 在上、OAc 在下：Pd 从离去基的背面进攻 C1。',
      orb: 'Pd 的满 d 轨道（定性示意）与 C1–O σ* 的背面一叶同相重叠，类似 SN2 的背面进攻。',
    },
    {
      title: '离子化（TS2‡，第一次翻转）', ts: true, pos: P[3], bonds: { 'C1-Oa': 0.5, 'Pd-C1': 0.3, 'Pd-C2': 0.45, 'Pd-C3': 0.45, 'C1-C2': 1.25, 'C2-C3': 1.75 }, lp: { oa3: 0.5 }, q: { ...qR, Oa: 'δ−', Pd: 'δ+' }, arrows: ['o1', 'o2'], orbs: ['ion'], notes: nt('Pd(0)→Pd(II)'), ep: 0.37,
      text: 'C1–OAc 断开，乙酸根从下面离开；Pd 从上面与 C1 成键。',
    },
    {
      title: '[η³-烯丙基 PdL₂]⁺ + AcO⁻', pos: P[4], bonds: { 'C1-Oa': 0, 'Pd-C1': 0.5, 'Pd-C2': 0.4, 'Pd-C3': 0.5, 'C1-C2': 1.5, 'C2-C3': 1.5 }, lp: { oa3: 1 }, q: { ...qR, Oa: '−', Pd: '+' }, arrows: ['n1', 'n2'], orbs: ['allyl'], notes: nt('Pd(II) · 16 e⁻'), ep: 0.5,
      text: 'η³-烯丙基钯阳离子（Pd(II)），Pd 在环的上方。软的稳定碳负离子（丙二酸酯）不与 Pd 配位，而从下面（Pd 的背面）进攻烯丙基末端。Pd⁺ 为整个配合物的电荷记账。',
      orb: '烯丙基 π 体系（定性示意，LUMO 在两端 C1、C3 有大系数、C2 处为节点）接受碳负离子的孤对电子。',
    },
    {
      title: '亲核进攻（TS3‡，第二次翻转）', ts: true, pos: P[5], bonds: { 'C3-Cn': 0.5, 'Pd-C3': 0.25, 'Pd-C1': 0.5, 'Pd-C2': 0.45, 'C1-C2': 1.75, 'C2-C3': 1.25 }, lp: { cnLP: 0.5 }, q: { Na: '+', Oa: '−', Cn: 'δ−', Pd: 'δ+' }, arrows: ['n1', 'n2'], orbs: ['allyl'], notes: nt('Pd(II)→Pd(0)'), ep: 0.63,
      text: '碳负离子从下面进攻 C3（外层进攻），Pd 被还原为 Pd(0)。两种末端（C1 / C3）都可被进攻，本例画成进攻 C3。',
    },
    {
      title: 'η²-产物 Pd(0) 络合物', pos: P[6], bonds: { 'C3-Cn': 1, 'Pd-C3': 0, 'Pd-C1': 0.5, 'Pd-C2': 0.5, 'C1-C2': 1.5, 'C2-C3': 1 }, lp: { cnLP: 0 }, q: { Na: '+', Oa: '−' }, arrows: ['d1'], notes: nt('Pd(0) · 16 e⁻'), ep: 0.76,
      text: '新的 C–C 键在下面，与原来 OAc 在同一面：两次翻转，净构型保持。',
    },
    { title: '产物解离（TS4‡）', ts: true, pos: P[7], bonds: { 'Pd-C1': 0.25, 'Pd-C2': 0.25, 'C1-C2': 1.75 }, q: { Na: '+', Oa: '−' }, arrows: ['d1'], notes: nt('Pd(0)'), ep: 0.88, text: 'Pd(0)L₂ 离开。' },
    {
      title: '产物 + Pd(0)L₂ + NaOAc', pos: P[8], bonds: { 'Pd-C1': 0, 'Pd-C2': 0, 'C1-C2': 2 }, q: { Na: '+', Oa: '−' }, notes: nt('Pd(0) · 14 e⁻'), ep: 1,
      text: '得到 2-(环己-2-烯基)丙二酸二甲酯，取代基与原 OAc 处于同一面（顺式取代时尤其明显）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.55, type: 'R', label: 'Pd(0)' },
      { id: 'TS1', x: 0.12, E: 0.6, type: 'TS', label: '‡' },
      { id: 'I1', x: 0.24, E: 0.45, type: 'I', label: 'η²' },
      { id: 'TS2', x: 0.37, E: 0.68, type: 'TS', label: '离子化‡' },
      { id: 'I2', x: 0.5, E: 0.4, type: 'I', label: 'η³-烯丙基' },
      { id: 'TS3', x: 0.63, E: 0.6, type: 'TS', label: 'Nu‡' },
      { id: 'I3', x: 0.76, E: 0.18, type: 'I', label: 'η²-产物' },
      { id: 'TS4', x: 0.88, E: 0.26, type: 'TS', label: '‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '产物' },
    ],
  },
  cycle,
  caveats: [
    '本页为软亲核试剂（pKa 小于约 25 的稳定碳负离子）的外层进攻：两次翻转、净保持。硬亲核试剂（如有机锌、格氏试剂）先转金属化到 Pd 上，再还原消除（内层，净翻转）。',
    'PPh₃ 画成 PMe₃，Pd(PPh₃)₄ 解离为 Pd(0)L₂ 的过程未画出；Na⁺ 与负离子之间为离子作用，不画键。Pd⁺ 为阳离子配合物整体电荷的记账。',
    'η³-烯丙基中 Pd–C 键级画成约 0.5 / 0.4 / 0.5，只表示定性。',
  ],
  factors: [
    {
      id: 'nu', label: '亲核试剂（Nucleophile）', def: 0,
      options: [
        { label: '软：丙二酸酯（本例）', text: '外层进攻 Pd 的背面：两次翻转，净构型保持。' },
        { label: '硬：PhZnCl / RMgX', dE: { TS3: 0.1 }, text: '先转金属化到 Pd 上，再从 Pd 的同侧还原消除：一次翻转，净构型翻转（机理改变）。' },
      ],
    },
    {
      id: 'reg', label: '区域选择性（Regioselectivity）', def: 0,
      options: [
        { label: '对称烯丙基（本例）', text: 'C1 与 C3 等价，产物相同。' },
        { label: '不对称烯丙基', text: '软亲核试剂通常进攻位阻小的一端；配体（如 Trost 配体）与底物会改变区域选择性。' },
      ],
    },
    {
      id: 'cmp', label: '比较：直接 SN2 / SN2′', def: 0,
      options: [
        { label: 'Pd 催化（本例）', text: '两次翻转，净保持。' },
        { label: '无 Pd，直接 SN2', dE: { TS2: 0.4 }, text: '乙酸根是差的离去基，直接取代很慢；若发生，则为一次翻转（净翻转）。', jump: 'sn2' },
        { label: 'SN2′（烯丙位）', text: '亲核试剂进攻双键末端、双键迁移。', jump: 'sn2-prime' },
      ],
    },
  ],
};
export default rx;
