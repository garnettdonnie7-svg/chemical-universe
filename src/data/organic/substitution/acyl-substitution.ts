import type { Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, lerp, merge, tet3, vadd, vcross, vfrom, vlen, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { XH2, avgPos } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
/* trigonal directions of the acyl carbon (in the xy plane): carbonyl O, methyl, ester O */
const sO: Vec3 = [0, 1, 0];
const sM = vnorm([-0.866, -0.5, 0]);
const sE = vnorm([0.866, -0.5, 0]);
/* direction s bent toward the tetrahedral position (4th group on +z) by sp3 character m */
const td = (s: Vec3, m: number) => vnorm(vlerp(s, vsub(vmul(s, 0.943), vmul(Z, 1 / 3)), m));
const methyl = (C: Vec3, d: Vec3, pre: string): Pos => {
  const o: Pos = {};
  tet3(d, Z, 0).forEach((h, k) => (o[pre + (k + 1)] = vfrom(C, h, 1.09)));
  return o;
};
/* methyl acetate core with Cc at the origin; m = sp3 character at Cc */
function core(m: number, o: { dO?: number; dE?: number; noOe?: boolean } = {}): Pos {
  const p: Pos = { Cc: [0, 0, 0] };
  p.Oc = vfrom(p.Cc, td(sO, m), o.dO ?? lerp(1.21, 1.4, m));
  const dM = td(sM, m);
  p.Cm = vfrom(p.Cc, dM, 1.5);
  Object.assign(p, methyl(p.Cm, dM, 'Hm'));
  if (!o.noOe) {
    p.Oe = vfrom(p.Cc, td(sE, m), o.dE ?? lerp(1.34, 1.43, m));
    const back = vnorm(vsub(p.Cc, p.Oe));
    const dCe = bent(back, Y, 116);
    p.Ce = vfrom(p.Oe, dCe, 1.43);
    Object.assign(p, methyl(p.Ce, dCe, 'He'));
  }
  return p;
}
const meO = (Oe: Vec3, dCe: Vec3): Pos => merge<Pos>({ Oe, Ce: vfrom(Oe, dCe, 1.42) }, methyl(vfrom(Oe, dCe, 1.42), dCe, 'He'));
const dOut = vnorm([0.5, -0.29, -0.82]);
const dCeOut = vnorm([0.4, -0.6, -0.7]);
const planarAcid = (dO: number) => core(0, { noOe: true, dO });
const esterAtoms = [
  { id: 'Cc', el: 'C' }, { id: 'Oc', el: 'O' }, { id: 'Cm', el: 'C' }, { id: 'Hm1', el: 'H' }, { id: 'Hm2', el: 'H' }, { id: 'Hm3', el: 'H' },
  { id: 'Oe', el: 'O' }, { id: 'Ce', el: 'C' }, { id: 'He1', el: 'H' }, { id: 'He2', el: 'H' }, { id: 'He3', el: 'H' },
];
const esterBonds = [
  { a: 'Cc', b: 'Oc', o: 2 }, { a: 'Cc', b: 'Cm', o: 1 }, { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
  { a: 'Cc', b: 'Oe', o: 1 }, { a: 'Oe', b: 'Ce', o: 1 }, { a: 'Ce', b: 'He1', o: 1 }, { a: 'Ce', b: 'He2', o: 1 }, { a: 'Ce', b: 'He3', o: 1 },
];
const TI_ORB = {
  id: 'ti',
  lobes: [
    { at: 'Oc', away: 'Cc', len: 0.8, w: 0.5, ph: -1 as const }, { at: 'Cc', away: 'Oe', len: 0.9, w: 0.55, ph: -1 as const }, { at: 'Cc', toward: 'Oe', len: 0.45, w: 0.32, ph: 1 as const },
    { at: 'Oe', toward: 'Cc', len: 0.5, w: 0.36, ph: -1 as const }, { at: 'Oe', away: 'Cc', len: 0.75, w: 0.48, ph: 1 as const },
  ],
  nodes: [{ between: ['Cc', 'Oe'] as [string, string], f: 0.5, r: 0.55 }],
};

/* ---------------- base-promoted (saponification) ---------------- */
function baseV(): ReactionBody {
  const OhUp = (d: number): Pos => ({ Oh: vfrom([0, 0, 0], Z, d), Hh: vfrom(vfrom([0, 0, 0], Z, d), vnorm([0.3, 0.4, 0.87]), 0.97) });
  const k3 = core(0.6, { dE: 2.0 });
  k3.Oe = vfrom([0, 0, 0], td(sE, 1), 2.0);
  Object.assign(k3, meO(k3.Oe, bent(vnorm(vsub([0, 0, 0], k3.Oe)), Y, 116)));
  const OhK3 = vfrom([0, 0, 0], vnorm(vlerp(Z, sE, 0.45)), 1.4);
  const Oh4 = vfrom([0, 0, 0], sE, 1.35);
  const Oe4 = vfrom([0, 0, 0], dOut, 3.4);
  const u = vnorm(vsub(Oe4, Oh4));
  const acid = planarAcid(1.21);
  const P: Pos[] = [
    merge(core(0), OhUp(3.2)),
    merge(core(0.35), OhUp(1.95)),
    merge(core(1), OhUp(1.43)),
    merge(k3, { Oh: OhK3, Hh: vfrom(OhK3, vnorm([0.3, 0.4, 0.87]), 0.97) }),
    merge(acid, { Oh: Oh4, Hh: vfrom(Oh4, u, 0.97) }, meO(Oe4, dCeOut)),
    merge(acid, { Oh: Oh4, Hh: vfrom(Oh4, u, 1.25) }, meO(vfrom(Oh4, u, 2.45), dCeOut)),
    merge(acid, { Oh: Oh4, Hh: vfrom(Oh4, u, 2.63) }, meO(vfrom(Oh4, u, 3.6), dCeOut)),
  ];
  return {
    equation: 'CH₃COOCH₃ + HO⁻ → CH₃COO⁻ + CH₃OH（皂化, saponification）',
    netCharge: -1,
    view: { target: [0.4, 0, 0.4], dir: [0.4, 0.35, 1], dist: 14 },
    atoms: [...esterAtoms, { id: 'Oh', el: 'O' }, { id: 'Hh', el: 'H' }],
    bonds: [...esterBonds, { a: 'Cc', b: 'Oh', o: 0 }, { a: 'Oh', b: 'Hh', o: 1 }, { a: 'Oe', b: 'Hh', o: 0 }],
    centers: {},
    lps: [
      { id: 'oc1', atom: 'Oc', away: 'Cc', ang: 60, az: 0, ref: 'Cm' },
      { id: 'oc2', atom: 'Oc', away: 'Cc', ang: 60, az: 180, ref: 'Cm' },
      { id: 'oc3', atom: 'Oc', away: 'Cc', ang: 90, az: 90, ref: 'Cm', on: 0 },
      { id: 'ohA', atom: 'Oh', toward: 'Cc' },
      { id: 'ohB', atom: 'Oh', tet: ['Cc', 'Hh'], k: 0 },
      { id: 'ohC', atom: 'Oh', tet: ['Cc', 'Hh'], k: 1 },
      { id: 'ohD', atom: 'Oh', toward: 'Hh', on: 0 },
      { id: 'oeA', atom: 'Oe', tet: ['Cc', 'Ce'], k: 0 },
      { id: 'oeB', atom: 'Oe', tet: ['Cc', 'Ce'], k: 1 },
      { id: 'oeC', atom: 'Oe', toward: 'Cc', on: 0 },
    ],
    orbitals: [
      { id: 'nu', lobes: [{ at: 'Oh', toward: 'Cc', len: 1.1, w: 0.6, ph: -1 }] },
      {
        id: 'pistar',
        lobes: [
          { at: 'Cc', dir: [0, 0, 1], len: 1.15, w: 0.7, ph: -1 }, { at: 'Cc', dir: [0, 0, -1], len: 1.15, w: 0.7, ph: 1 },
          { at: 'Oc', dir: [0, 0, 1], len: 0.7, w: 0.5, ph: 1 }, { at: 'Oc', dir: [0, 0, -1], len: 0.7, w: 0.5, ph: -1 },
        ],
        nodes: [{ between: ['Cc', 'Oc'], f: 0.55, r: 0.6 }],
      },
      TI_ORB,
    ],
    arrows: [
      { id: 'k1', from: { lp: 'ohA' }, to: { atom: 'Cc' }, side: [0, 1, 0] },
      { id: 'k2', from: { bond: ['Cc', 'Oc'], off: [0, 0, 0.3] }, to: { atom: 'Oc', off: [0.4, 0.45, 0.25] }, side: [1, 0, 0], bend: 0.35 },
      { id: 'k3', from: { lp: 'oc3' }, to: { bond: ['Cc', 'Oc'] }, bend: 0.4 },
      { id: 'k4', from: { bond: ['Cc', 'Oe'] }, to: { atom: 'Oe' }, side: [0, 0, -1], bend: 0.4 },
      { id: 'k5', from: { lp: 'oeC' }, to: { atom: 'Hh' }, side: [1, 0, 0] },
      { id: 'k6', from: { bond: ['Oh', 'Hh'] }, to: { atom: 'Oh' }, side: [-1, 0, 0], bend: 0.4 },
    ],
    keyframes: [
      {
        title: '反应物（Reactants）', pos: P[0], q: { Oh: '−' }, arrows: ['k1', 'k2'], orbs: ['nu', 'pistar'], ep: 0,
        text: '乙酸甲酯与 HO⁻。羰基碳带部分正电荷，HO⁻ 从羰基平面的上方进攻。',
        orb: 'HO⁻ 的 HOMO 与 C=O 的 π*（C 与 O 之间有节面，碳上系数大）同相重叠；进攻方向与 C=O 约成 107°（Bürgi–Dunitz 角），图中简化为垂直进攻。',
      },
      {
        title: '加成（TS1‡，决速步）', ts: true, pos: P[1], bonds: { 'Cc-Oh': 0.5, 'Cc-Oc': 1.5 }, lp: { ohA: 0.4, oc3: 0.4 }, q: { Oh: 'δ−', Oc: 'δ−' }, arrows: ['k1', 'k2'], orbs: ['nu', 'pistar'], ep: 0.22,
        text: 'C–O 键部分形成，C=O 的 π 电子移向氧。通常加成是决速步。',
      },
      {
        title: '四面体中间体（Tetrahedral intermediate）', pos: P[2], bonds: { 'Cc-Oh': 1, 'Cc-Oc': 1 }, lp: { ohA: 0, oc3: 1 }, q: { Oc: '−' }, arrows: ['k3', 'k4'], orbs: ['ti'], ep: 0.4,
        text: '羰基碳变为 sp³，连着 O⁻、OH、OCH₃ 和 CH₃。随后 O⁻ 的孤对电子推回形成 C=O，把 CH₃O⁻ 挤出。',
        orb: 'O⁻ 的孤对电子重新形成 C=O π 键，同时电子进入 C–OCH₃ 的 σ*（C 与 O 之间有节面），C–OCH₃ 键断裂。离去的是碱性较弱、更稳定的基团；CH₃O⁻ 与 HO⁻ 碱性接近，所以这一步是可逆的。',
      },
      {
        title: '消除（TS2‡）', ts: true, pos: P[3], bonds: { 'Cc-Oe': 0.5, 'Cc-Oc': 1.5 }, lp: { oc3: 0.4, oeC: 0.4 }, q: { Oc: 'δ−', Oe: 'δ−' }, arrows: ['k3', 'k4'], orbs: ['ti'], ep: 0.56,
        text: 'C=O 重新形成、C–OCH₃ 键断裂。',
      },
      {
        title: '羧酸 + CH₃O⁻', pos: P[4], bonds: { 'Cc-Oe': 0, 'Cc-Oc': 2 }, lp: { oc3: 0, oeC: 1 }, lpSpec: { oeC: { toward: 'Hh' }, oeA: { tet: ['Ce', 'Hh'], k: 0 }, oeB: { tet: ['Ce', 'Hh'], k: 1 } }, q: { Oe: '−' }, arrows: ['k5', 'k6'], ep: 0.7,
        text: '生成乙酸和 CH₃O⁻。CH₃O⁻ 是强碱，立即夺取羧酸的 O–H 质子。',
      },
      {
        title: '质子转移（TS3‡）', ts: true, pos: P[5], bonds: { 'Oh-Hh': 0.5, 'Oe-Hh': 0.5 }, lp: { oeC: 0.4, ohD: 0.4 }, q: { Oe: 'δ−', Oh: 'δ−' }, arrows: ['k5', 'k6'], ep: 0.8,
        text: '酸碱反应，几乎没有能垒。',
      },
      {
        title: '产物（Products）', pos: P[6], bonds: { 'Oh-Hh': 0, 'Oe-Hh': 1 }, lp: { oeC: 0, ohD: 1 }, q: { Oh: '−' }, ep: 1,
        text: '得到乙酸根和甲醇。羧酸根被共振稳定、不再被亲核试剂进攻，这一步强烈放能，使皂化不可逆。',
      },
    ],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.4, type: 'R', label: '反应物' },
        { id: 'TS1', x: 0.22, E: 0.78, type: 'TS', label: 'TS1‡' },
        { id: 'I1', x: 0.4, E: 0.55, type: 'I', label: '四面体中间体' },
        { id: 'TS2', x: 0.56, E: 0.62, type: 'TS', label: 'TS2‡' },
        { id: 'I2', x: 0.7, E: 0.5, type: 'I', label: 'RCOOH + MeO⁻' },
        { id: 'TS3', x: 0.8, E: 0.53, type: 'TS', label: '‡' },
        { id: 'P', x: 1, E: 0.05, type: 'P', label: 'RCOO⁻' },
      ],
    },
    caveats: [],
  };
}

/* ---------------- acid-catalysed hydrolysis ---------------- */
function acidV(): ReactionBody {
  const Oc0: Vec3 = [0, 1.21, 0];
  const dLP = vnorm([-0.866, 0.5, 0]);
  const h3o = (O1: Vec3, toward: Vec3): Pos => {
    const u = vnorm(vsub(O1, toward));
    const t = tet3(u, Z, 0);
    return { O1, Ja: vfrom(O1, vmul(u, -1), 0.98), Jb: vfrom(O1, t[0], 0.98), Jc: vfrom(O1, t[1], 0.98) };
  };
  const W2 = (O2: Vec3, T: Vec3) => XH2(O2, T, ['O2', 'Ka', 'Kb'], 0.97);
  const pk2 = vadd(vfrom([0, 0, 0], Z, 3.6), [0.4, 0.5, 0]);
  const K0O1 = h3o(vfrom(Oc0, dLP, 2.65), Oc0);
  const ofsB = vsub(K0O1.Jb, K0O1.O1);
  const ofsC = vsub(K0O1.Jc, K0O1.O1);
  const O1park: Vec3 = [1.6, 3.6, 1.2];
  const O1w = (O: Vec3): Pos => ({ O1: O, Jb: vadd(O, ofsB), Jc: vadd(O, ofsC) });
  const c0 = core(0);
  const c35 = core(0.35);
  const c1 = core(1);
  const JaOn = (p: Pos) => vfrom(p.Oc, dLP, 0.98);
  /* tetrahedral intermediate: water O2 on +z */
  const O2ti = vfrom([0, 0, 0], Z, 1.48);
  const wTi = W2(O2ti, [0, 0, 0]);
  const dKa = vnorm(vsub(wTi.Ka, O2ti));
  const O1nearKa = vfrom(O2ti, dKa, 2.67);
  const tK = tet3(dKa, Z, 0);
  const K3O1: Pos = { O1: O1nearKa, Jb: vfrom(O1nearKa, tK[0], 0.98), Jc: vfrom(O1nearKa, tK[1], 0.98) };
  /* lone pair of the OMe oxygen that points down (protonation site) */
  const e1 = vnorm(vsub([0, 0, 0], c1.Oe));
  const e2 = vnorm(vsub(c1.Ce, c1.Oe));
  const s = vnorm(vadd(e1, e2));
  const n = vnorm(vcross(e1, e2));
  const a = 54.75 * D2R;
  const dA = vnorm(vadd(vmul(s, -Math.cos(a)), vmul(n, Math.sin(a))));
  const dB = vnorm(vadd(vmul(s, -Math.cos(a)), vmul(n, -Math.sin(a))));
  const dPe = dA[2] < dB[2] ? dA : dB;
  const h3oAt = (O: Vec3, dirToTarget: Vec3): Pos => {
    const t = tet3(vmul(dirToTarget, -1), Z, 0);
    return { O1: O, Jb: vfrom(O, dirToTarget, 0.98), Jc: vfrom(O, t[0], 0.98), Ka: vfrom(O, t[1], 0.98) };
  };
  const K4 = h3oAt(vfrom(c1.Oe, dPe, 2.6), vmul(dPe, -1));
  const ofsC5 = vsub(K4.Jc, K4.O1);
  const ofsK5 = vsub(K4.Ka, K4.O1);
  const O1w5 = (O: Vec3): Pos => ({ O1: O, Jc: vadd(O, ofsC5), Ka: vadd(O, ofsK5) });
  const k6 = core(0.6, { dE: 2.0 });
  k6.Oe = vfrom([0, 0, 0], td(sE, 1), 2.0);
  Object.assign(k6, meO(k6.Oe, bent(vnorm(vsub([0, 0, 0], k6.Oe)), Y, 116)));
  const O2k6 = vfrom([0, 0, 0], vnorm(vlerp(Z, sE, 0.45)), 1.4);
  const acidP = planarAcid(1.27);
  const O2p = vfrom([0, 0, 0], sE, 1.32);
  const Oe7 = vfrom([0, 0, 0], dOut, 3.4);
  const KbOf = (O2: Vec3) => vfrom(O2, vnorm([0.5, 0.2, 0.84]), 0.97);
  const O1nearJa = (p: Pos) => O1w5(vfrom(p.Oc, dLP, 2.65));
  /* After taking Ka on the top face, the H3O+ (O1) has to reach the OMe lone pair underneath.
     In solution the proton is relayed through other water molecules; here one H3O+ is drawn
     going round the molecule, through a waypoint chosen so its whole path stays clear. */
  const KaOnO1 = vfrom(O1nearKa, vmul(dKa, -1), 0.98);
  /* clearance of the straight path p -> q from a set of atoms */
  const clear = (p: Vec3, q: Vec3, obs: Vec3[]) => {
    let m = Infinity;
    for (let i = 0; i <= 10; i++) {
      const x = vlerp(p, q, i / 10);
      for (const o of obs) m = Math.min(m, vlen(vsub(x, o)));
    }
    return m;
  };
  /* waypoint around the substrate (centred on Cc) that keeps the paths a -> W -> b clearest */
  const route = (a: Vec3, b: Vec3, obs: Vec3[]): Vec3 => {
    let best: Vec3 = b;
    let bestC = -1;
    for (const r of [3.5, 4.5, 5.5])
      for (const dx of [-1, 0, 1])
        for (const dy of [-1, 0, 1])
          for (const dz of [-1, 0, 1]) {
            if (!dx && !dy && !dz) continue;
            const W = vfrom([0, 0, 0], [dx, dy, dz], r);
            const c = Math.min(clear(a, W, obs), clear(W, b, obs));
            if (c > bestC) {
              bestC = c;
              best = W;
            }
          }
    return best;
  };
  /* the O1 group placed at O, each H pointing halfway between its directions in groups A and B,
     so that the group turns gradually while it travels */
  const groupAt = (A: Pos, B: Pos, O: Vec3): Pos => {
    const o: Pos = { O1: O };
    for (const k in A) {
      if (k === 'O1') continue;
      const da = vnorm(vsub(A[k], A.O1));
      const db = B[k] ? vnorm(vsub(B[k], B.O1)) : da;
      const d = vadd(da, db);
      o[k] = vfrom(O, vlen(d) < 0.3 ? da : d, 0.98);
    }
    return o;
  };
  /* H3O+ (after taking Ka on the top face) travels round to the OMe lone pair underneath */
  const tiCore = merge(c1, { Ja: JaOn(c1) }, { O2: O2ti, Kb: wTi.Kb });
  const gTop: Pos = merge(K3O1, { Ka: KaOnO1 });
  const wayA = route(gTop.O1, K4.O1, Object.values(tiCore));
  /* after the elimination the water O1 travels round to the protonated carbonyl */
  const JbDir = bent(dCeOut, dPe, 108); // MeOH proton kept on the side away from its methyl
  const prodCore = merge(acidP, { Ja: JaOn(acidP), O2: O2p, Kb: KbOf(O2p) }, meO(Oe7, dCeOut), { Jb: vfrom(Oe7, JbDir, 0.97) });
  const gLow = O1w5(vfrom(k6.Oe, dPe, 3.6));
  const gNear = O1nearJa(acidP);
  const wayB = route(gLow.O1, gNear.O1, Object.values(prodCore));
  const P: Pos[] = [
    merge(c0, K0O1, W2(pk2, [0, 0, 0])),
    merge(c0, { Ja: JaOn(c0) }, O1w(O1park), W2(vfrom([0, 0, 0], Z, 3.0), [0, 0, 0])),
    merge(c35, { Ja: JaOn(c35) }, O1w(O1park), W2(vfrom([0, 0, 0], Z, 1.95), [0, 0, 0])),
    merge(c1, { Ja: JaOn(c1) }, wTi, K3O1),
    merge(tiCore, gTop),
    merge(tiCore, groupAt(gTop, K4, wayA)),
    merge(tiCore, K4),
    merge(c1, { Ja: JaOn(c1), Jb: vfrom(c1.Oe, dPe, 0.98) }, { O2: O2ti, Kb: wTi.Kb }, O1w5(vfrom(c1.Oe, dPe, 3.3))),
    merge(k6, { Ja: JaOn(k6), Jb: vfrom(k6.Oe, dPe, 0.98), O2: O2k6, Kb: vfrom(O2k6, vnorm([0.3, 0.4, 0.87]), 0.97) }, gLow),
    merge(prodCore, groupAt(gLow, gNear, wayB)),
    merge(prodCore, gNear),
    merge(acidP, { O2: O2p, Kb: KbOf(O2p) }, meO(Oe7, dCeOut), { Jb: vfrom(Oe7, JbDir, 0.97) }, O1w5(vfrom(acidP.Oc, dLP, 3.4)), { Ja: vfrom(acidP.Oc, dLP, 2.42) }),
  ];
  return {
    equation: 'CH₃COOCH₃ + H₂O ⇌（H₃O⁺ 催化）CH₃COOH + CH₃OH',
    netCharge: 1,
    view: { target: [0, 0.6, 0.4], dir: [0.4, 0.35, 1], dist: 16 },
    atoms: [...esterAtoms, { id: 'O1', el: 'O' }, { id: 'Ja', el: 'H' }, { id: 'Jb', el: 'H' }, { id: 'Jc', el: 'H' }, { id: 'O2', el: 'O' }, { id: 'Ka', el: 'H' }, { id: 'Kb', el: 'H' }],
    bonds: [
      ...esterBonds,
      { a: 'Oc', b: 'Ja', o: 0 }, { a: 'O1', b: 'Ja', o: 1 }, { a: 'O1', b: 'Jb', o: 1 }, { a: 'O1', b: 'Jc', o: 1 }, { a: 'O2', b: 'Ka', o: 1 }, { a: 'O2', b: 'Kb', o: 1 },
      { a: 'Cc', b: 'O2', o: 0 }, { a: 'O1', b: 'Ka', o: 0 }, { a: 'Oe', b: 'Jb', o: 0 },
    ],
    centers: {},
    lps: [
      { id: 'oc1', atom: 'Oc', away: 'Cc', ang: 60, az: 0, ref: 'Cm' },
      { id: 'oc2', atom: 'Oc', away: 'Cc', ang: 60, az: 180, ref: 'Cm' },
      { id: 'oc3', atom: 'Oc', away: 'Cc', ang: 90, az: 90, ref: 'Cm', on: 0 },
      { id: 'o1a', atom: 'O1', opp: ['Ja', 'Jb', 'Jc'] },
      { id: 'o1b', atom: 'O1', toward: 'Ja', on: 0 },
      { id: 'o2A', atom: 'O2', toward: 'Cc' },
      { id: 'o2B', atom: 'O2', opp: ['Ka', 'Kb', 'Cc'] },
      { id: 'o2C', atom: 'O2', toward: 'Ka', on: 0 },
      { id: 'oeA', atom: 'Oe', tet: ['Cc', 'Ce'], k: 0 },
      { id: 'oeB', atom: 'Oe', tet: ['Cc', 'Ce'], k: 1 },
      { id: 'oeC', atom: 'Oe', toward: 'Cc', on: 0 },
    ],
    orbitals: [
      {
        id: 'pistarH',
        lobes: [
          { at: 'Cc', dir: [0, 0, 1], len: 1.2, w: 0.72, ph: -1 }, { at: 'Cc', dir: [0, 0, -1], len: 1.2, w: 0.72, ph: 1 },
          { at: 'Oc', dir: [0, 0, 1], len: 0.6, w: 0.44, ph: 1 }, { at: 'Oc', dir: [0, 0, -1], len: 0.6, w: 0.44, ph: -1 },
          { at: 'O2', toward: 'Cc', len: 1.0, w: 0.56, ph: -1 },
        ],
        nodes: [{ between: ['Cc', 'Oc'], f: 0.55, r: 0.6 }],
      },
      TI_ORB,
    ],
    arrows: [
      { id: 'a1', from: { lp: 'oc1' }, to: { atom: 'Ja' } },
      { id: 'a2', from: { bond: ['O1', 'Ja'] }, to: { atom: 'O1' }, bend: 0.4 },
      { id: 'a3', from: { lp: 'o2A' }, to: { atom: 'Cc' }, side: [1, 0, 0] },
      { id: 'a4', from: { bond: ['Cc', 'Oc'], off: [0, 0, 0.3] }, to: { atom: 'Oc', off: [0.4, 0.45, 0.25] }, side: [1, 0, 0], bend: 0.35 },
      { id: 'a5', from: { lp: 'o1b' }, to: { atom: 'Ka' } },
      { id: 'a6', from: { bond: ['O2', 'Ka'] }, to: { atom: 'O2' }, bend: 0.4 },
      { id: 'a7', from: { lp: 'oeB' }, to: { atom: 'Jb' } },
      { id: 'a8', from: { bond: ['O1', 'Jb'] }, to: { atom: 'O1' }, bend: 0.4 },
      { id: 'a9', from: { lp: 'oc3' }, to: { bond: ['Cc', 'Oc'] }, bend: 0.4 },
      { id: 'a10', from: { bond: ['Cc', 'Oe'] }, to: { atom: 'Oe' }, side: [0, 0, -1], bend: 0.4 },
      { id: 'a11', from: { lp: 'o1b' }, to: { atom: 'Ja' } },
      { id: 'a12', from: { bond: ['Oc', 'Ja'] }, to: { atom: 'Oc' }, bend: 0.4 },
    ],
    keyframes: [
      {
        title: '羰基质子化（Protonation）', pos: P[0], q: { O1: '+' }, arrows: ['a1', 'a2'], ep: 0,
        text: 'H₃O⁺ 把质子交给羰基氧（快速预平衡）。质子化使羰基碳的亲电性大大增强，弱亲核试剂 H₂O 也能进攻。',
      },
      {
        title: '质子转移（TSa‡）', ts: true, pos: avgPos(P[0], P[1], 0.5), bonds: { 'Oc-Ja': 0.5, 'O1-Ja': 0.5 }, lp: { oc1: 0.5, o1b: 0.5 }, q: { Oc: 'δ+', O1: 'δ+' }, arrows: ['a1', 'a2'], ep: 0.06,
        text: '质子在 H₃O⁺ 与羰基氧之间转移，能垒很低。',
      },
      {
        title: '质子化的酯', pos: P[1], bonds: { 'Oc-Ja': 1, 'O1-Ja': 0 }, lp: { oc1: 0, o1b: 1 }, lpSpec: { o1a: { tet: ['Jb', 'Jc'], k: 0 }, o1b: { tet: ['Jb', 'Jc'], k: 1 } }, q: { Oc: '+' }, arrows: ['a3', 'a4'], orbs: ['pistarH'], ep: 0.12,
        text: '水的孤对电子进攻质子化羰基的碳，C=O π 电子移向带正电的氧。',
        orb: '质子化使 C=O 的 π*（LUMO）能量显著降低，中性 H₂O 的孤对电子（HOMO）就能与它有效重叠。',
      },
      {
        title: '加成（TS1‡，决速步）', ts: true, pos: P[2], bonds: { 'Cc-O2': 0.5, 'Cc-Oc': 1.5 }, lp: { o2A: 0.4, oc3: 0.4 }, q: { Oc: 'δ+', O2: 'δ+' }, arrows: ['a3', 'a4'], orbs: ['pistarH'], ep: 0.24,
        text: 'C–O 键部分形成。',
      },
      {
        title: '四面体中间体（质子化）', pos: P[3], bonds: { 'Cc-O2': 1, 'Cc-Oc': 1 }, lp: { o2A: 0, oc3: 1 }, lpSpec: { o1b: { toward: 'Ka' } }, q: { O2: '+' }, arrows: ['a5', 'a6'], ep: 0.36,
        text: '新连上的水带正电（−OH₂⁺）。溶剂水夺取其上一个质子（质子转移，可经多个水分子接力）。',
      },
      {
        title: '质子转移（TSb‡）', ts: true, pos: avgPos(P[3], P[4], 0.5), bonds: { 'O2-Ka': 0.5, 'O1-Ka': 0.5 }, lp: { o1b: 0.5, o2C: 0.5 }, q: { O2: 'δ+', O1: 'δ+' }, arrows: ['a5', 'a6'], ep: 0.43,
        text: '质子从 −OH₂⁺ 转移给溶剂水。',
      },
      {
        title: '中性四面体中间体', pos: P[4], bonds: { 'O2-Ka': 0, 'O1-Ka': 1 }, lp: { o1b: 0, o2C: 1 },
        lpSpec: { o1a: { opp: ['Jb', 'Jc', 'Ka'] }, o2B: { tet: ['Cc', 'Kb'], k: 0 }, o2C: { tet: ['Cc', 'Kb'], k: 1 } },
        q: { O1: '+' }, ep: 0.5,
        text: '得到中性的四面体中间体和 H₃O⁺。接下来要把 OCH₃ 质子化，使它成为好的离去基团。',
      },
      {
        title: 'H₃O⁺ 绕到 OCH₃ 一侧', pos: P[5], q: { O1: '+' }, ep: 0.515,
        text: '溶液中质子经多个水分子接力传递；图中用同一个 H₃O⁺ 绕过分子到达 OCH₃ 的孤对电子附近来表示。',
      },
      {
        title: 'H₃O⁺ 接近 OCH₃', pos: P[6], lpSpec: { oeB: { toward: 'Jb' }, oeA: { opp: ['Cc', 'Ce', 'Jb'] } }, q: { O1: '+' }, arrows: ['a7', 'a8'], ep: 0.53,
        text: 'H₃O⁺ 把质子交给 OCH₃ 的氧，把它变成好的离去基团（CH₃OH）。',
      },
      {
        title: '质子转移（TSc‡）', ts: true, pos: avgPos(P[6], P[7], 0.5), bonds: { 'Oe-Jb': 0.5, 'O1-Jb': 0.5 }, lp: { oeB: 0.5, o1b: 0.5 }, q: { Oe: 'δ+', O1: 'δ+' }, arrows: ['a7', 'a8'], ep: 0.565,
        text: '质子从 H₃O⁺ 转移到 OCH₃ 的氧上。',
      },
      {
        title: 'OCH₃ 质子化', pos: P[7], bonds: { 'Oe-Jb': 1, 'O1-Jb': 0 }, lp: { oeB: 0, o1b: 1 }, lpSpec: { o1a: { tet: ['Jc', 'Ka'], k: 0 }, o1b: { tet: ['Jc', 'Ka'], k: 1 } }, q: { Oe: '+' }, arrows: ['a9', 'a10'], orbs: ['ti'], ep: 0.63,
        text: 'OH 的孤对电子推回形成 C=O，把中性的 CH₃OH 挤出。',
        orb: 'O 的孤对电子与 C–O(H)CH₃⁺ 的 σ* 同相重叠（C 与 O 之间有节面）；质子化后离去基团是中性甲醇，比 CH₃O⁻ 好得多。',
      },
      {
        title: '消除（TS2‡）', ts: true, pos: P[8], bonds: { 'Cc-Oe': 0.5, 'Cc-Oc': 1.5 }, lp: { oc3: 0.5, oeC: 0.4 }, q: { Oe: 'δ+', Oc: 'δ+' }, arrows: ['a9', 'a10'], orbs: ['ti'], ep: 0.74,
        text: 'C=O 重新形成、C–OCH₃ 键断裂。',
      },
      {
        title: '质子化的羧酸 + CH₃OH', pos: P[9], bonds: { 'Cc-Oe': 0, 'Cc-Oc': 2 }, lp: { oc3: 0, oeC: 1 }, lpSpec: { oeA: { tet: ['Ce', 'Jb'], k: 0 }, oeC: { tet: ['Ce', 'Jb'], k: 1 }, o1b: { toward: 'Ja' } }, q: { Oc: '+' }, ep: 0.8,
        text: '甲醇离去，得到质子化的乙酸。一分子水（图中仍用 O1 表示）移向羰基氧。',
      },
      {
        title: '水接近羰基氧', pos: P[10], q: { Oc: '+' }, arrows: ['a11', 'a12'], ep: 0.84,
        text: '水夺取羰基氧上的质子，H₃O⁺ 再生。',
      },
      {
        title: '质子转移（TSd‡）', ts: true, pos: avgPos(P[10], P[11], 0.5), bonds: { 'Oc-Ja': 0.5, 'O1-Ja': 0.5 }, lp: { oc1: 0.5, o1b: 0.5 }, q: { Oc: 'δ+', O1: 'δ+' }, arrows: ['a11', 'a12'], ep: 0.92,
        text: '质子从羰基氧转移给水。',
      },
      {
        title: '产物（Products）', pos: P[11], bonds: { 'Oc-Ja': 0, 'O1-Ja': 1 }, lp: { oc1: 1, o1b: 0 }, lpSpec: { o1a: { opp: ['Jc', 'Ka', 'Ja'] } }, q: { O1: '+' }, ep: 1,
        text: '得到乙酸、甲醇，并再生 H₃O⁺。每一步都可逆：用大量水推动水解；用大量甲醇并除水则得到酯（Fischer 酯化，逆反应）。',
      },
    ],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.3, type: 'R', label: '反应物' },
        { id: 'TSa', x: 0.06, E: 0.45, type: 'TS', label: '‡' },
        { id: 'Ip', x: 0.12, E: 0.4, type: 'I', label: '质子化酯' },
        { id: 'TS1', x: 0.24, E: 0.8, type: 'TS', label: 'TS1‡' },
        { id: 'I1', x: 0.36, E: 0.6, type: 'I', label: 'TI⁺' },
        { id: 'TSb', x: 0.43, E: 0.63, type: 'TS', label: '‡' },
        { id: 'I3', x: 0.5, E: 0.5, type: 'I', label: 'TI' },
        { id: 'TSc', x: 0.565, E: 0.62, type: 'TS', label: '‡' },
        { id: 'I4', x: 0.63, E: 0.58, type: 'I', label: 'TI–OMeH⁺' },
        { id: 'TS2', x: 0.74, E: 0.76, type: 'TS', label: 'TS2‡' },
        { id: 'I5', x: 0.84, E: 0.38, type: 'I', label: 'RC(OH)₂⁺' },
        { id: 'TSd', x: 0.92, E: 0.42, type: 'TS', label: '‡' },
        { id: 'P', x: 1, E: 0.28, type: 'P', label: '产物' },
      ],
    },
    caveats: [],
  };
}

const BASE = baseV();
const ACID = acidV();
const CAVEATS = [
  '碱促进水解的决速步一般是 HO⁻ 的加成（形成四面体中间体）；¹⁸O 交换实验表明四面体中间体可逆形成。',
  '酸催化路径中的质子转移很快，通常经溶剂水分子接力；图中把每次质子转移画成一个低能垒的过渡态（示意）。',
  '酸催化中加成与消除哪一步决速随底物和条件变化，图中标记为示意。',
];

const rx: Reaction = {
  ...BASE,
  id: 'acyl-substitution',
  module: 'substitution',
  caveats: CAVEATS,
  variantFactor: 'cat',
  variants: { base: { ...BASE, caveats: CAVEATS }, acid: { ...ACID, caveats: CAVEATS } },
  factors: [
    {
      id: 'cat', label: '催化方式（Catalysis）', def: 0,
      options: [
        { label: '碱促进（皂化）', variant: 'base', text: 'HO⁻ 直接进攻羰基；最后一步羧酸被 CH₃O⁻ 去质子化成羧酸根，强烈放能，使皂化不可逆。HO⁻ 被消耗，严格说是“碱促进”而不是催化。' },
        { label: '酸催化', variant: 'acid', text: 'H⁺ 先使羰基氧质子化，提高羰基碳的亲电性，使中性 H₂O 也能进攻；每一步都可逆，H₃O⁺ 最后再生。逆反应即 Fischer 酯化。' },
      ],
    },
    {
      id: 'lg', label: '羧酸衍生物（Acyl derivative）', def: 1,
      options: [
        { label: '酰氯', dE: { TS1: -0.25, I1: -0.15 }, text: 'Cl 吸电子、与羰基共振弱，羰基碳最缺电子，反应最快（活性：酰氯 > 酸酐 > 酯 > 酰胺）。' },
        { label: '酯（本例）', text: '烷氧基的给电子共振部分降低羰基的亲电性。' },
        { label: '酰胺', dE: { TS1: 0.25, I1: 0.15 }, text: 'N 的孤对电子与羰基强烈共振，酰胺最不活泼，水解需要强酸或强碱并加热。' },
      ],
    },
    {
      id: 'r', label: '酰基上的取代基', def: 0,
      options: [
        { label: 'CH₃（本例）', text: '空阻小。' },
        { label: '(CH₃)₃C', dE: { TS1: 0.12, I1: 0.1 }, text: '叔丁基使四面体中间体拥挤，加成变慢。' },
      ],
    },
  ],
};
export default rx;
