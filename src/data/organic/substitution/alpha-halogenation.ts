import type { Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { merge, tet3, vadd, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { ALLYL, XH2, avgPos, lp3, lp3Spec } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const A = ALLYL;
const Z: Vec3 = [0, 0, 1];
const Cc: Vec3 = [0, 0, 0];
const uIn = vnorm([-0.866, -0.5, 0]);
const uB = vnorm([0.866, -0.5, 0]);
const rot = (v: Vec3, deg: number): Vec3 => {
  const a = (deg * Math.PI) / 180;
  return [v[0] * Math.cos(a) - v[1] * Math.sin(a), v[0] * Math.sin(a) + v[1] * Math.cos(a), v[2]];
};
const sl: [Vec3, Vec3] = [rot(vmul(uIn, -1), -120), rot(vmul(uIn, -1), 120)];
const methylH = (C: Vec3, d: Vec3): Pos => {
  const o: Pos = {};
  tet3(d, Z, 0).forEach((h, k) => (o['Hb' + (k + 1)] = vfrom(C, h, 1.09)));
  return o;
};
/* acetone core: C=O length, Cc–Ca length, sp3 character m of Ca with its 4th group (Hx or Br) on face f */
function ket(dCO: number, dCa: number, m: number, f: number) {
  const p: Pos = { Cc, Oc: [0, dCO, 0], Ca: vmul(uIn, dCa), Cb: vmul(uB, 1.51) };
  Object.assign(p, methylH(p.Cb, uB));
  const s = A.subs(uIn, f, m, sl);
  p.H1 = vfrom(p.Ca, s.a, 1.09);
  p.H2 = vfrom(p.Ca, s.b, 1.09);
  return { p, X: s.X };
}
const Xu = A.subs(uIn, 1, 1, sl).X;
const Xd = A.subs(uIn, -1, 1, sl).X;
const Ca0 = vmul(uIn, 1.51);
const Br2 = (d: number, dd: number): Pos => {
  const Bra = vfrom(Ca0, Xd, d);
  return { Bra, Brb: vfrom(Bra, Xd, dd) };
};
const ketAtoms = [
  { id: 'Cc', el: 'C' }, { id: 'Oc', el: 'O' }, { id: 'Ca', el: 'C' }, { id: 'Cb', el: 'C' }, { id: 'Hx', el: 'H' }, { id: 'H1', el: 'H' }, { id: 'H2', el: 'H' },
  { id: 'Hb1', el: 'H' }, { id: 'Hb2', el: 'H' }, { id: 'Hb3', el: 'H' },
];
const ketBonds = [
  { a: 'Cc', b: 'Oc', o: 2 }, { a: 'Cc', b: 'Ca', o: 1 }, { a: 'Cc', b: 'Cb', o: 1 }, { a: 'Ca', b: 'Hx', o: 1 }, { a: 'Ca', b: 'H1', o: 1 }, { a: 'Ca', b: 'H2', o: 1 },
  { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, { a: 'Cb', b: 'Hb3', o: 1 },
];

/* ---------------- base (via the enolate) ---------------- */
function baseV(): ReactionBody {
  const k0 = ket(1.21, 1.51, 1, 1);
  const k1 = ket(1.25, 1.45, 0.5, 1);
  const k2 = ket(1.28, 1.38, 0, 1);
  const k3 = ket(1.25, 1.43, 0.45, -1);
  const k4 = ket(1.21, 1.51, 1, -1);
  const OH = (O: Vec3, Hd: Vec3): Pos => ({ Oh: O, Hh: vfrom(O, Hd, 0.97) });
  const hd = vnorm([0.3, 0.5, 0.8]);
  const P: Pos[] = [
    merge(k0.p, { Hx: vfrom(Ca0, Xu, 1.09) }, OH(vfrom(Ca0, Xu, 3.3), hd), Br2(4.4, 2.28)),
    merge(k1.p, { Hx: vfrom(Ca0, Xu, 1.4) }, OH(vfrom(Ca0, Xu, 2.65), hd), Br2(4.4, 2.28)),
    merge(k2.p, { Hx: vfrom(Ca0, Xu, 2.9) }, OH(vfrom(Ca0, Xu, 3.87), hd), Br2(3.0, 2.3)),
    merge(k3.p, { Hx: vfrom(Ca0, Xu, 2.9) }, OH(vfrom(Ca0, Xu, 3.87), hd), Br2(2.4, 2.65)),
    merge(k4.p, { Hx: vfrom(Ca0, Xu, 2.9) }, OH(vfrom(Ca0, Xu, 3.87), hd), { Bra: vfrom(Ca0, Xd, 1.94), Brb: vfrom(Ca0, Xd, 5.5) }),
  ];
  return {
    equation: 'CH₃COCH₃ + Br₂ + HO⁻ → BrCH₂COCH₃ + Br⁻ + H₂O',
    netCharge: -1,
    view: { target: [-0.6, 0.2, 0], dir: [-0.7, 0.5, 0.6], dist: 16 },
    atoms: [...ketAtoms, { id: 'Oh', el: 'O' }, { id: 'Hh', el: 'H' }, { id: 'Bra', el: 'Br' }, { id: 'Brb', el: 'Br' }],
    bonds: [...ketBonds, { a: 'Oh', b: 'Hh', o: 1 }, { a: 'Oh', b: 'Hx', o: 0 }, { a: 'Bra', b: 'Brb', o: 1 }, { a: 'Ca', b: 'Bra', o: 0 }],
    centers: {},
    lps: [
      { id: 'oc1', atom: 'Oc', away: 'Cc', ang: 60, az: 0, ref: 'Ca' },
      { id: 'oc2', atom: 'Oc', away: 'Cc', ang: 60, az: 180, ref: 'Ca' },
      { id: 'oc3', atom: 'Oc', perp: ['Cc', 'Ca'], on: 0 },
      { id: 'ohA', atom: 'Oh', toward: 'Hx' },
      { id: 'ohB', atom: 'Oh', tet: ['Hx', 'Hh'], k: 0 },
      { id: 'ohC', atom: 'Oh', tet: ['Hx', 'Hh'], k: 1 },
      ...lp3('Bra', 'Brb'), ...lp3('Brb', 'Bra'),
      { id: 'brb4', atom: 'Brb', toward: 'Bra', on: 0 },
    ],
    orbitals: [
      {
        id: 'ch',
        lobes: [
          { between: ['Ca', 'Hx'], w: 0.5, ph: 1 }, { at: 'Cc', dir: [0, 0, 1], len: 0.9, w: 0.56, ph: -1 }, { at: 'Cc', dir: [0, 0, -1], len: 0.9, w: 0.56, ph: 1 },
          { at: 'Oc', dir: [0, 0, 1], len: 0.6, w: 0.42, ph: 1 }, { at: 'Oc', dir: [0, 0, -1], len: 0.6, w: 0.42, ph: -1 }, { at: 'Oh', toward: 'Hx', len: 0.9, w: 0.55, ph: -1 },
        ],
        nodes: [{ between: ['Cc', 'Oc'], f: 0.55, r: 0.5 }],
      },
      {
        id: 'enl',
        lobes: [
          { at: 'Ca', dir: [0, 0, -1], len: 1.2, w: 0.72, ph: 1 }, { at: 'Ca', dir: [0, 0, 1], len: 1.2, w: 0.72, ph: -1 },
          { at: 'Oc', dir: [0, 0, -1], len: 0.8, w: 0.5, ph: -1 }, { at: 'Oc', dir: [0, 0, 1], len: 0.8, w: 0.5, ph: 1 },
          { at: 'Bra', toward: 'Ca', len: 0.8, w: 0.5, ph: 1 }, { at: 'Bra', toward: 'Brb', len: 0.45, w: 0.32, ph: -1 }, { at: 'Brb', toward: 'Bra', len: 0.5, w: 0.36, ph: 1 },
        ],
        nodes: [{ between: ['Bra', 'Brb'], f: 0.5, r: 0.55 }],
      },
    ],
    arrows: [
      { id: 't1', from: { lp: 'ohA' }, to: { atom: 'Hx' }, side: [1, 0, 0] },
      { id: 't2', from: { bond: ['Ca', 'Hx'] }, to: { bond: ['Cc', 'Ca'] }, side: [0, 0, 1], bend: 0.4 },
      { id: 't3', from: { bond: ['Cc', 'Oc'], off: [0, 0, 0.3] }, to: { atom: 'Oc', off: [0.4, 0.4, 0.25] }, side: [1, 0, 0], bend: 0.35 },
      { id: 't4', from: { lp: 'oc3' }, to: { bond: ['Cc', 'Oc'] }, bend: 0.4 },
      { id: 't5', from: { bond: ['Cc', 'Ca'], off: [0, 0, -0.35] }, to: { atom: 'Bra' }, side: [-1, 0, 0] },
      { id: 't6', from: { bond: ['Bra', 'Brb'] }, to: { atom: 'Brb' }, side: [1, 0, 0], bend: 0.5 },
    ],
    keyframes: [
      {
        title: '反应物（Reactants）', pos: P[0], q: { Oh: '−' }, arrows: ['t1', 't2', 't3'], orbs: ['ch'], ep: 0,
        text: '丙酮、HO⁻ 与 Br₂。HO⁻ 夺取羰基 α 位的 H。',
        orb: 'α-C–H 键与 C=O 的 π*（C 与 O 之间有节面）平行，σ(C–H) 电子能流入 π*，所以 α-H 有酸性（丙酮 pKa ≈ 19–20）。',
      },
      {
        title: '烯醇负离子生成（TS1‡，决速步）', ts: true, pos: P[1], bonds: { 'Ca-Hx': 0.5, 'Oh-Hx': 0.5, 'Cc-Ca': 1.5, 'Cc-Oc': 1.5 }, lp: { ohA: 0.4, oc3: 0.4 }, q: { Oh: 'δ−', Oc: 'δ−' }, arrows: ['t1', 't2', 't3'], orbs: ['ch'], ep: 0.25,
        text: 'C–H 键断裂与 C=C 形成同步。这一步决速：速率 = k[酮][HO⁻]，与 [Br₂] 无关。',
      },
      {
        title: '烯醇负离子（Enolate）', pos: P[2], bonds: { 'Ca-Hx': 0, 'Oh-Hx': 1, 'Cc-Ca': 2, 'Cc-Oc': 1 }, lp: { ohA: 0, oc3: 1 }, q: { Oc: '−' }, arrows: ['t4', 't5', 't6'], orbs: ['enl'], ep: 0.5,
        text: '负电荷离域在 O 和 α-C 上。烯醇负离子的 C=C 进攻 Br₂。',
        orb: '烯醇负离子的 HOMO 在 α-C 上系数最大（O 与 C 反相），与 Br–Br 的 σ* 同相重叠，所以卤素连到碳上。',
      },
      {
        title: '溴化（TS2‡）', ts: true, pos: P[3], bonds: { 'Ca-Bra': 0.5, 'Bra-Brb': 0.5, 'Cc-Ca': 1.5, 'Cc-Oc': 1.5 }, lp: { oc3: 0.5, brb4: 0.4 }, q: { Oc: 'δ−', Brb: 'δ−' }, arrows: ['t4', 't5', 't6'], orbs: ['enl'], ep: 0.65,
        text: 'C–Br 键形成、Br–Br 键断裂，C=O 重新形成。',
      },
      {
        title: '产物（Products）', pos: P[4], bonds: { 'Ca-Bra': 1, 'Bra-Brb': 0, 'Cc-Ca': 1, 'Cc-Oc': 2 }, lp: { oc3: 0, brb4: 1 }, lpSpec: lp3Spec('Bra', 'Ca'), q: { Brb: '−' }, ep: 1,
        text: '得到溴丙酮和 Br⁻。α-Br 吸电子使剩余 α-H 更酸，第二、三次溴化更快；甲基酮最终发生卤仿反应（haloform reaction）。',
      },
    ],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.4, type: 'R', label: '反应物' },
        { id: 'TS1', x: 0.25, E: 0.8, type: 'TS', label: 'TS1‡' },
        { id: 'I1', x: 0.5, E: 0.55, type: 'I', label: '烯醇负离子' },
        { id: 'TS2', x: 0.65, E: 0.62, type: 'TS', label: 'TS2‡' },
        { id: 'P', x: 1, E: 0.1, type: 'P', label: '产物' },
      ],
    },
    caveats: [],
  };
}

/* ---------------- acid (via the enol) ---------------- */
function acidV(): ReactionBody {
  const Oc0: Vec3 = [0, 1.21, 0];
  const dLP = vnorm([-0.866, 0.5, 0]);
  const k0 = ket(1.21, 1.51, 1, 1);
  const k1 = ket(1.25, 1.49, 1, 1);
  const k2 = ket(1.29, 1.44, 0.5, 1);
  const k3 = ket(1.36, 1.36, 0, 1);
  const k4 = ket(1.31, 1.42, 0.45, -1);
  const k5 = ket(1.27, 1.51, 1, -1);
  const k6 = ket(1.21, 1.51, 1, -1);
  const h3o = (O: Vec3, dirToTarget: Vec3): Pos => {
    const t = tet3(vmul(dirToTarget, -1), Z, 0);
    return { O1: O, Ja: vfrom(O, dirToTarget, 0.98), Jb: vfrom(O, t[0], 0.98), Jc: vfrom(O, t[1], 0.98) };
  };
  const K0 = h3o(vfrom(Oc0, dLP, 2.65), vmul(dLP, -1));
  const ofsB = vsub(K0.Jb, K0.O1);
  const ofsC = vsub(K0.Jc, K0.O1);
  const O1p: Vec3 = [1.8, 3.4, 1.4];
  const O1w: Pos = { O1: O1p, Jb: vadd(O1p, ofsB), Jc: vadd(O1p, ofsC) };
  const W2far = XH2(vfrom(Ca0, Xu, 3.3), vfrom(Ca0, Xu, 1.09), ['O2', 'Ka', 'Kb'], 0.97);
  const ofsKa = vsub(W2far.Ka, W2far.O2);
  const ofsKb = vsub(W2far.Kb, W2far.O2);
  const W2at = (O: Vec3): Pos => ({ O2: O, Ka: vadd(O, ofsKa), Kb: vadd(O, ofsKb) });
  const JaOn = (p: Pos) => vfrom(p.Oc, dLP, 0.98);
  const P: Pos[] = [
    merge(k0.p, { Hx: vfrom(Ca0, Xu, 1.09) }, K0, W2at(vfrom(Ca0, Xu, 4.2)), Br2(4.6, 2.28)),
    merge(k1.p, { Hx: vfrom(Ca0, Xu, 1.09), Ja: JaOn(k1.p) }, O1w, W2at(vfrom(Ca0, Xu, 3.3)), Br2(4.6, 2.28)),
    merge(k2.p, { Hx: vfrom(Ca0, Xu, 1.4), Ja: JaOn(k2.p) }, O1w, W2at(vfrom(Ca0, Xu, 2.65)), Br2(4.6, 2.28)),
    merge(k3.p, { Hx: vfrom(Ca0, Xu, 3.22), Ja: JaOn(k3.p) }, O1w, W2at(vfrom(Ca0, Xu, 4.2)), Br2(3.0, 2.3)),
    merge(k4.p, { Hx: vfrom(Ca0, Xu, 3.22), Ja: JaOn(k4.p) }, O1w, W2at(vfrom(Ca0, Xu, 4.2)), Br2(2.4, 2.65)),
    merge(k5.p, { Hx: vfrom(Ca0, Xu, 3.22), Ja: JaOn(k5.p) }, O1w, W2at(vfrom(Ca0, Xu, 4.2)), { Bra: vfrom(Ca0, Xd, 1.94), Brb: vfrom(Oc0, dLP, 3.1) }),
    merge(k6.p, { Hx: vfrom(Ca0, Xu, 3.22), Ja: vfrom(Oc0, dLP, 2.6) }, O1w, W2at(vfrom(Ca0, Xu, 4.2)), { Bra: vfrom(Ca0, Xd, 1.94), Brb: vfrom(Oc0, dLP, 4.0) }),
  ];
  return {
    equation: 'CH₃COCH₃ + Br₂ →（H₃O⁺ 催化，如 AcOH/HBr）BrCH₂COCH₃ + HBr',
    netCharge: 1,
    view: { target: [-0.6, 0.6, 0], dir: [-0.7, 0.5, 0.6], dist: 18 },
    atoms: [...ketAtoms, { id: 'O1', el: 'O' }, { id: 'Ja', el: 'H' }, { id: 'Jb', el: 'H' }, { id: 'Jc', el: 'H' }, { id: 'O2', el: 'O' }, { id: 'Ka', el: 'H' }, { id: 'Kb', el: 'H' }, { id: 'Bra', el: 'Br' }, { id: 'Brb', el: 'Br' }],
    bonds: [
      ...ketBonds,
      { a: 'O1', b: 'Ja', o: 1 }, { a: 'O1', b: 'Jb', o: 1 }, { a: 'O1', b: 'Jc', o: 1 }, { a: 'Oc', b: 'Ja', o: 0 }, { a: 'O2', b: 'Ka', o: 1 }, { a: 'O2', b: 'Kb', o: 1 },
      { a: 'O2', b: 'Hx', o: 0 }, { a: 'Bra', b: 'Brb', o: 1 }, { a: 'Ca', b: 'Bra', o: 0 }, { a: 'Brb', b: 'Ja', o: 0 },
    ],
    centers: {},
    lps: [
      { id: 'oc1', atom: 'Oc', away: 'Cc', ang: 60, az: 0, ref: 'Ca' },
      { id: 'oc2', atom: 'Oc', away: 'Cc', ang: 60, az: 180, ref: 'Ca' },
      { id: 'oc3', atom: 'Oc', perp: ['Cc', 'Ca'], on: 0 },
      { id: 'o1a', atom: 'O1', opp: ['Ja', 'Jb', 'Jc'] },
      { id: 'o1b', atom: 'O1', toward: 'Ja', on: 0 },
      { id: 'o2A', atom: 'O2', toward: 'Hx' },
      { id: 'o2B', atom: 'O2', opp: ['Ka', 'Kb', 'Hx'] },
      ...lp3('Bra', 'Brb'), ...lp3('Brb', 'Bra'),
      { id: 'brb4', atom: 'Brb', toward: 'Bra', on: 0 },
    ],
    orbitals: [
      {
        id: 'chH',
        lobes: [
          { between: ['Ca', 'Hx'], w: 0.5, ph: 1 }, { at: 'Cc', dir: [0, 0, 1], len: 1.0, w: 0.6, ph: -1 }, { at: 'Cc', dir: [0, 0, -1], len: 1.0, w: 0.6, ph: 1 },
          { at: 'Oc', dir: [0, 0, 1], len: 0.5, w: 0.38, ph: 1 }, { at: 'Oc', dir: [0, 0, -1], len: 0.5, w: 0.38, ph: -1 },
        ],
        nodes: [{ between: ['Cc', 'Oc'], f: 0.55, r: 0.5 }],
      },
      {
        id: 'enol',
        lobes: [
          { at: 'Ca', dir: [0, 0, -1], len: 1.15, w: 0.7, ph: 1 }, { at: 'Ca', dir: [0, 0, 1], len: 1.15, w: 0.7, ph: -1 },
          { at: 'Bra', toward: 'Ca', len: 0.8, w: 0.5, ph: 1 }, { at: 'Bra', toward: 'Brb', len: 0.45, w: 0.32, ph: -1 }, { at: 'Brb', toward: 'Bra', len: 0.5, w: 0.36, ph: 1 },
        ],
        nodes: [{ between: ['Bra', 'Brb'], f: 0.5, r: 0.55 }],
      },
    ],
    arrows: [
      { id: 'u1', from: { lp: 'oc1' }, to: { atom: 'Ja' } },
      { id: 'u2', from: { bond: ['O1', 'Ja'] }, to: { atom: 'O1' }, bend: 0.4 },
      { id: 'u3', from: { lp: 'o2A' }, to: { atom: 'Hx' }, side: [1, 0, 0] },
      { id: 'u4', from: { bond: ['Ca', 'Hx'] }, to: { bond: ['Cc', 'Ca'] }, side: [0, 0, 1], bend: 0.4 },
      { id: 'u5', from: { bond: ['Cc', 'Oc'], off: [0, 0, 0.3] }, to: { atom: 'Oc', off: [0.4, 0.4, 0.25] }, side: [1, 0, 0], bend: 0.35 },
      { id: 'u6', from: { lp: 'oc3' }, to: { bond: ['Cc', 'Oc'] }, bend: 0.4 },
      { id: 'u7', from: { bond: ['Cc', 'Ca'], off: [0, 0, -0.35] }, to: { atom: 'Bra' }, side: [-1, 0, 0] },
      { id: 'u8', from: { bond: ['Bra', 'Brb'] }, to: { atom: 'Brb' }, side: [1, 0, 0], bend: 0.5 },
      { id: 'u9', from: { lp: 'brb4' }, to: { atom: 'Ja' } },
      { id: 'u10', from: { bond: ['Oc', 'Ja'] }, to: { atom: 'Oc' }, bend: 0.4 },
    ],
    keyframes: [
      {
        title: '羰基质子化（Protonation）', pos: P[0], q: { O1: '+' }, arrows: ['u1', 'u2'], ep: 0,
        text: '酸使羰基氧质子化（快速预平衡），α-H 的酸性随之增强。',
      },
      {
        title: '质子转移（TSa‡）', ts: true, pos: avgPos(P[0], P[1], 0.5), bonds: { 'Oc-Ja': 0.5, 'O1-Ja': 0.5 }, lp: { oc1: 0.5, o1b: 0.5 }, q: { Oc: 'δ+', O1: 'δ+' }, arrows: ['u1', 'u2'], ep: 0.07,
        text: '质子在 H₃O⁺ 与羰基氧之间转移，能垒很低。',
      },
      {
        title: '质子化的酮', pos: P[1], bonds: { 'Oc-Ja': 1, 'O1-Ja': 0 }, lp: { oc1: 0, o1b: 1 }, lpSpec: { o1a: { tet: ['Jb', 'Jc'], k: 0 }, o1b: { tet: ['Jb', 'Jc'], k: 1 } }, q: { Oc: '+' }, arrows: ['u3', 'u4', 'u5'], orbs: ['chH'], ep: 0.14,
        text: '溶剂水夺取 α-H，C–H 键的电子对形成 C=C，C=O 的 π 电子移到带正电的氧上，生成烯醇（enol）。',
        orb: '质子化后 C=O 的 π* 能量更低，与平行的 α-C–H σ 键相互作用更强，α-H 更容易被弱碱（水）夺走。',
      },
      {
        title: '烯醇化（TS1‡，决速步）', ts: true, pos: P[2], bonds: { 'Ca-Hx': 0.5, 'O2-Hx': 0.5, 'Cc-Ca': 1.5, 'Cc-Oc': 1.5 }, lp: { o2A: 0.4, oc3: 0.4 }, q: { Oc: 'δ+', O2: 'δ+' }, arrows: ['u3', 'u4', 'u5'], orbs: ['chH'], ep: 0.3,
        text: '烯醇化决速：速率 = k[酮][H⁺]，与卤素的种类和浓度都无关（氯化、溴化、碘化速率相同）。',
      },
      {
        title: '烯醇（Enol）', pos: P[3], bonds: { 'Ca-Hx': 0, 'O2-Hx': 1, 'Cc-Ca': 2, 'Cc-Oc': 1 }, lp: { o2A: 0, oc3: 1 }, q: { O2: '+' }, arrows: ['u6', 'u7', 'u8'], orbs: ['enol'], ep: 0.48,
        text: '烯醇是富电子的烯烃（OH 给电子）。O 的孤对电子推动 C=C 的 π 电子进攻 Br₂。',
        orb: '烯醇的 HOMO（π，α-C 上系数大）与 Br–Br σ*（两个 Br 之间有节面）同相重叠。',
      },
      {
        title: '溴化（TS2‡）', ts: true, pos: P[4], bonds: { 'Ca-Bra': 0.5, 'Bra-Brb': 0.5, 'Cc-Ca': 1.5, 'Cc-Oc': 1.5 }, lp: { oc3: 0.5, brb4: 0.4 }, q: { O2: '+', Oc: 'δ+', Brb: 'δ−' }, arrows: ['u6', 'u7', 'u8'], orbs: ['enol'], ep: 0.62,
        text: 'C–Br 键形成、Br–Br 键断裂。',
      },
      {
        title: '质子化的 α-溴代酮', pos: P[5], bonds: { 'Ca-Bra': 1, 'Bra-Brb': 0, 'Cc-Ca': 1, 'Cc-Oc': 2 }, lp: { oc3: 0, brb4: 1 }, lpSpec: { ...lp3Spec('Bra', 'Ca'), brb4: { toward: 'Ja' } }, q: { O2: '+', Oc: '+', Brb: '−' }, arrows: ['u9', 'u10'], ep: 0.75,
        text: 'Br⁻ 夺取羰基氧上的质子，生成 HBr。',
      },
      {
        title: '质子转移（TSb‡）', ts: true, pos: avgPos(P[5], P[6], 0.5), bonds: { 'Oc-Ja': 0.5, 'Brb-Ja': 0.5 }, lp: { oc1: 0.5, brb4: 0.5 }, q: { O2: '+', Oc: 'δ+', Brb: 'δ−' }, arrows: ['u9', 'u10'], ep: 0.86,
        text: '质子从羰基氧转移到 Br⁻。',
      },
      {
        title: '产物（Products）', pos: P[6], bonds: { 'Oc-Ja': 0, 'Brb-Ja': 1 }, lp: { oc1: 1, brb4: 0 }, lpSpec: lp3Spec('Brb', 'Ja'), q: { O2: '+' }, ep: 1,
        text: '得到溴丙酮和 HBr；H₃O⁺ 再生（这里由另一分子水承担）。α-Br 吸电子使羰基氧碱性下降、第二次烯醇化变慢，所以酸性条件下容易停在一卤代。',
      },
    ],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.4, type: 'R', label: '反应物' },
        { id: 'TSa', x: 0.07, E: 0.48, type: 'TS', label: '‡' },
        { id: 'Ip', x: 0.14, E: 0.44, type: 'I', label: '质子化酮' },
        { id: 'TS1', x: 0.3, E: 0.82, type: 'TS', label: 'TS1‡' },
        { id: 'I1', x: 0.48, E: 0.58, type: 'I', label: '烯醇' },
        { id: 'TS2', x: 0.62, E: 0.68, type: 'TS', label: 'TS2‡' },
        { id: 'I2', x: 0.75, E: 0.45, type: 'I', label: '质子化产物' },
        { id: 'TSb', x: 0.86, E: 0.5, type: 'TS', label: '‡' },
        { id: 'P', x: 1, E: 0.15, type: 'P', label: '产物' },
      ],
    },
    caveats: [],
  };
}

const BASE = baseV();
const ACID = acidV();
const CAVEATS = [
  '不对称酮（如 2-丁酮）：酸催化时主要经取代较多的（热力学更稳定的）烯醇，卤素进入取代较多的 α 位；碱性条件下动力学去质子化发生在空阻较小的 α 位，并倾向在同一碳上多卤代。具体选择性随条件变化。',
  '图中以水作为夺取 α-H 的碱、Br⁻ 作为最后夺取质子的碱，实际体系中也可以是溶剂或其他碱。',
];

const rx: Reaction = {
  ...BASE,
  id: 'alpha-halogenation',
  module: 'substitution',
  caveats: CAVEATS,
  variantFactor: 'cat',
  variants: { base: { ...BASE, caveats: CAVEATS }, acid: { ...ACID, caveats: CAVEATS } },
  factors: [
    { id: 'cat', label: '催化方式（Catalysis）', def: 0, options: [{ label: '碱（经烯醇负离子）', variant: 'base' }, { label: '酸（经烯醇）', variant: 'acid' }] },
    { id: 'x2', label: '[Br₂]', def: 0, options: [{ label: '正常' }, { label: '加倍' }] },
    { id: 'prev', label: 'α 位已有 Br（第二次卤代）', def: 0, options: [{ label: '否（第一次）' }, { label: '是' }] },
  ],
  evalFactors(sel) {
    const acid = sel.cat === 1;
    const dE: Record<string, number> = {};
    const lines: { f: string; t: string }[] = [];
    lines.push({ f: '催化方式', t: acid ? '酸催化：经烯醇（enol），烯醇化决速。' : '碱促进：经烯醇负离子（enolate），去质子化决速。' });
    if (sel.x2 === 1) {
      dE.TS2 = -0.05;
      lines.push({ f: '[Br₂]', t: '[Br₂] 加倍只降低第二步（卤化）的有效能垒；决速步是烯醇（负离子）的生成，所以总速率不变（对 X₂ 零级）。' });
    } else lines.push({ f: '[Br₂]', t: acid ? '速率 = k[酮][H⁺]，与卤素浓度无关。' : '速率 = k[酮][HO⁻]，与卤素浓度无关。' });
    if (sel.prev === 1) {
      if (acid) {
        dE.TS1 = 0.1;
        dE.I1 = 0.06;
        lines.push({ f: '已有 α-Br', t: '酸性条件下，α-Br 吸电子降低羰基氧的碱性，质子化与烯醇化都变慢，所以容易停在一卤代。' });
      } else {
        dE.TS1 = -0.12;
        dE.I1 = -0.1;
        lines.push({ f: '已有 α-Br', t: '碱性条件下，α-Br 使剩余 α-H 酸性更强，后续卤代更快，难以停在一卤代；甲基酮最终发生卤仿反应。' });
      }
    } else lines.push({ f: '已有 α-Br', t: '第一次卤代。' });
    return { dE, lines, jumps: [] };
  },
};
export default rx;
