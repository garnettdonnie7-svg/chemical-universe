import type { LpDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, fill2, rotZ, tet3, vadd, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const Z: Vec3 = [0, 0, 1];
const ang = (deg: number): Vec3 => [Math.cos(deg * D2R), Math.sin(deg * D2R), 0];
/** in-plane direction s bent away from a new group on −z (the malonate C–C bond comes from +z for Cβ; for Cα the proton comes from −z) */
const bendDn = (s: Vec3, m: number) => vnorm(vlerp(s, vadd(vmul(s, 0.943), vmul(Z, -1 / 3)), m));
const bendUp = (s: Vec3, m: number) => vnorm(vlerp(s, vadd(vmul(s, 0.943), vmul(Z, 1 / 3)), m));

/* ---------- methyl vinyl ketone (s-trans) in the xy plane; Cβ at the origin ---------- */
function mvk(mb: number, ma: number, o: { ba: number; ak: number; ko: number }): Pos {
  const p: Pos = { Cb: [0, 0, 0] };
  p.Ca = vfrom(p.Cb, bendDn(ang(-30), mb * 0.4), o.ba);
  p.Ck = vfrom(p.Ca, ang(30), o.ak);
  p.Ok = vfrom(p.Ck, ang(-30), o.ko);
  p.Cm = vfrom(p.Ck, ang(90), 1.5);
  tet3(ang(90), Z, 0).forEach((h, k) => (p['Hm' + (k + 1)] = vfrom(p.Cm, h, 1.09)));
  p.Hb1 = vfrom(p.Cb, bendDn(ang(90), mb), 1.09);
  p.Hb2 = vfrom(p.Cb, bendDn(ang(210), mb), 1.09);
  p.Ha = vfrom(p.Ca, bendUp(ang(270), ma), 1.09);
  return p;
}

/* ---------- diethyl malonate / its enolate, in a horizontal plane above Cβ ---------- */
/** ethyl ester on carbon C, ester axis d (from the malonate carbon), prefix k (1 or 2), m = sp3 bending (up) */
function ester(C0: Vec3, d: Vec3, k: string, mz: number): Pos {
  const p: Pos = {};
  const dd = bendUp(d, mz);
  const Ce = vfrom(C0, dd, 1.5);
  p['Ce' + k] = Ce;
  p['Oe' + k] = vfrom(Ce, rotZ(dd, k === '1' ? -60 : 60), 1.21);
  const dOo = rotZ(dd, k === '1' ? 60 : -60);
  const Oo = vfrom(Ce, dOo, 1.34);
  p['Oo' + k] = Oo;
  const dEt = rotZ(dOo, k === '1' ? -64 : 64);
  const Ct = vfrom(Oo, dEt, 1.45);
  p['Ct' + k] = Ct;
  const dMe = rotZ(dEt, k === '1' ? 70 : -70);
  const Cu = vfrom(Ct, dMe, 1.52);
  p['Cu' + k] = Cu;
  const [h1, h2] = fill2(Ct, Oo, Cu);
  p['Ht' + k + 'a'] = vfrom(Ct, h1, 1.09);
  p['Ht' + k + 'b'] = vfrom(Ct, h2, 1.09);
  tet3(dMe, Z, 60).forEach((h, i) => (p['Hu' + k + (i + 1)] = vfrom(Cu, h, 1.09)));
  return p;
}
/** malonate carbon Cx at (0, 0.2, z); m = 1 tetrahedral (CH2 or C–Cβ bonded), 0 planar enolate */
function malonate(z: number, m: number, withH1: boolean, h1Up: boolean): Pos {
  const C0: Vec3 = [-0.3, 0.2, z];
  const mz = h1Up ? -m : m; // substituents bend away from the fourth group (Hx1 above, or Cβ below)
  const p: Pos = { Cx: C0, ...ester(C0, ang(130), '1', mz), ...ester(C0, ang(250), '2', mz) };
  p.Hx2 = vfrom(C0, mz >= 0 ? bendUp(ang(10), mz) : bendDn(ang(10), -mz), 1.09);
  if (withH1) p.Hx1 = vfrom(C0, Z, 1.09);
  return p;
}
const ESTER_IDS = ['1', '2'].flatMap((k) => ['Ce' + k, 'Oe' + k, 'Oo' + k, 'Ct' + k, 'Cu' + k, 'Ht' + k + 'a', 'Ht' + k + 'b', 'Hu' + k + '1', 'Hu' + k + '2', 'Hu' + k + '3']);
const elOf = (id: string) => (id[0] === 'H' ? 'H' : id[0] === 'O' ? 'O' : 'C');
const esterBonds = (k: string) => [
  { a: 'Cx', b: 'Ce' + k, o: 1 }, { a: 'Ce' + k, b: 'Oe' + k, o: 2 }, { a: 'Ce' + k, b: 'Oo' + k, o: 1 }, { a: 'Oo' + k, b: 'Ct' + k, o: 1 }, { a: 'Ct' + k, b: 'Cu' + k, o: 1 },
  { a: 'Ct' + k, b: 'Ht' + k + 'a', o: 1 }, { a: 'Ct' + k, b: 'Ht' + k + 'b', o: 1 }, { a: 'Cu' + k, b: 'Hu' + k + '1', o: 1 }, { a: 'Cu' + k, b: 'Hu' + k + '2', o: 1 }, { a: 'Cu' + k, b: 'Hu' + k + '3', o: 1 },
];
const esterLps = (k: string): LpDef[] => [
  { id: 'oe' + k + 'a', atom: 'Oe' + k, away: 'Ce' + k, ang: 60, az: 0, ref: 'Oo' + k }, { id: 'oe' + k + 'b', atom: 'Oe' + k, away: 'Ce' + k, ang: 60, az: 180, ref: 'Oo' + k },
  { id: 'oo' + k + 'a', atom: 'Oo' + k, tet: ['Ce' + k, 'Ct' + k], k: 0 }, { id: 'oo' + k + 'b', atom: 'Oo' + k, tet: ['Ce' + k, 'Ct' + k], k: 1 },
];

/* ---------- ethoxide / ethanol ---------- */
function ethoxide(O: Vec3, dirOut: Vec3): Pos {
  const t = tet3(dirOut, Z, 0);
  const C = vfrom(O, t[0], 1.43);
  const dC = vnorm(vsub(C, O));
  const t2 = tet3(dC, Z, 60);
  const Cm = vfrom(C, t2[0], 1.52);
  const [h1, h2] = fill2(C, O, Cm);
  const o: Pos = { Oeo: O, Ceo: C, Cem: Cm, Heo1: vfrom(C, h1, 1.09), Heo2: vfrom(C, h2, 1.09) };
  tet3(vnorm(vsub(Cm, C)), Z, 60).forEach((h, i) => (o['Hem' + (i + 1)] = vfrom(Cm, h, 1.09)));
  return o;
}

const MVK0 = { ba: 1.34, ak: 1.48, ko: 1.22 };
const MVKe = { ba: 1.53, ak: 1.36, ko: 1.3 };
const MVKp = { ba: 1.53, ak: 1.51, ko: 1.22 };
const F: Pos[] = [];
/* 0 R: malonate high above, EtO⁻ above its acidic H */
const zR = 4.6;
const HxTop = (z: number): Vec3 => [-0.3, 0.2, z + 1.09];
F.push({ ...mvk(0, 0, MVK0), ...malonate(zR, 1, true, true), ...ethoxide(vadd(HxTop(zR), [0, 0, 1.7]), Z) });
/* 1 TS1: proton to ethoxide */
F.push({ ...mvk(0, 0, MVK0), ...malonate(zR, 0.5, false, true), Hx1: vadd(HxTop(zR), [0, 0, 0.25]), ...ethoxide(vadd(HxTop(zR), [0, 0, 1.45]), Z) });
/* 2 I1: planar enolate + EtOH; enolate descends towards Cβ */
const EtOHtop = vadd(HxTop(zR), [0, 0, 2.0]);
const OeoUp = ethoxide(EtOHtop, Z);
F.push({ ...mvk(0, 0, MVK0), ...malonate(3.4, 0, false, false), Hx1: vadd(EtOHtop, [0, 0, -0.97]), ...OeoUp });
/* 3 TS2: C–C bond forming (Michael addition) */
F.push({ ...mvk(0.5, 0, { ba: 1.42, ak: 1.42, ko: 1.26 }), ...malonate(2.2, 0.5, false, false), Hx1: vadd(EtOHtop, [0, 0, -0.97]), ...OeoUp });
/* 4 I2: ketone enolate */
const zP = 1.55;
F.push({ ...mvk(1, 0, MVKe), ...malonate(zP, 1, false, false), Hx1: vadd(EtOHtop, [0, 0, -0.97]), ...OeoUp });
/* 5 EtOH goes round to the underside of Cα */
const CaE = mvk(1, 0, MVKe).Ca;
const below = vadd(CaE, [0, 0, -2.75]);
const wp: Vec3 = [5.0, -1.2, -2.4];
F.push({ ...mvk(1, 0, MVKe), ...malonate(zP, 1, false, false), ...ethoxide(wp, vnorm([0.5, -0.4, -0.75])), Hx1: vfrom(wp, vnorm(vadd(vmul(Z, -1), vnorm(vsub(below, wp)))), 0.97) });
F.push({ ...mvk(1, 0, MVKe), ...malonate(zP, 1, false, false), ...ethoxide(below, vmul(Z, -1)), Hx1: vadd(below, [0, 0, 0.97]) });
/* 7 TS3: C-protonation of the enolate at Cα */
F.push({ ...mvk(1, 0.5, { ba: 1.53, ak: 1.43, ko: 1.26 }), ...malonate(zP, 1, false, false), ...ethoxide(vadd(CaE, [0, 0, -2.5]), vmul(Z, -1)), Hx1: vadd(CaE, [0, 0, -1.3]) });
/* 8 P */
const pm = mvk(1, 1, MVKp);
F.push({ ...pm, ...malonate(zP, 1, false, false), ...ethoxide(vadd(pm.Ca, [0, 0, -3.3]), vmul(Z, -1)), Hx1: vfrom(pm.Ca, vmul(Z, -1), 1.09) });

const rx: Reaction = {
  id: 'michael',
  module: 'addition',
  netCharge: -1,
  equation: 'CH₂(CO₂Et)₂ + CH₂=CHCOCH₃ —EtO⁻（催化）→ (EtO₂C)₂CH–CH₂CH₂COCH₃',
  view: { target: [0.6, 0, 1.8], dir: [0.55, -0.75, 0.6], dist: 22 },
  atoms: [
    ...['Cb', 'Ca', 'Ck', 'Cm'].map((id) => ({ id, el: 'C' })), { id: 'Ok', el: 'O' }, ...['Hb1', 'Hb2', 'Ha', 'Hm1', 'Hm2', 'Hm3'].map((id) => ({ id, el: 'H' })),
    { id: 'Cx', el: 'C' }, { id: 'Hx1', el: 'H' }, { id: 'Hx2', el: 'H' }, ...ESTER_IDS.map((id) => ({ id, el: elOf(id) })),
    { id: 'Oeo', el: 'O' }, { id: 'Ceo', el: 'C' }, { id: 'Cem', el: 'C' }, ...['Heo1', 'Heo2', 'Hem1', 'Hem2', 'Hem3'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    { a: 'Cb', b: 'Ca', o: 2 }, { a: 'Ca', b: 'Ck', o: 1 }, { a: 'Ck', b: 'Ok', o: 2 }, { a: 'Ck', b: 'Cm', o: 1 },
    { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, { a: 'Ca', b: 'Ha', o: 1 }, { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
    { a: 'Cx', b: 'Hx1', o: 1 }, { a: 'Cx', b: 'Hx2', o: 1 }, ...esterBonds('1'), ...esterBonds('2'),
    { a: 'Oeo', b: 'Ceo', o: 1 }, { a: 'Ceo', b: 'Cem', o: 1 }, { a: 'Ceo', b: 'Heo1', o: 1 }, { a: 'Ceo', b: 'Heo2', o: 1 }, { a: 'Cem', b: 'Hem1', o: 1 }, { a: 'Cem', b: 'Hem2', o: 1 }, { a: 'Cem', b: 'Hem3', o: 1 },
    { a: 'Oeo', b: 'Hx1', o: 0 }, { a: 'Cx', b: 'Cb', o: 0 }, { a: 'Ca', b: 'Hx1', o: 0 },
  ],
  lps: [
    { id: 'ok1', atom: 'Ok', away: 'Ck', ang: 60, az: 0, ref: 'Cm' }, { id: 'ok2', atom: 'Ok', away: 'Ck', ang: 60, az: 180, ref: 'Cm' }, { id: 'ok3', atom: 'Ok', dir: [0, 0, -1], on: 0 },
    { id: 'cxN', atom: 'Cx', toward: 'Hx1', on: 0 },
    { id: 'eoA', atom: 'Oeo', toward: 'Hx1' }, { id: 'eoB', atom: 'Oeo', tet: ['Ceo', 'Hx1'], k: 0 }, { id: 'eoC', atom: 'Oeo', tet: ['Ceo', 'Hx1'], k: 1 },
    ...esterLps('1'), ...esterLps('2'),
  ],
  orbitals: [
    {
      id: 'homoLumo',
      lobes: [
        { at: 'Cx', dir: [0, 0, -1], len: 1.1, w: 0.66, ph: 1 }, { at: 'Cx', dir: [0, 0, 1], len: 1.1, w: 0.66, ph: -1 },
        { at: 'Cb', dir: [0, 0, 1], len: 1.1, w: 0.66, ph: 1 }, { at: 'Cb', dir: [0, 0, -1], len: 1.1, w: 0.66, ph: -1 },
        { at: 'Ca', dir: [0, 0, 1], len: 0.6, w: 0.42, ph: 1 }, { at: 'Ca', dir: [0, 0, -1], len: 0.6, w: 0.42, ph: -1 },
        { at: 'Ck', dir: [0, 0, 1], len: 0.85, w: 0.52, ph: -1 }, { at: 'Ck', dir: [0, 0, -1], len: 0.85, w: 0.52, ph: 1 },
        { at: 'Ok', dir: [0, 0, 1], len: 0.6, w: 0.42, ph: 1 }, { at: 'Ok', dir: [0, 0, -1], len: 0.6, w: 0.42, ph: -1 },
      ],
      nodes: [{ between: ['Ca', 'Ck'], f: 0.5, r: 0.7 }],
    },
    {
      id: 'enolate',
      lobes: [
        { at: 'Ca', dir: [0, 0, -1], len: 1.05, w: 0.64, ph: 1 }, { at: 'Ca', dir: [0, 0, 1], len: 1.05, w: 0.64, ph: -1 },
        { at: 'Ok', dir: [0, 0, -1], len: 0.75, w: 0.48, ph: -1 }, { at: 'Ok', dir: [0, 0, 1], len: 0.75, w: 0.48, ph: 1 },
        { at: 'Hx1', toward: 'Ca', len: 0.7, w: 0.42, ph: 1 },
      ],
      nodes: [{ between: ['Ca', 'Ck'], f: 0.5, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 's1', from: { lp: 'eoA' }, to: { atom: 'Hx1' }, side: [1, 0, 0] },
    { id: 's2', from: { bond: ['Cx', 'Hx1'] }, to: { atom: 'Cx' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'm1', from: { lp: 'cxN' }, to: { atom: 'Cb' }, side: [-1, 0, 0] },
    { id: 'm2', from: { bond: ['Cb', 'Ca'] }, to: { bond: ['Ca', 'Ck'] }, side: [0, 1, 0], bend: 0.5 },
    { id: 'm3', from: { bond: ['Ck', 'Ok'] }, to: { atom: 'Ok' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'p1', from: { lp: 'ok3' }, to: { bond: ['Ck', 'Ok'] }, side: [1, 0, 0], bend: 0.4 },
    { id: 'p2', from: { bond: ['Ca', 'Ck'] }, to: { atom: 'Hx1' }, side: [0, -1, 0], bend: 0.5 },
    { id: 'p3', from: { bond: ['Oeo', 'Hx1'] }, to: { atom: 'Oeo' }, side: [1, 0, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: F[0], q: { Oeo: '−' }, arrows: ['s1', 's2'], ep: 0,
      text: '丙二酸二乙酯的 CH₂ 夹在两个酯羰基之间，酸性较强（pKa ≈ 13），EtO⁻（EtOH 的 pKa ≈ 16）即可把它去质子化。',
    },
    {
      title: '过渡态 1（TS1‡，去质子）', ts: true, pos: F[1], bonds: { 'Cx-Hx1': 0.5, 'Oeo-Hx1': 0.5 }, lp: { eoA: 0.5, cxN: 0.5 }, q: { Oeo: 'δ−', Cx: 'δ−' }, arrows: ['s1', 's2'], ep: 0.12,
      text: '质子转移，生成稳定的碳负离子。',
    },
    {
      title: '丙二酸酯烯醇负离子（Enolate）', pos: F[2], bonds: { 'Cx-Hx1': 0, 'Oeo-Hx1': 1 }, lp: { eoA: 0, cxN: 1 }, lpSpec: { cxN: { toward: 'Cb' }, eoB: { tet: ['Ceo', 'Hx1'], k: 0 }, eoC: { tet: ['Ceo', 'Hx1'], k: 1 } }, q: { Cx: '−' },
      arrows: ['m1', 'm2', 'm3'], orbs: ['homoLumo'], ep: 0.26,
      text: '负电荷离域到两个酯羰基氧上（图中写成碳负离子的共振式），是“软”的稳定碳亲核试剂。它进攻甲基乙烯基酮的 β-碳（1,4-加成）。',
      orb: '烯醇负离子的 HOMO（中心碳上的 p 叶）与 α,β-不饱和酮的 LUMO（π₃*，β-碳上系数最大，Cα–C=O 之间有节面）同相重叠。软亲核试剂与轨道控制的 β-位匹配。',
    },
    {
      title: '过渡态 2（TS2‡，C–C 成键，决速步）', ts: true, pos: F[3], bonds: { 'Cx-Cb': 0.5, 'Cb-Ca': 1.5, 'Ca-Ck': 1.5, 'Ck-Ok': 1.5 }, lp: { cxN: 0.5, ok3: 0.5 }, lpSpec: { cxN: { toward: 'Cb' } }, q: { Cx: 'δ−', Ok: 'δ−' }, arrows: ['m1', 'm2', 'm3'], orbs: ['homoLumo'], ep: 0.42,
      text: '新的 C–C 键形成，负电荷转移到酮的氧上。',
    },
    {
      title: '酮的烯醇负离子（Ketone enolate）', pos: F[4], bonds: { 'Cx-Cb': 1, 'Cb-Ca': 1, 'Ca-Ck': 2, 'Ck-Ok': 1 }, lp: { cxN: 0, ok3: 1 }, q: { Ok: '−' }, orbs: ['enolate'], ep: 0.56,
      text: '得到新的烯醇负离子（⁻O–C=C ↔ O=C–C⁻）。EtOH 把它质子化。',
      orb: '烯醇负离子的 HOMO 在 Cα 上系数大，在 Cα 上质子化得到酮。',
    },
    {
      title: 'EtOH 绕到 Cα 下方', pos: F[5], lpSpec: { eoB: { tet: ['Ceo', 'Hx1'], k: 0 }, eoC: { tet: ['Ceo', 'Hx1'], k: 1 } }, q: { Ok: '−' }, orbs: ['enolate'], ep: 0.64,
      text: '溶剂 EtOH 大量存在；图中用第一步生成的那分子 EtOH 表示。',
    },
    {
      title: 'EtOH 接近 Cα', pos: F[6], lpSpec: { eoB: { tet: ['Ceo', 'Hx1'], k: 0 }, eoC: { tet: ['Ceo', 'Hx1'], k: 1 } }, q: { Ok: '−' }, arrows: ['p1', 'p2', 'p3'], orbs: ['enolate'], ep: 0.7,
      text: 'O⁻ 的电子推回 C=O，C=C 的 π 电子夺取 EtOH 的质子。',
    },
    {
      title: '过渡态 3（TS3‡，C-质子化）', ts: true, pos: F[7], bonds: { 'Ca-Hx1': 0.5, 'Oeo-Hx1': 0.5, 'Ca-Ck': 1.5, 'Ck-Ok': 1.5 }, lp: { ok3: 0.5, eoA: 0.5 }, lpSpec: { eoA: { toward: 'Hx1' } }, q: { Ok: 'δ−', Oeo: 'δ−' }, arrows: ['p1', 'p2', 'p3'], ep: 0.8,
      text: '质子转移到 Cα。',
    },
    {
      title: '产物 + EtO⁻（Michael adduct）', pos: F[8], bonds: { 'Ca-Hx1': 1, 'Oeo-Hx1': 0, 'Ca-Ck': 1, 'Ck-Ok': 2 }, lp: { ok3: 0, eoA: 1 }, lpSpec: { eoA: { opp: ['Ceo', 'Ca'] }, eoB: { away: 'Ceo', ang: 70.5, az: 120 }, eoC: { away: 'Ceo', ang: 70.5, az: 240 } }, q: { Oeo: '−' }, ep: 1,
      text: '得到 2-(3-氧代丁基)丙二酸二乙酯，EtO⁻ 再生（催化量的碱即可）。这一步把弱的 C=C π 键换成强的 C–C σ 键，整体放热。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.12, E: 0.58, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.26, E: 0.42, type: 'I', label: '丙二酸酯负离子' },
      { id: 'TS2', x: 0.42, E: 0.74, type: 'TS', label: 'TS2‡（决速）' },
      { id: 'I2', x: 0.56, E: 0.48, type: 'I', label: '酮烯醇负离子' },
      { id: 'TS3', x: 0.8, E: 0.55, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.18, type: 'P', label: 'Michael 加成物' },
    ],
  },
  factors: [
    {
      id: 'nu', label: '亲核试剂（Nucleophile）', def: 0,
      options: [
        { label: '稳定化的烯醇负离子 / 有机铜（软）', text: '软亲核试剂与 β-碳（LUMO 系数大，轨道控制）结合：1,4-加成。' },
        { label: 'RLi、RMgX（硬）', dE: { TS2: 0.12 }, text: '硬亲核试剂受电荷控制，更容易直接进攻羰基碳（正电荷最多）：1,2-加成为主（示意：1,4 的 TS 相对升高）。', jump: 'grignard' },
      ],
    },
    {
      id: 'acc', label: 'Michael 受体（Acceptor）', def: 0,
      options: [
        { label: '甲基乙烯基酮（本例）', text: '活泼的受体。' },
        { label: '丙烯酸乙酯 / 丙烯腈', dE: { TS2: 0.05, I2: 0.06 }, text: '酯、腈的吸电子能力较弱，β-碳的 LUMO 较高，加成稍慢（示意）。' },
        { label: 'β,β-二取代烯酮', dE: { TS2: 0.12 }, text: 'β-碳上取代基增多，位阻使加成明显变慢（示意）。' },
      ],
    },
    {
      id: 'next', label: '后续反应（Follow-up）', def: 0,
      options: [
        { label: '停在加成物（本例）', text: '得到 1,5-二羰基化合物。' },
        { label: '分子内羟醛缩合', text: '1,5-二羰基化合物再发生分子内羟醛缩合并脱水，生成环己烯酮：Robinson 成环。', jump: 'robinson' },
      ],
    },
  ],
  caveats: [
    '酮烯醇负离子也可能先在氧上质子化（得到烯醇），再互变为酮；图中直接画 C-质子化。',
    '丙二酸酯烯醇负离子的负电荷主要在两个羰基氧上；图中按碳负离子共振式画出孤对电子。',
  ],
};
export default rx;
