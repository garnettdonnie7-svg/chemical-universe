import type { LpMode, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill1, fill2, vadd, vcross, vdot, vfrom, vlen, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { BUTENE_ATOMS, buteneBonds, cisButene, pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Z: Vec3 = [0, 0, 1];
/* Rodrigues rotation of v about axis ax */
function rot(v: Vec3, ax: Vec3, deg: number): Vec3 {
  const k = vnorm(ax);
  const a = deg * D2R;
  return vadd(vadd(vmul(v, Math.cos(a)), vmul(vcross(k, v), Math.sin(a))), vmul(k, vdot(k, v) * (1 - Math.cos(a))));
}
const rotAbout = (p: Pos, keys: string[], C: Vec3, deg: number): Pos => {
  const o = { ...p };
  keys.forEach((k) => (o[k] = vadd(C, rot(vsub(p[k], C), Z, deg))));
  return o;
};
const shift = (p: Pos, keys: string[], d: Vec3): Pos => {
  const o = { ...p };
  keys.forEach((k) => (o[k] = vadd(p[k], d)));
  return o;
};
const dist = (a: Vec3, b: Vec3) => vlen(vsub(a, b));

/*
 * cis-2-Butene from cisButene(): C1 (left) = C2 (origin), π normal +y, both methyls behind (-z).
 * MnO4− approaches the top face; the O=Mn=O unit that adds (Oa, Mn, Ob) lies in the xy plane above the C=C,
 * the two remaining O ligands (Oc oxo front, Od the O− back) point up and out along ±z.
 */
function mn4(dCC: number, dCO: number, dOO: number, dMnO: number, a: number): Pos {
  const mx = -dCC / 2;
  const off = (dOO - dCC) / 2;
  const yO = Math.sqrt(dCO * dCO - off * off);
  const Mn: Vec3 = [mx, yO + Math.sqrt(dMnO * dMnO - (dOO / 2) ** 2), 0];
  const c = Math.cos(a * D2R);
  const s = Math.sin(a * D2R);
  return { Mn, Oa: [mx - dOO / 2, yO, 0], Ob: [mx + dOO / 2, yO, 0], Oc: vfrom(Mn, [0, c, s], 1.63), Od: vfrom(Mn, [0, c, -s], 1.63) };
}
/* water: Ha along dA, Hb at 104.5 deg toward `hint` */
const water = (O: Vec3, dA: Vec3, hint: Vec3, a: string, b: string): Pos => ({ [a]: vfrom(O, dA, 0.97), [b]: vfrom(O, bent(vnorm(dA), hint, 104.5), 0.97) });

const R0 = cisButene(1.34, 0, 0, 1);
const R1 = cisButene(1.36, 0.08, 0.08, 1);
const RT = cisButene(1.43, 0.5, 0.5, 1);
const RP = cisButene(1.54, 1, 1, 1);

/* two spectator waters, parked left and right until they are needed */
const Ow1F: Vec3 = [-5.2, 2.6, 0.9];
const Ow2F: Vec3 = [3.9, 2.6, 0.9];
const W1F = { Ow1: Ow1F, ...water(Ow1F, [1, 0.15, -0.3], [0, 1, 0], 'Hw1a', 'Hw1b') };
const W2F = { Ow2: Ow2F, ...water(Ow2F, [-1, 0.15, -0.3], [0, 1, 0], 'Hw2a', 'Hw2b') };
const WF = { ...W1F, ...W2F };

/* k0–k3: cycloaddition */
const F: Pos[] = [];
F.push({ ...R0, ...mn4(1.34, 3.7, 2.66, 1.63, 54.75), ...WF });
F.push({ ...R1, ...mn4(1.36, 2.95, 2.66, 1.63, 54.75), ...WF });
F.push({ ...RT, ...mn4(1.43, 2.0, 2.55, 1.72, 56), ...WF });
const E: Pos = { ...RP, ...mn4(1.54, 1.43, 2.45, 1.8, 58), ...WF };
F.push(E);

/*
 * Hydrolysis TS (four-centre Mn–Ow–H–Ox): the water O is placed 2.0 A from Mn, cis to the breaking Mn–Ox bond,
 * by a small direction search (Ow···Ox about 2.35 A, clear of the other Mn ligands, C–Ox–H kept near 115 deg);
 * the transferring H bridges Ow and Ox, bulged away from Mn.
 */
function attack(G: Pos, Ox: string, Cx: string, avoid: string[]) {
  const hOf = (O: Vec3) => {
    const m = vlerp(O, G[Ox], 0.5);
    return vfrom(m, vsub(m, G.Mn), Math.sqrt(Math.max(0.01, 1.2 ** 2 - (dist(O, G[Ox]) / 2) ** 2)));
  };
  const angC = (H: Vec3) => Math.acos(vdot(vnorm(vsub(H, G[Ox])), vnorm(vsub(G[Cx], G[Ox])))) / D2R;
  let best: Vec3 = [0, 1, 0];
  let bc = Infinity;
  for (let th = 5; th < 180; th += 5)
    for (let ph = 0; ph < 360; ph += 5) {
      const d: Vec3 = [Math.sin(th * D2R) * Math.cos(ph * D2R), Math.cos(th * D2R), Math.sin(th * D2R) * Math.sin(ph * D2R)];
      const O = vfrom(G.Mn, d, 2.0);
      let c = 4 * (dist(O, G[Ox]) - 2.3) ** 2 + ((angC(hOf(O)) - 115) / 40) ** 2;
      avoid.forEach((k) => (c += Math.max(0, (k[0] === "H" ? 1.9 : 2.3) - dist(O, G[k])) ** 2 * 4));
      if (c < bc) [bc, best] = [c, d];
    }
  const O = vfrom(G.Mn, best, 2.0);
  return { O, H: hOf(O), d: best };
}

/* k4: TS2, first hydrolysis — water O adds to Mn, its H moves to Oa, Mn–Oa breaks */
const MNG = ['Mn', 'Oc', 'Od'];
const sg1 = dist(vadd(E.Ob, rot(vsub(E.Mn, E.Ob), Z, 10)), E.Oa) > dist(E.Mn, E.Oa) ? 1 : -1;
const T2 = rotAbout(E, MNG, E.Ob, sg1 * 8);
const A1 = attack(T2, 'Oa', 'C1', ['Oc', 'Od', 'Ob']);
/* second water H on a tetrahedral slot of O (bonded/bonding to Mn and to H), the slot farther from the oxo ligands */
const hb1 = (O: Vec3, Hx: Vec3, Mn: Vec3, G: Pos) => {
  const [u, v] = fill2(O, Mn, Hx);
  const far = (d: Vec3) => Math.min(dist(vfrom(O, d, 0.97), G.Oc), dist(vfrom(O, d, 0.97), G.Od));
  return vfrom(O, far(u) > far(v) ? u : v, 0.97);
};
F.push({ ...T2, Ow1: A1.O, Hw1a: A1.H, Hw1b: hb1(A1.O, A1.H, T2.Mn, T2) });

/* k5: Mn(VI) mono-ester: Mn–OH and C1–OH formed; the Mn unit swings about Ob away from Oa */
const PHI2 = 40;
const I2 = rotAbout(E, MNG, E.Ob, sg1 * PHI2);
/* Ow1 takes the free tetrahedral slot of the 4-coordinate M(V/VI) unit */
const dW1 = fill1(I2.Mn, I2.Ob, I2.Oc, I2.Od);
I2.Ow1 = vfrom(I2.Mn, dW1, 1.85);
const hw1Old = vadd(I2.Mn, rot(vsub(hb1(A1.O, A1.H, T2.Mn, T2), T2.Mn), Z, sg1 * (PHI2 - 8)));
I2.Hw1b = vfrom(I2.Ow1, bent(vmul(dW1, -1), vsub(hw1Old, I2.Ow1), 109), 0.97);
I2.Hw1a = vfrom(E.Oa, bent(vnorm(vsub(E.C1, E.Oa)), vsub(A1.H, E.Oa), 108), 0.97);
F.push(I2);

/* k6: TS3, second hydrolysis at the Mn–Ob bond */
const G1 = [...MNG, 'Ow1', 'Hw1b'];
const dB = vnorm(vsub(I2.Ob, I2.Mn));
const T3 = shift(I2, G1, vmul(dB, -0.2));
const A2 = attack(T3, 'Ob', 'C2', ['Oc', 'Od', 'Ow1', 'Hw1b', 'Oa', 'Hw1a']);
F.push({ ...T3, Ow2: A2.O, Hw2a: A2.H, Hw2b: hb1(A2.O, A2.H, T3.Mn, T3) });

/* k7: meso-2,3-butanediol + [MnO2(OH)2]− drifting away */
const dW2 = fill1(T3.Mn, T3.Ow1, T3.Oc, T3.Od);
const P0: Pos = { ...T3, Ow2: vfrom(T3.Mn, dW2, 1.85) };
P0.Hw2b = vfrom(P0.Ow2, bent(vmul(dW2, -1), vsub(hb1(A2.O, A2.H, T3.Mn, T3), A2.O), 109), 0.97);
P0.Hw2a = vfrom(I2.Ob, bent(vnorm(vsub(I2.C2, I2.Ob)), vsub(A2.H, I2.Ob), 108), 0.97);
F.push(shift(P0, [...G1, 'Ow2', 'Hw2b'], vadd(vmul(dB, -2.2), [0, 0.8, 0])));

/* roll the C2 methyl hydrogens so the two cis methyls do not touch in the sp3 frames */
F.forEach((f) => {
  ['1', '2'].forEach((m, i) => {
    const ax = vsub(f['Cm' + m], f['C' + m]);
    ['a', 'b', 'c'].forEach((_, j) => (f['Hm' + m + (j + 1)] = vadd(f['Cm' + m], rot(vsub(f['Hm' + m + (j + 1)], f['Cm' + m]), ax, [0, 90][i]))));
  });
});
const mnNote = (t: string): NoteDef[] => [{ id: 'ox', at: 'Mn', off: [2.4, 0.9, 0.6], text: t }];
const OXO: Record<string, LpMode> = {
  oc1: { away: 'Mn', ang: 60, az: 90, ref: 'Oa' }, oc2: { away: 'Mn', ang: 60, az: 270, ref: 'Oa' },
  od1: { away: 'Mn', ang: 70.5, az: 0, ref: 'Oa' }, od2: { away: 'Mn', ang: 70.5, az: 120, ref: 'Oa' }, od3: { away: 'Mn', ang: 70.5, az: 240, ref: 'Oa' },
};
const EST: Record<string, LpMode> = { oa1: { tet: ['C1', 'Mn'], k: 0 }, oa2: { tet: ['C1', 'Mn'], k: 1 }, ob1: { tet: ['C2', 'Mn'], k: 0 }, ob2: { tet: ['C2', 'Mn'], k: 1 } };
const W1ON: Record<string, LpMode> = { ow1a: { toward: 'Mn' } };
const MONO: Record<string, LpMode> = { oa1: { tet: ['C1', 'Hw1a'], k: 0 }, oa2: { tet: ['C1', 'Hw1a'], k: 1 }, ow1b: { tet: ['Mn', 'Hw1b'], k: 0 }, ow1c: { tet: ['Mn', 'Hw1b'], k: 1 } };
const OB_EST: Record<string, LpMode> = { ob1: { tet: ['C2', 'Mn'], k: 0 }, ob2: { tet: ['C2', 'Mn'], k: 1 }, ow2a: { toward: 'Mn' } };
const DIOL: Record<string, LpMode> = { ob1: { tet: ['C2', 'Hw2a'], k: 0 }, ob2: { tet: ['C2', 'Hw2a'], k: 1 }, ow2b: { tet: ['Mn', 'Hw2b'], k: 0 }, ow2c: { tet: ['Mn', 'Hw2b'], k: 1 } };
const Q = { Od: '−' };

const rx: Reaction = {
  id: 'permanganate',
  module: 'oxidation',
  netCharge: -1,
  equation: '顺-2-丁烯 + MnO₄⁻ →（冷、稀、碱性）锰酸(V)酯 →（2 H₂O）内消旋-2,3-丁二醇 + [MnO₂(OH)₂]⁻（Mn(V)，随后转化为 MnO₂）',
  view: { target: [-0.8, 1.6, 0], dir: [0.25, 0.3, 1], dist: 16 },
  atoms: [
    ...BUTENE_ATOMS,
    { id: 'Mn', el: 'Mn' }, ...['Oa', 'Ob', 'Oc', 'Od', 'Ow1', 'Ow2'].map((id) => ({ id, el: 'O' })),
    ...['Hw1a', 'Hw1b', 'Hw2a', 'Hw2b'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    ...buteneBonds(2),
    { a: 'Mn', b: 'Oa', o: 2 }, { a: 'Mn', b: 'Ob', o: 2 }, { a: 'Mn', b: 'Oc', o: 2 }, { a: 'Mn', b: 'Od', o: 1 },
    { a: 'C1', b: 'Oa', o: 0 }, { a: 'C2', b: 'Ob', o: 0 },
    { a: 'Ow1', b: 'Hw1a', o: 1 }, { a: 'Ow1', b: 'Hw1b', o: 1 }, { a: 'Ow2', b: 'Hw2a', o: 1 }, { a: 'Ow2', b: 'Hw2b', o: 1 },
    { a: 'Mn', b: 'Ow1', o: 0 }, { a: 'Mn', b: 'Ow2', o: 0 }, { a: 'Oa', b: 'Hw1a', o: 0 }, { a: 'Ob', b: 'Hw2a', o: 0 },
  ],
  lps: [
    { id: 'oa1', atom: 'Oa', away: 'Mn', ang: 60, az: 90, ref: 'Ob' }, { id: 'oa2', atom: 'Oa', away: 'Mn', ang: 60, az: 270, ref: 'Ob' },
    { id: 'ob1', atom: 'Ob', away: 'Mn', ang: 60, az: 90, ref: 'Oa' }, { id: 'ob2', atom: 'Ob', away: 'Mn', ang: 60, az: 270, ref: 'Oa' },
    { id: 'oc1', atom: 'Oc', away: 'Mn', ang: 60, az: 90, ref: 'Oa' }, { id: 'oc2', atom: 'Oc', away: 'Mn', ang: 60, az: 270, ref: 'Oa' },
    { id: 'od1', atom: 'Od', away: 'Mn', ang: 70.5, az: 0, ref: 'Oa' }, { id: 'od2', atom: 'Od', away: 'Mn', ang: 70.5, az: 120, ref: 'Oa' }, { id: 'od3', atom: 'Od', away: 'Mn', ang: 70.5, az: 240, ref: 'Oa' },
    { id: 'ow1a', atom: 'Ow1', tet: ['Hw1a', 'Hw1b'], k: 0 }, { id: 'ow1b', atom: 'Ow1', tet: ['Hw1a', 'Hw1b'], k: 1 }, { id: 'ow1c', atom: 'Ow1', tet: ['Mn', 'Hw1b'], k: 1, on: 0 },
    { id: 'ow2a', atom: 'Ow2', tet: ['Hw2a', 'Hw2b'], k: 0 }, { id: 'ow2b', atom: 'Ow2', tet: ['Hw2a', 'Hw2b'], k: 1 }, { id: 'ow2c', atom: 'Ow2', tet: ['Mn', 'Hw2b'], k: 1, on: 0 },
  ],
  orbitals: [
    {
      /* alkene π (HOMO) + in-plane Mn d / O p π* combination of the O=Mn=O unit (LUMO); qualitative */
      id: 'fmo',
      lobes: [
        ...pz('C1', 1, 0.95, 0.58), ...pz('C2', 1, 0.95, 0.58),
        { at: 'Oa', toward: 'C1', len: 0.75, w: 0.46, ph: 1 }, { at: 'Oa', away: 'C1', len: 0.6, w: 0.4, ph: -1 },
        { at: 'Ob', toward: 'C2', len: 0.75, w: 0.46, ph: 1 }, { at: 'Ob', away: 'C2', len: 0.6, w: 0.4, ph: -1 },
        { at: 'Mn', dir: [0, -1, 0], len: 0.7, w: 0.38, ph: -1 }, { at: 'Mn', dir: [0, 1, 0], len: 0.7, w: 0.38, ph: -1 },
        { at: 'Mn', dir: [-1, 0, 0], len: 0.7, w: 0.38, ph: 1 }, { at: 'Mn', dir: [1, 0, 0], len: 0.7, w: 0.38, ph: 1 },
      ],
      nodes: [{ between: ['Mn', 'Oa'], f: 0.5, r: 0.42 }, { between: ['Mn', 'Ob'], f: 0.5, r: 0.42 }],
    },
  ],
  arrows: [
    { id: 'c1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C1', 'Oa'] }, side: [-1, 0, 0.6], bend: 0.45 },
    { id: 'c2', from: { bond: ['Mn', 'Oa'] }, to: { atom: 'Mn' }, side: [-1, 0.5, 0.5], bend: 0.45 },
    { id: 'c3', from: { bond: ['Mn', 'Ob'] }, to: { bond: ['Ob', 'C2'] }, side: [1, 0, 0.6], bend: 0.45 },
    { id: 'h1', from: { lp: 'ow1a' }, to: { atom: 'Mn' }, side: [0, 1, 0.5] },
    { id: 'h2', from: { bond: ['Mn', 'Oa'] }, to: { bond: ['Oa', 'Hw1a'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'h3', from: { bond: ['Ow1', 'Hw1a'] }, to: { atom: 'Ow1' }, side: [0, -1, 0.5], bend: 0.45 },
    { id: 'k1', from: { lp: 'ow2a' }, to: { atom: 'Mn' }, side: [0, 1, 0.5] },
    { id: 'k2', from: { bond: ['Mn', 'Ob'] }, to: { bond: ['Ob', 'Hw2a'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'k3', from: { bond: ['Ow2', 'Hw2a'] }, to: { atom: 'Ow2' }, side: [0, -1, 0.5], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '顺-2-丁烯 + MnO₄⁻（Reactants）', pos: F[0], lpSpec: OXO, q: Q, notes: mnNote('Mn(VII) · d⁰'), ep: 0,
      text: '高锰酸根是四面体形的 Mn(VII)（d⁰），紫色。负电荷实际上分散在四个 O 上，图中画在一个 O 上。',
    },
    {
      title: '[3+2] 环加成（Cycloaddition）', pos: F[1], lpSpec: OXO, q: Q, arrows: ['c1', 'c2', 'c3'], orbs: ['fmo'], notes: mnNote('Mn(VII) · d⁰'), ep: 0.1,
      text: '与 OsO₄ 相同：O=Mn=O 的两个 O 从烯烃的同一面同时成键，一对电子流向 Mn，Mn(VII) 被还原为 Mn(V)。',
      orb: '烯烃 π（HOMO）与 O=Mn=O 面内的 Mn d–O p 反键组合（LUMO，定性示意）对称性匹配，两个 C–O 键在同一面形成。',
    },
    {
      title: '过渡态 1（TS1‡，协同 [3+2]，决速）', ts: true, pos: F[2], bonds: { 'C1-C2': 1.5, 'C1-Oa': 0.5, 'C2-Ob': 0.5, 'Mn-Oa': 1.5, 'Mn-Ob': 1.5 }, lpSpec: OXO, q: { Od: '−', Oa: 'δ−', Ob: 'δ−' }, arrows: ['c1', 'c2', 'c3'], orbs: ['fmo'], notes: mnNote('Mn(VII) → Mn(V)'), ep: 0.22,
      text: '五元环过渡态，两个 C–O 键同步形成：顺式加成，立体专一。',
    },
    {
      title: '环状锰酸(V)酯（Manganate ester）', pos: F[3], bonds: { 'C1-C2': 1, 'C1-Oa': 1, 'C2-Ob': 1, 'Mn-Oa': 1, 'Mn-Ob': 1 }, lpSpec: { ...OXO, ...EST, ...W1ON }, q: Q, arrows: ['h1', 'h2', 'h3'], notes: mnNote('Mn(V) · d²'), ep: 0.4,
      text: '五元环锰酸(V)酯，两个 C–O 键在原双键的同一侧。碱性水溶液中它很快水解；若溶液是酸性或加热，Mn 会继续氧化，导致 C–C 断裂（见影响因素）。',
    },
    {
      title: '过渡态 2（TS2‡，第一次水解）', ts: true, pos: F[4], bonds: { 'Mn-Ow1': 0.5, 'Mn-Oa': 0.5, 'Ow1-Hw1a': 0.5, 'Oa-Hw1a': 0.5 }, lp: { ow1a: 0.5, ow1c: 0.5 }, lpSpec: { ...OXO, ...EST, ...W1ON }, q: { Od: '−', Ow1: 'δ+', Oa: 'δ−' }, arrows: ['h1', 'h2', 'h3'], notes: mnNote('Mn(V)'), ep: 0.52,
      text: '水加到 Mn 上并把质子交给烷氧基 O，Mn–O 键断裂（水解的分步细节待核实，这里用四中心过渡态示意）。',
    },
    {
      title: '单水解中间体', pos: F[5], bonds: { 'Mn-Ow1': 1, 'Mn-Oa': 0, 'Ow1-Hw1a': 0, 'Oa-Hw1a': 1 }, lp: { ow1a: 0, ow1c: 1 }, lpSpec: { ...OXO, ...MONO, ...OB_EST }, q: Q, arrows: ['k1', 'k2', 'k3'], notes: mnNote('Mn(V) · d²'), ep: 0.64,
      text: 'C1 上已经是 OH，第二分子水再断开 Mn–Ob 键。',
    },
    {
      title: '过渡态 3（TS3‡，第二次水解）', ts: true, pos: F[6], bonds: { 'Mn-Ow2': 0.5, 'Mn-Ob': 0.5, 'Ow2-Hw2a': 0.5, 'Ob-Hw2a': 0.5 }, lp: { ow2a: 0.5, ow2c: 0.5 }, lpSpec: { ...OXO, ...MONO, ...OB_EST }, q: { Od: '−', Ow2: 'δ+', Ob: 'δ−' }, arrows: ['k1', 'k2', 'k3'], notes: mnNote('Mn(V)'), ep: 0.76,
      text: '第二次水解释放出二醇。',
    },
    {
      title: '内消旋-2,3-丁二醇 + Mn(V)', pos: F[7], bonds: { 'Mn-Ow2': 1, 'Mn-Ob': 0, 'Ow2-Hw2a': 0, 'Ob-Hw2a': 1 }, lp: { ow2a: 0, ow2c: 1 }, lpSpec: { ...OXO, ...MONO, ...DIOL }, q: Q, notes: mnNote('Mn(V) · d²'), ep: 1,
      text: '顺-2-丁烯经顺式加成得到内消旋-2,3-丁二醇。Mn(V) 物种不稳定，最终生成棕色 MnO₂ 沉淀；紫色褪去、出现棕色沉淀就是检验 C=C 的 Baeyer 试验。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.6, type: 'R', label: '烯烃 + MnO₄⁻' },
      { id: 'TS1', x: 0.22, E: 0.85, type: 'TS', label: 'TS1‡（[3+2]，决速）' },
      { id: 'I1', x: 0.4, E: 0.28, type: 'I', label: '锰酸(V)酯' },
      { id: 'TS2', x: 0.52, E: 0.58, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.64, E: 0.32, type: 'I', label: '单水解中间体' },
      { id: 'TS3', x: 0.76, E: 0.56, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.18, type: 'P', label: '二醇 + Mn(V)' },
    ],
  },
  factors: [
    {
      id: 'cond', label: '条件（Conditions）', def: 0,
      options: [
        { label: '冷、稀、碱性（本例）', text: '锰酸酯迅速水解，停在顺式邻二醇这一步。' },
        { label: '热、浓或酸性', dE: { TS2: 0.2, TS3: 0.2 }, text: '水解变慢、氧化继续：邻二醇的 C–C 键被切断，本例得到两分子乙酸（若是末端烯烃，=CH₂ 会变成 CO₂）。产物改变；邻二醇断裂的机理可参考高碘酸断裂（示意）。', jump: 'periodate' },
        { label: '相转移催化（季铵盐，有机溶剂）', text: 'MnO₄⁻ 以离子对形式进入有机相（“紫色苯”），反应更均匀，但仍容易过度氧化。' },
      ],
    },
    {
      id: 'alk', label: '烯烃（Alkene）', def: 0,
      options: [
        { label: '顺-2-丁烯（本例）', text: '顺式加成 → 内消旋-2,3-丁二醇。' },
        { label: '反-2-丁烯', text: '顺式加成 → (2R,3R)/(2S,3S)-2,3-丁二醇外消旋体。' },
        { label: '富电子的多取代烯烃', dE: { TS1: -0.1 }, text: '高锰酸根是亲电性氧化剂，富电子烯烃反应更快（示意）。' },
      ],
    },
    {
      id: 'ox', label: '与其他双羟基化比较', def: 0,
      options: [
        { label: 'KMnO₄（本例）', text: '便宜，但产率常不高，容易过度氧化。' },
        { label: 'OsO₄ / NMO', text: '同样经五元环酯顺式加成，选择性好、产率高，但 Os 昂贵且剧毒，只用催化量。', jump: 'osmium-dihydroxylation' },
        { label: '环氧化后开环', text: '过氧酸环氧化再酸性水解开环得到反式二醇，与本反应立体化学相反。', jump: 'epoxidation' },
      ],
    },
  ],
  caveats: [
    '负电荷画在一个 O 上，实际离域在 Mn 的各个 O 上。',
    '水解的分步细节待核实，这里用两步四中心过渡态示意；Mn(V) 之后如何转化为 MnO₂ 没有画出。',
  ],
};
export default rx;
