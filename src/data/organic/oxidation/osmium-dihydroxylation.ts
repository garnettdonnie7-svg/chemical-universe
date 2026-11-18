import type { LpMode, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill1, fill2, vadd, vcross, vdot, vfrom, vlen, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { CYHEX_ATOMS, cyclohexene, cyhexBonds, pz } from '../helpers.ts';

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
 * Cyclohexene from cyclohexene(): C1 (left) = C2 (origin), π normal +y, ring carbons C3–C6 behind (-z).
 * OsO4 approaches the top face; the O=Os=O unit that adds (Oa, Os, Ob) lies in the xy plane above the C=C,
 * the two remaining oxo ligands (Oc front, Od back) point up and out along ±z.
 */
function os4(dCC: number, dCO: number, dOO: number, dOsO: number, a: number): Pos {
  const mx = -dCC / 2;
  const off = (dOO - dCC) / 2;
  const yO = Math.sqrt(dCO * dCO - off * off);
  const Os: Vec3 = [mx, yO + Math.sqrt(dOsO * dOsO - (dOO / 2) ** 2), 0];
  const c = Math.cos(a * D2R);
  const s = Math.sin(a * D2R);
  return { Os, Oa: [mx - dOO / 2, yO, 0], Ob: [mx + dOO / 2, yO, 0], Oc: vfrom(Os, [0, c, s], 1.71), Od: vfrom(Os, [0, c, -s], 1.71) };
}
/* water: Ha along dA, Hb at 104.5 deg toward `hint` */
const water = (O: Vec3, dA: Vec3, hint: Vec3, a: string, b: string): Pos => ({ [a]: vfrom(O, dA, 0.97), [b]: vfrom(O, bent(vnorm(dA), hint, 104.5), 0.97) });

const R0 = cyclohexene(1.34, 0, 1, 0, 1).p;
const R1 = cyclohexene(1.36, 0.08, 1, 0.08, 1).p;
const RT = cyclohexene(1.43, 0.5, 1, 0.5, 1).p;
const RP = cyclohexene(1.54, 1, 1, 1, 1).p;

/* two spectator waters, parked left and right until they are needed */
const Ow1F: Vec3 = [-5.2, 2.6, 0.9];
const Ow2F: Vec3 = [3.9, 2.6, 0.9];
const W1F = { Ow1: Ow1F, ...water(Ow1F, [1, 0.15, -0.3], [0, 1, 0], 'Hw1a', 'Hw1b') };
const W2F = { Ow2: Ow2F, ...water(Ow2F, [-1, 0.15, -0.3], [0, 1, 0], 'Hw2a', 'Hw2b') };
const WF = { ...W1F, ...W2F };

/* k0–k3: cycloaddition */
const F: Pos[] = [];
F.push({ ...R0, ...os4(1.34, 3.7, 2.79, 1.71, 54.75), ...WF });
F.push({ ...R1, ...os4(1.36, 2.95, 2.79, 1.71, 54.75), ...WF });
F.push({ ...RT, ...os4(1.43, 2.0, 2.66, 1.82, 56), ...WF });
const E: Pos = { ...RP, ...os4(1.54, 1.43, 2.5, 1.93, 58), ...WF };
F.push(E);

/*
 * Hydrolysis TS (four-centre Os–Ow–H–Ox): the water O is placed 2.1 A from Os, cis to the breaking Os–Ox bond,
 * by a small direction search (Ow···Ox about 2.35 A, clear of the other Os ligands, C–Ox–H kept near 115 deg);
 * the transferring H bridges Ow and Ox, bulged away from Os.
 */
function attack(G: Pos, Ox: string, Cx: string, avoid: string[]) {
  const hOf = (O: Vec3) => {
    const m = vlerp(O, G[Ox], 0.5);
    return vfrom(m, vsub(m, G.Os), Math.sqrt(Math.max(0.01, 1.2 ** 2 - (dist(O, G[Ox]) / 2) ** 2)));
  };
  const angC = (H: Vec3) => Math.acos(vdot(vnorm(vsub(H, G[Ox])), vnorm(vsub(G[Cx], G[Ox])))) / D2R;
  let best: Vec3 = [0, 1, 0];
  let bc = Infinity;
  for (let th = 5; th < 180; th += 5)
    for (let ph = 0; ph < 360; ph += 5) {
      const d: Vec3 = [Math.sin(th * D2R) * Math.cos(ph * D2R), Math.cos(th * D2R), Math.sin(th * D2R) * Math.sin(ph * D2R)];
      const O = vfrom(G.Os, d, 2.1);
      let c = 4 * (dist(O, G[Ox]) - 2.3) ** 2 + ((angC(hOf(O)) - 115) / 40) ** 2;
      avoid.forEach((k) => (c += Math.max(0, (k[0] === 'H' ? 1.9 : 2.5) - dist(O, G[k])) ** 2 * 4));
      if (c < bc) [bc, best] = [c, d];
    }
  const O = vfrom(G.Os, best, 2.1);
  return { O, H: hOf(O), d: best };
}

/* k4: TS2, first hydrolysis — water O adds to Os, its H moves to Oa, Os–Oa breaks */
const OSG = ['Os', 'Oc', 'Od'];
const sg1 = dist(vadd(E.Ob, rot(vsub(E.Os, E.Ob), Z, 10)), E.Oa) > dist(E.Os, E.Oa) ? 1 : -1;
const T2 = rotAbout(E, OSG, E.Ob, sg1 * 8);
const A1 = attack(T2, 'Oa', 'C1', ['Oc', 'Od', 'Ob']);
/* second water H on a tetrahedral slot of O (bonded/bonding to Os and to H), the slot farther from the oxo ligands */
const hb1 = (O: Vec3, Hx: Vec3, Os: Vec3, G: Pos) => {
  const [u, v] = fill2(O, Os, Hx);
  const far = (d: Vec3) => Math.min(dist(vfrom(O, d, 0.97), G.Oc), dist(vfrom(O, d, 0.97), G.Od));
  return vfrom(O, far(u) > far(v) ? u : v, 0.97);
};
F.push({ ...T2, Ow1: A1.O, Hw1a: A1.H, Hw1b: hb1(A1.O, A1.H, T2.Os, T2) });

/* k5: Os(VI) mono-ester: Os–OH and C1–OH formed; the Os unit swings about Ob away from Oa */
const PHI2 = 40;
const I2 = rotAbout(E, OSG, E.Ob, sg1 * PHI2);
/* Ow1 takes the free tetrahedral slot of the 4-coordinate M(V/VI) unit */
const dW1 = fill1(I2.Os, I2.Ob, I2.Oc, I2.Od);
I2.Ow1 = vfrom(I2.Os, dW1, 1.95);
const hw1Old = vadd(I2.Os, rot(vsub(hb1(A1.O, A1.H, T2.Os, T2), T2.Os), Z, sg1 * (PHI2 - 8)));
I2.Hw1b = vfrom(I2.Ow1, bent(vmul(dW1, -1), vsub(hw1Old, I2.Ow1), 109), 0.97);
I2.Hw1a = vfrom(E.Oa, bent(vnorm(vsub(E.C1, E.Oa)), vsub(A1.H, E.Oa), 108), 0.97);
F.push(I2);

/* k6: TS3, second hydrolysis at the Os–Ob bond */
const G1 = [...OSG, 'Ow1', 'Hw1b'];
const dB = vnorm(vsub(I2.Ob, I2.Os));
const T3 = shift(I2, G1, vmul(dB, -0.2));
const A2 = attack(T3, 'Ob', 'C2', ['Oc', 'Od', 'Ow1', 'Hw1b', 'Oa', 'Hw1a']);
F.push({ ...T3, Ow2: A2.O, Hw2a: A2.H, Hw2b: hb1(A2.O, A2.H, T3.Os, T3) });

/* k7: cis-1,2-cyclohexanediol + OsO2(OH)2 drifting away */
const dW2 = fill1(T3.Os, T3.Ow1, T3.Oc, T3.Od);
const P0: Pos = { ...T3, Ow2: vfrom(T3.Os, dW2, 1.95) };
P0.Hw2b = vfrom(P0.Ow2, bent(vmul(dW2, -1), vsub(hb1(A2.O, A2.H, T3.Os, T3), A2.O), 109), 0.97);
P0.Hw2a = vfrom(I2.Ob, bent(vnorm(vsub(I2.C2, I2.Ob)), vsub(A2.H, I2.Ob), 108), 0.97);
F.push(shift(P0, [...G1, 'Ow2', 'Hw2b'], vadd(vmul(dB, -2.2), [0, 0.8, 0])));

const osNote = (t: string): NoteDef[] => [{ id: 'ox', at: 'Os', off: [2.6, 0.9, 0.6], text: t }];
const OXO: Record<string, LpMode> = {
  oc1: { away: 'Os', ang: 60, az: 90, ref: 'Oa' }, oc2: { away: 'Os', ang: 60, az: 270, ref: 'Oa' },
  od1: { away: 'Os', ang: 60, az: 90, ref: 'Oa' }, od2: { away: 'Os', ang: 60, az: 270, ref: 'Oa' },
};
const EST: Record<string, LpMode> = { oa1: { tet: ['C1', 'Os'], k: 0 }, oa2: { tet: ['C1', 'Os'], k: 1 }, ob1: { tet: ['C2', 'Os'], k: 0 }, ob2: { tet: ['C2', 'Os'], k: 1 } };
const W1ON: Record<string, LpMode> = { ow1a: { toward: 'Os' } };
const MONO: Record<string, LpMode> = { oa1: { tet: ['C1', 'Hw1a'], k: 0 }, oa2: { tet: ['C1', 'Hw1a'], k: 1 }, ow1b: { tet: ['Os', 'Hw1b'], k: 0 }, ow1c: { tet: ['Os', 'Hw1b'], k: 1 } };
const DIOL: Record<string, LpMode> = { ob1: { tet: ['C2', 'Hw2a'], k: 0 }, ob2: { tet: ['C2', 'Hw2a'], k: 1 }, ow2b: { tet: ['Os', 'Hw2b'], k: 0 }, ow2c: { tet: ['Os', 'Hw2b'], k: 1 } };

const rx: Reaction = {
  id: 'osmium-dihydroxylation',
  module: 'oxidation',
  netCharge: 0,
  equation: '环己烯 + OsO₄ → 锇酸(VI)酯 →（2 H₂O）顺-1,2-环己二醇 + OsO₂(OH)₂；OsO₂(OH)₂ + NMO → OsO₄ + NMM + H₂O（OsO₄ 催化量）',
  view: { target: [-0.8, 1.8, 0], dir: [0.25, 0.3, 1], dist: 17 },
  atoms: [
    ...CYHEX_ATOMS,
    { id: 'Os', el: 'Os' }, ...['Oa', 'Ob', 'Oc', 'Od', 'Ow1', 'Ow2'].map((id) => ({ id, el: 'O' })),
    ...['Hw1a', 'Hw1b', 'Hw2a', 'Hw2b'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    ...cyhexBonds(2),
    { a: 'Os', b: 'Oa', o: 2 }, { a: 'Os', b: 'Ob', o: 2 }, { a: 'Os', b: 'Oc', o: 2 }, { a: 'Os', b: 'Od', o: 2 },
    { a: 'C1', b: 'Oa', o: 0 }, { a: 'C2', b: 'Ob', o: 0 },
    { a: 'Ow1', b: 'Hw1a', o: 1 }, { a: 'Ow1', b: 'Hw1b', o: 1 }, { a: 'Ow2', b: 'Hw2a', o: 1 }, { a: 'Ow2', b: 'Hw2b', o: 1 },
    { a: 'Os', b: 'Ow1', o: 0 }, { a: 'Os', b: 'Ow2', o: 0 }, { a: 'Oa', b: 'Hw1a', o: 0 }, { a: 'Ob', b: 'Hw2a', o: 0 },
  ],
  lps: [
    { id: 'oa1', atom: 'Oa', away: 'Os', ang: 60, az: 90, ref: 'Ob' }, { id: 'oa2', atom: 'Oa', away: 'Os', ang: 60, az: 270, ref: 'Ob' },
    { id: 'ob1', atom: 'Ob', away: 'Os', ang: 60, az: 90, ref: 'Oa' }, { id: 'ob2', atom: 'Ob', away: 'Os', ang: 60, az: 270, ref: 'Oa' },
    { id: 'oc1', atom: 'Oc', away: 'Os', ang: 60, az: 90, ref: 'Oa' }, { id: 'oc2', atom: 'Oc', away: 'Os', ang: 60, az: 270, ref: 'Oa' },
    { id: 'od1', atom: 'Od', away: 'Os', ang: 60, az: 90, ref: 'Oa' }, { id: 'od2', atom: 'Od', away: 'Os', ang: 60, az: 270, ref: 'Oa' },
    { id: 'ow1a', atom: 'Ow1', tet: ['Hw1a', 'Hw1b'], k: 0 }, { id: 'ow1b', atom: 'Ow1', tet: ['Hw1a', 'Hw1b'], k: 1 }, { id: 'ow1c', atom: 'Ow1', tet: ['Os', 'Hw1b'], k: 1, on: 0 },
    { id: 'ow2a', atom: 'Ow2', tet: ['Hw2a', 'Hw2b'], k: 0 }, { id: 'ow2b', atom: 'Ow2', tet: ['Hw2a', 'Hw2b'], k: 1 }, { id: 'ow2c', atom: 'Ow2', tet: ['Os', 'Hw2b'], k: 1, on: 0 },
  ],
  orbitals: [
    {
      /* alkene π (HOMO) + in-plane Os d / O p π* combination of the O=Os=O unit (LUMO); qualitative */
      id: 'fmo',
      lobes: [
        ...pz('C1', 1, 0.95, 0.58), ...pz('C2', 1, 0.95, 0.58),
        { at: 'Oa', toward: 'C1', len: 0.75, w: 0.46, ph: 1 }, { at: 'Oa', away: 'C1', len: 0.6, w: 0.4, ph: -1 },
        { at: 'Ob', toward: 'C2', len: 0.75, w: 0.46, ph: 1 }, { at: 'Ob', away: 'C2', len: 0.6, w: 0.4, ph: -1 },
        { at: 'Os', dir: [0, -1, 0], len: 0.75, w: 0.4, ph: -1 }, { at: 'Os', dir: [0, 1, 0], len: 0.75, w: 0.4, ph: -1 },
        { at: 'Os', dir: [-1, 0, 0], len: 0.75, w: 0.4, ph: 1 }, { at: 'Os', dir: [1, 0, 0], len: 0.75, w: 0.4, ph: 1 },
      ],
      nodes: [{ between: ['Os', 'Oa'], f: 0.5, r: 0.45 }, { between: ['Os', 'Ob'], f: 0.5, r: 0.45 }],
    },
    {
      /* water O lone pair into an empty Os d orbital (mixed with Os–Oa σ*) */
      id: 'hyd',
      lobes: [
        { at: 'Ow1', toward: 'Os', len: 0.85, w: 0.5, ph: 1 }, { at: 'Os', toward: 'Ow1', len: 0.8, w: 0.48, ph: 1 },
        { at: 'Os', toward: 'Oa', len: 0.7, w: 0.42, ph: -1 }, { at: 'Oa', toward: 'Os', len: 0.6, w: 0.4, ph: 1 },
      ],
      nodes: [{ between: ['Os', 'Oa'], f: 0.5, r: 0.45 }],
    },
  ],
  arrows: [
    { id: 'c1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C1', 'Oa'] }, side: [-1, 0, 0.6], bend: 0.45 },
    { id: 'c2', from: { bond: ['Os', 'Oa'] }, to: { atom: 'Os' }, side: [-1, 0.5, 0.5], bend: 0.45 },
    { id: 'c3', from: { bond: ['Os', 'Ob'] }, to: { bond: ['Ob', 'C2'] }, side: [1, 0, 0.6], bend: 0.45 },
    { id: 'h1', from: { lp: 'ow1a' }, to: { atom: 'Os' }, side: [0, 1, 0.5] },
    { id: 'h2', from: { bond: ['Os', 'Oa'] }, to: { bond: ['Oa', 'Hw1a'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'h3', from: { bond: ['Ow1', 'Hw1a'] }, to: { atom: 'Ow1' }, side: [0, -1, 0.5], bend: 0.45 },
    { id: 'k1', from: { lp: 'ow2a' }, to: { atom: 'Os' }, side: [0, 1, 0.5] },
    { id: 'k2', from: { bond: ['Os', 'Ob'] }, to: { bond: ['Ob', 'Hw2a'] }, side: [0, 0, 1], bend: 0.45 },
    { id: 'k3', from: { bond: ['Ow2', 'Hw2a'] }, to: { atom: 'Ow2' }, side: [0, -1, 0.5], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '环己烯 + OsO₄（Reactants）', pos: F[0], lpSpec: OXO, notes: osNote('Os(VIII) · d⁰ · 16 e⁻'), ep: 0,
      text: 'OsO₄ 是四面体形的 Os(VIII)（d⁰）氧化物，亲电性强。它从环己烯的一个面接近 C=C。',
    },
    {
      title: '[3+2] 环加成（Cycloaddition）', pos: F[1], lpSpec: OXO, arrows: ['c1', 'c2', 'c3'], orbs: ['fmo'], notes: osNote('Os(VIII) · d⁰ · 16 e⁻'), ep: 0.1,
      text: 'O=Os=O 单元的两个 O 同时从同一面与两个碳成键；Os=O 的 π 电子对流向 Os，Os(VIII) 被还原为 Os(VI)。',
      orb: '烯烃 π（HOMO）与 O=Os=O 面内的 Os d–O p 反键组合（LUMO，定性示意）对称性匹配：两个 O 的 p 瓣同时与两个碳的 p 瓣同相重叠，形成五元环过渡态。',
    },
    {
      title: '过渡态 1（TS1‡，协同 [3+2]）', ts: true, pos: F[2], bonds: { 'C1-C2': 1.5, 'C1-Oa': 0.5, 'C2-Ob': 0.5, 'Os-Oa': 1.5, 'Os-Ob': 1.5 }, lpSpec: OXO, q: { Oa: 'δ−', Ob: 'δ−' }, arrows: ['c1', 'c2', 'c3'], orbs: ['fmo'], notes: osNote('Os(VIII) → Os(VI)'), ep: 0.22,
      text: '两根 C–O 键在同一面同步形成：顺式加成，立体专一（存在争议：也有人提出先 [2+2] 生成锇氧杂环丁烷，见影响因素）。',
    },
    {
      title: '锇酸(VI)酯（Osmate ester）', pos: F[3], bonds: { 'C1-C2': 1, 'C1-Oa': 1, 'C2-Ob': 1, 'Os-Oa': 1, 'Os-Ob': 1 }, lpSpec: { ...OXO, ...EST, ...W1ON }, arrows: ['h1', 'h2', 'h3'], orbs: ['hyd'], notes: osNote('Os(VI) · d² · 14 e⁻'), ep: 0.4,
      text: '五元环锇酸酯中 Os 为 +6 价（d²）。两个 C–O 键在环己烷环的同一侧，构型已经确定。下一步水解 Os–O 键。',
      orb: '水的 O 孤对电子进入 Os(VI) 的空 d 轨道（与 Os–O σ* 混合，定性示意）；Os–O 键随之断裂，H 转移到烷氧基 O 上。',
    },
    {
      title: '过渡态 2（TS2‡，第一次水解）', ts: true, pos: F[4], bonds: { 'Os-Ow1': 0.5, 'Os-Oa': 0.5, 'Ow1-Hw1a': 0.5, 'Oa-Hw1a': 0.5 }, lp: { ow1a: 0.5, ow1c: 0.5 }, lpSpec: { ...OXO, ...EST, ...W1ON }, q: { Ow1: 'δ+', Oa: 'δ−' }, arrows: ['h1', 'h2', 'h3'], orbs: ['hyd'], notes: osNote('Os(VI)'), ep: 0.52,
      text: '水加到 Os 上，同时把质子交给烷氧基 O（水解的具体步骤——加成与质子转移是否分步——待核实）。',
    },
    {
      title: '单水解中间体', pos: F[5], bonds: { 'Os-Ow1': 1, 'Os-Oa': 0, 'Ow1-Hw1a': 0, 'Oa-Hw1a': 1 }, lp: { ow1a: 0, ow1c: 1 }, lpSpec: { ...OXO, ...MONO, ob1: { tet: ['C2', 'Os'], k: 0 }, ob2: { tet: ['C2', 'Os'], k: 1 }, ow2a: { toward: 'Os' } }, arrows: ['k1', 'k2', 'k3'], notes: osNote('Os(VI) · d² · 14 e⁻'), ep: 0.64,
      text: 'C1 上已经是 OH；Os 仍通过 Ob 连在 C2 上。第二分子水用同样的方式断开 Os–Ob 键。',
    },
    {
      title: '过渡态 3（TS3‡，第二次水解）', ts: true, pos: F[6], bonds: { 'Os-Ow2': 0.5, 'Os-Ob': 0.5, 'Ow2-Hw2a': 0.5, 'Ob-Hw2a': 0.5 }, lp: { ow2a: 0.5, ow2c: 0.5 }, lpSpec: { ...OXO, ...MONO, ob1: { tet: ['C2', 'Os'], k: 0 }, ob2: { tet: ['C2', 'Os'], k: 1 }, ow2a: { toward: 'Os' } }, q: { Ow2: 'δ+', Ob: 'δ−' }, arrows: ['k1', 'k2', 'k3'], notes: osNote('Os(VI)'), ep: 0.76,
      text: '第二次水解释放出二醇。',
    },
    {
      title: '顺-1,2-环己二醇 + OsO₂(OH)₂', pos: F[7], bonds: { 'Os-Ow2': 1, 'Os-Ob': 0, 'Ow2-Hw2a': 0, 'Ob-Hw2a': 1 }, lp: { ow2a: 0, ow2c: 1 }, lpSpec: { ...OXO, ...MONO, ...DIOL }, notes: osNote('Os(VI) · d² · 14 e⁻'), ep: 1,
      text: '得到顺-1,2-环己二醇（内消旋）。两个 OH 来自同一个 OsO₄ 分子，所以一定是顺式。OsO₂(OH)₂ 再被 NMO 氧化回 OsO₄（−H₂O，放出 N-甲基吗啉），回到循环起点（见催化循环图），因此 OsO₄ 只需催化量。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.55, type: 'R', label: '烯烃 + OsO₄' },
      { id: 'TS1', x: 0.22, E: 0.82, type: 'TS', label: 'TS1‡（[3+2]，决速）' },
      { id: 'I1', x: 0.4, E: 0.22, type: 'I', label: '锇酸(VI)酯' },
      { id: 'TS2', x: 0.52, E: 0.58, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.64, E: 0.28, type: 'I', label: '单水解中间体' },
      { id: 'TS3', x: 0.76, E: 0.56, type: 'TS', label: 'TS3‡' },
      { id: 'P', x: 1, E: 0.15, type: 'P', label: '二醇 + Os(VI)' },
    ],
  },
  cycle: {
    title: '催化循环（Catalytic cycle）',
    nodes: [
      { id: 'os8', label: 'OsO₄', ox: 'Os(VIII)', e: 16, ep: 0 },
      { id: 'est', label: '锇酸(VI)酯', ox: 'Os(VI)', e: 14, ep: 0.4 },
      { id: 'os6', label: 'OsO₂(OH)₂', ox: 'Os(VI)', e: 14, ep: 0.88 },
    ],
    steps: ['[3+2] 环加成（+ 烯烃）', '水解（+ 2 H₂O，− 二醇）', 'NMO 再氧化（− NMM，− H₂O）'],
  },
  factors: [
    {
      id: 'mech', label: '机理（Mechanism）', def: 0,
      options: [
        { label: '协同 [3+2]（本例）', text: '一步五元环过渡态，两个 C–O 键同时形成。量子化学计算和动力学同位素效应研究目前更支持这一路径。' },
        { label: '[2+2] → 扩环（Sharpless 提出）', dE: { TS1: 0.25 }, text: '存在争议：Sharpless 曾提出烯烃先与 Os=O 发生 [2+2] 生成四元锇氧杂环丁烷，再迁移扩环为五元酯。计算显示这条路径能垒明显更高（示意）。两种机理都给出顺式加成。' },
      ],
    },
    {
      id: 'lig', label: '配体（Ligand）', def: 0,
      options: [
        { label: '无配体（本例）', text: 'OsO₄ 本身即可反应。' },
        { label: '吡啶 / 叔胺', dE: { TS1: -0.15 }, text: '配体加速（ligand acceleration）：胺配位到 Os 上使加成更快（示意）。' },
        { label: '(DHQD)₂PHAL（AD-mix-β）', dE: { TS1: -0.15 }, text: 'Sharpless 不对称双羟基化：手性金鸡纳碱配体使烯烃一个面更易反应。但环己烯的顺式二醇是内消旋化合物，这里没有对映选择性可言；对 1,1-二取代、反式二取代等烯烃才有意义。' },
      ],
    },
    {
      id: 'cox', label: '共氧化剂（Co-oxidant）', def: 0,
      options: [
        { label: 'NMO（Upjohn，本例）', text: 'NMO 把 Os(VI) 氧化回 Os(VIII)，OsO₄ 只需催化量。' },
        { label: 'K₃Fe(CN)₆ / K₂CO₃（两相）', dE: { TS2: 0.1, TS3: 0.1 }, text: 'Sharpless AD 的标准条件。碱性两相体系中锇酸酯水解较慢，常加 MeSO₂NH₂ 加速水解（示意）。' },
        { label: '化学计量 OsO₄', text: '不加共氧化剂时需要等物质的量的 OsO₄（剧毒、昂贵），水解常用 NaHSO₃ 还原处理。' },
        { label: 'NaIO₄（Lemieux–Johnson）', text: '高碘酸钠既再氧化 Os，又把生成的邻二醇切断为两个羰基化合物（本例得到己二醛）。', jump: 'periodate' },
      ],
    },
    {
      id: 'alk', label: '烯烃（Alkene）', def: 0,
      options: [
        { label: '环己烯（本例）', text: '顺式加成，得到顺-1,2-环己二醇（内消旋）。' },
        { label: '反-2-丁烯', text: '顺式加成得到 (2R,3R)/(2S,3S)-2,3-丁二醇的外消旋体。' },
        { label: '缺电子烯烃（如 α,β-不饱和酯）', dE: { TS1: 0.15 }, text: 'OsO₄ 是亲电试剂，缺电子烯烃反应较慢（示意）。' },
      ],
    },
  ],
  caveats: [
    '用 NMO 作共氧化剂；再氧化（Os(VI) → Os(VIII)）只在催化循环图中表示，没有做成三维动画。',
    '价电子数按共价计数法：氧代（=O）为 X₂ 配体、烷氧基/羟基为 X 配体。实际的锇酸(VI)酯在溶液中常配位水、胺或形成二聚体。',
    '水解的分步细节（先加成还是先质子化、是否经过配位水）待核实，这里用两步协同的四中心过渡态示意。',
  ],
};
export default rx;
