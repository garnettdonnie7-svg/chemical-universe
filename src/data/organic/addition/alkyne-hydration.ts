import type { Factor, FactorResult, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
const ang = (deg: number): Vec3 => [Math.cos(deg * D2R), Math.sin(deg * D2R), 0];

/*
 * Propyne in the xy plane: C1 (≡CH, left), C2 (origin), C3 methyl. Hg²⁺ adds from +y, water from −y (anti).
 * a1 = direction of H1 on C1, a3 = direction of C3 from C2 (degrees in the xy plane).
 */
function skel(L: number, a1: number, a3: number): Pos {
  const p: Pos = { C1: [-L, 0, 0], C2: [0, 0, 0] };
  p.H1 = vfrom(p.C1, ang(a1), 1.08);
  const d3 = ang(a3);
  p.C3 = vfrom(p.C2, d3, 1.49);
  tet3(d3, Z, 0).forEach((d, k) => (p['H3' + 'abc'[k]] = vfrom(p.C3, d, 1.09)));
  return p;
}
const PROPYNE_ATOMS = [
  { id: 'C1', el: 'C' }, { id: 'C2', el: 'C' }, { id: 'C3', el: 'C' }, ...['H1', 'H3a', 'H3b', 'H3c'].map((id) => ({ id, el: 'H' })),
];
const propBonds = (o12: number) => [
  { a: 'C1', b: 'C2', o: o12 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C1', b: 'H1', o: 1 }, { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 }, { a: 'C3', b: 'H3c', o: 1 },
];
/** water / hydronium oxygen O with its own hydrogens hA, hB placed tetrahedrally around direction u (from the partner to O) */
const wat = (O: Vec3, u: Vec3, ids: [string, string, string], hint: Vec3 = Z): Pos => {
  const t = tet3(vnorm(u), hint, 0);
  return { [ids[0]]: O, [ids[1]]: vfrom(O, t[0], 0.97), [ids[2]]: vfrom(O, t[1], 0.97) };
};

/* ================= stage 1: Hg²⁺-assisted addition of water and protodemercuration ================= */
const L0 = 1.2;
const HgI: Vec3 = [-1.214, 2.299, 0]; // bridged ion: C1–Hg 2.3, C2–Hg 2.6
const k: Pos[] = [];
const sV = skel(1.33, 240, 60); // vinylmercury / enol skeleton
const C1v = sV.C1;
const HgV = vfrom(C1v, ang(120), 2.05);
const OwV = vfrom([0, 0, 0], ang(-60), 1.45);
const uO = ang(-60);
const tO = tet3(uO, X, 0);
const t0 = tO[0];
const oxon: Pos = { Ow: OwV, Hw1: vfrom(OwV, t0, 0.98), Hw2: vfrom(OwV, tO[1], 0.98) };
const W2 = (O: Vec3): Pos => wat(O, t0, ['Ox', 'Hx1', 'Hx2']);
const park = W2(vfrom(OwV, t0, 4.6));
/* frontside (SE2) protodemercuration: the proton reaches the C1–Hg bond from +z */
const dTS = vnorm([-0.5, 0.866, 1.1]);
const HpTS = vfrom(C1v, dTS, 1.35);
const OxTS = vfrom(HpTS, vnorm(vadd(dTS, [0, 0, 0.6])), 1.25);
const OxNear = vfrom(HpTS, vnorm(vadd(dTS, [0, 0, 0.6])), 2.0);
const waypoint: Vec3 = vadd(vfrom(HpTS, vnorm(vadd(dTS, [0, 0, 0.6])), 4.0), [0.8, 0, 0.6]);
/** hydronium Ox with Hw1 pointing along dirToH; Hx1 / Hx2 take the free tetrahedral slots that best match `ref` (previous frame) */
const h3oAt = (O: Vec3, dirToH: Vec3, ref?: Pos): Pos => {
  const t = tet3(vmul(dirToH, -1), Z, 0);
  let pair: [Vec3, Vec3] = [t[0], t[1]];
  if (ref) {
    const r1 = vnorm(vsub(ref.Hx1, ref.Ox));
    const r2 = vnorm(vsub(ref.Hx2, ref.Ox));
    let best = -9;
    for (let i = 0; i < 3; i++)
      for (let j = 0; j < 3; j++) {
        if (i === j) continue;
        const s = vdot(t[i], r1) + vdot(t[j], r2);
        if (s > best) {
          best = s;
          pair = [t[i], t[j]];
        }
      }
  }
  return { Ox: O, Hw1: vfrom(O, dirToH, 0.98), Hx1: vfrom(O, pair[0], 0.98), Hx2: vfrom(O, pair[1], 0.98) };
};
k.push({ ...skel(L0, 180, 0), Hg: [-0.6, 3.3, 0], ...wat([0.2, -3.0, 0], [0.2, -1, 0], ['Ow', 'Hw1', 'Hw2'], X), ...park });
k.push({ ...skel(1.24, 190, -10), Hg: [-0.8, 2.75, 0], ...wat([0.2, -3.0, 0], [0.2, -1, 0], ['Ow', 'Hw1', 'Hw2'], X), ...park });
k.push({ ...skel(1.27, 200, -20), Hg: HgI, ...wat(vfrom([0, 0, 0], ang(-100), 3.0), ang(-100), ['Ow', 'Hw1', 'Hw2'], X), ...park });
k.push({ ...skel(1.3, 220, 25), Hg: [-1.9, 2.05, 0], ...wat(vfrom([0, 0, 0], ang(-65), 2.0), ang(-65), ['Ow', 'Hw1', 'Hw2'], X), ...park });
k.push({ ...sV, Hg: HgV, ...oxon, ...W2(vfrom(OwV, t0, 2.72)) });
k.push({ ...sV, Hg: HgV, ...oxon, ...W2(vfrom(OwV, t0, 2.45)), Hw1: vfrom(OwV, t0, 1.25) });
const OxI3 = vfrom(OwV, t0, 3.9);
const g6 = h3oAt(OxI3, vmul(t0, -1), k[5]);
k.push({ ...sV, Hg: HgV, ...oxon, ...g6 });
// on its way round to the C1–Hg bond the hydronium turns halfway towards its target
/* two waypoints so that the hydronium turns gradually (about 75° per leg) while going round */
const wpA: Vec3 = [1.8, -0.3, 4.0];
const dFin = vnorm(vsub(HpTS, OxNear));
const gA = h3oAt(wpA, vnorm(vadd(vmul(t0, -1), dFin)), { Ox: wpA, Hx1: vadd(g6.Hx1, vsub(wpA, OxI3)), Hx2: vadd(g6.Hx2, vsub(wpA, OxI3)) });
k.push({ ...sV, Hg: HgV, ...oxon, ...gA });
const g7 = h3oAt(waypoint, dFin, { Ox: waypoint, Hx1: vadd(gA.Hx1, vsub(waypoint, wpA)), Hx2: vadd(gA.Hx2, vsub(waypoint, wpA)) });
k.push({ ...sV, Hg: HgV, ...oxon, ...g7 });
const g8 = h3oAt(OxNear, vnorm(vsub(HpTS, OxNear)), g7);
k.push({ ...sV, Hg: HgV, ...oxon, ...g8 });
const g9 = h3oAt(OxTS, vnorm(vsub(HpTS, OxTS)), g8);
k.push({ ...sV, Hg: vfrom(C1v, ang(120), 2.45), ...oxon, Ox: OxTS, Hx1: g9.Hx1, Hx2: g9.Hx2, Hw1: HpTS });
const g10 = h3oAt(vfrom(HpTS, vnorm(vadd(dTS, [0, 0, 0.6])), 2.6), vnorm(vsub(HpTS, OxTS)), g9);
k.push({ ...sV, Hg: vadd(vfrom(C1v, ang(120), 4.2), [0, 0.5, -0.6]), ...oxon, Ox: g10.Ox, Hx1: g10.Hx1, Hx2: g10.Hx2, Hw1: vfrom(C1v, ang(120), 1.08) });
const OW_B = { owB: { opp: ['Hw1', 'Hw2', 'C2'] } };
const ENOL_O = { owB: { tet: ['C2', 'Hw2'] as [string, string], k: 0 as const }, owH: { tet: ['C2', 'Hw2'] as [string, string], k: 1 as const } };

const MERC: Partial<ReactionBody> = {
  netCharge: 2,
  equation: 'CH₃C≡CH + H₂O —Hg²⁺→ CH₂=C(OH)CH₃（烯醇）',
  view: { target: [-0.4, 0.2, 0.8], dir: [0.25, 0.3, 1], dist: 17 },
  atoms: [...PROPYNE_ATOMS, { id: 'Hg', el: 'Hg' }, { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' }, { id: 'Ox', el: 'O' }, { id: 'Hx1', el: 'H' }, { id: 'Hx2', el: 'H' }],
  bonds: [
    ...propBonds(3), { a: 'C1', b: 'Hg', o: 0 }, { a: 'C2', b: 'Hg', o: 0 },
    { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'C2', b: 'Ow', o: 0 },
    { a: 'Ox', b: 'Hx1', o: 1 }, { a: 'Ox', b: 'Hx2', o: 1 }, { a: 'Ox', b: 'Hw1', o: 0 }, { a: 'C1', b: 'Hw1', o: 0 },
  ],
  centers: { merc: ['C1', 'C2', 'Hg'] },
  lps: [
    { id: 'owA', atom: 'Ow', toward: 'C2' }, { id: 'owB', atom: 'Ow', opp: ['Hw1', 'Hw2', 'C2'] }, { id: 'owH', atom: 'Ow', toward: 'Hw1', on: 0 },
    { id: 'oxA', atom: 'Ox', toward: 'Hw1' }, { id: 'oxB', atom: 'Ox', opp: ['Hx1', 'Hx2', 'Hw1'] },
  ],
  orbitals: [
    {
      id: 'piHg',
      lobes: [
        { at: 'C1', dir: [0, 1, 0], len: 0.9, w: 0.58, ph: 1 }, { at: 'C1', dir: [0, -1, 0], len: 0.9, w: 0.58, ph: -1 },
        { at: 'C2', dir: [0, 1, 0], len: 0.9, w: 0.58, ph: 1 }, { at: 'C2', dir: [0, -1, 0], len: 0.9, w: 0.58, ph: -1 },
        { at: 'Hg', dir: [0, -1, 0], len: 1.0, w: 0.75, ph: 1 },
      ],
    },
    {
      id: 'open',
      lobes: [{ at: 'C2', away: 'Hg', len: 1.15, w: 0.68, ph: 1 }, { at: 'C1', away: 'Hg', len: 0.7, w: 0.45, ph: 1 }, { at: 'Hg', toward: 'C2', len: 0.8, w: 0.55, ph: -1 }, { at: 'Ow', toward: 'C2', len: 0.95, w: 0.56, ph: 1 }],
    },
    { id: 'se2', lobes: [{ between: ['C1', 'Hg'], w: 0.55, ph: 1 }, { at: 'Hw1', toward: 'C1', len: 0.7, w: 0.45, ph: 1 }, { at: 'Ox', toward: 'Hw1', len: 0.6, w: 0.42, ph: -1 }] },
  ],
  arrows: [
    { id: 'm1', from: { bond: ['C1', 'C2'] }, to: { atom: 'Hg' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'w1', from: { lp: 'owA' }, to: { atom: 'C2' }, side: [1, 0, 0] },
    { id: 'w2', from: { bond: ['C2', 'Hg'] }, to: { bond: ['C1', 'Hg'] }, side: [1, 0, 0], bend: 0.5 },
    { id: 'd1', from: { lp: 'oxA' }, to: { atom: 'Hw1' }, side: [0, -1, 0] },
    { id: 'd2', from: { bond: ['Ow', 'Hw1'] }, to: { atom: 'Ow' }, side: [0, -1, 0], bend: 0.4 },
    { id: 's1', from: { bond: ['C1', 'Hg'] }, to: { bond: ['C1', 'Hw1'] }, side: [0, 0, 1], bend: 0.5 },
    { id: 's2', from: { bond: ['Ox', 'Hw1'] }, to: { atom: 'Ox' }, side: [0, 0, 1], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: k[0], q: { Hg: '2+' }, arrows: ['m1'], orbs: ['piHg'], ep: 0,
      text: '稀硫酸中的 Hg²⁺（来自 HgSO₄，图中省去配体和硫酸根）是软的 Lewis 酸，与炔烃的 π 键作用。没有 Hg²⁺ 时，炔烃的酸催化水合很慢（要经不稳定的乙烯基正离子）。',
      orb: '一个 π 键（HOMO）与 Hg²⁺ 的空 6s 轨道同相重叠。',
    },
    {
      title: '过渡态 1（TS1‡）', ts: true, pos: k[1], bonds: { 'C1-C2': 2.5, 'C1-Hg': 0.25, 'C2-Hg': 0.25 }, q: { Hg: 'δ+', C2: 'δ+' }, arrows: ['m1'], orbs: ['piHg'], ep: 0.1,
      text: 'π 电子流向 Hg。',
    },
    {
      title: '桥连的汞鎓离子（Bridged vinyl mercurinium）', pos: k[2], bonds: { 'C1-C2': 2, 'C1-Hg': 0.5, 'C2-Hg': 0.5 }, q: { '@merc': '2+', C2: 'δ+' }, orbs: ['open'], arrows: ['w1', 'w2'], ep: 0.2,
      text: 'Hg 与两个碳桥连（三中心两电子），正电荷较多地分布在取代较多的 C2 上（存在争议：这一中间体是桥连的汞鎓离子还是开放的乙烯基正离子–汞络合物，看法不一）。剩下的 π 键（沿 z）不参与。',
      orb: '开环轨道在 C2 上系数较大；水从 Hg 的对面进攻 C2。',
    },
    {
      title: '过渡态 2（TS2‡，水进攻 C2）', ts: true, pos: k[3], bonds: { 'C1-Hg': 0.75, 'C2-Hg': 0.25, 'C2-Ow': 0.5 }, lp: { owA: 0.5 }, lpSpec: OW_B, q: { C2: 'δ+', Ow: 'δ+', Hg: 'δ+' }, orbs: ['open'], arrows: ['w1', 'w2'], ep: 0.32,
      text: '水按 Markovnikov 方向进攻 C2，与 Hg 反式；甲基被推向 Hg 一侧。',
      orb: '水的孤对电子（HOMO）与开环轨道在 C2 背面的大叶同相重叠。',
    },
    {
      title: '烯基汞氧鎓离子（Vinylmercury oxonium）', pos: k[4], bonds: { 'C1-Hg': 1, 'C2-Hg': 0, 'C2-Ow': 1 }, lp: { owA: 0 }, lpSpec: OW_B, q: { Hg: '+', Ow: '+' }, arrows: ['d1', 'd2'], ep: 0.44,
      text: 'C1 上连着 HgX⁺（σ 键），C2 上连着 OH₂⁺，两者反式。另一分子水夺取 O 上的质子。',
    },
    {
      title: '过渡态 3（TS3‡，质子转移）', ts: true, pos: k[5], bonds: { 'Ow-Hw1': 0.5, 'Ox-Hw1': 0.5 }, lp: { oxA: 0.5, owH: 0.5 }, lpSpec: OW_B, q: { Hg: '+', Ow: 'δ+', Ox: 'δ+' }, arrows: ['d1', 'd2'], ep: 0.52,
      text: '质子转移给水。',
    },
    {
      title: '汞代烯醇 + H₃O⁺（Mercurio-enol）', pos: k[6], bonds: { 'Ow-Hw1': 0, 'Ox-Hw1': 1 }, lp: { oxA: 0, owH: 1 }, lpSpec: ENOL_O, q: { Hg: '+', Ox: '+' }, ep: 0.6,
      text: '得到汞代烯醇和 H₃O⁺。接下来 H⁺ 取代 C1 上的汞（质子解汞）。',
    },
    {
      title: 'H₃O⁺ 移向 C1–Hg 键', pos: k[7], lpSpec: ENOL_O, q: { Hg: '+', Ox: '+' }, ep: 0.63,
      text: '溶液中质子经水分子接力传递；图中用同一个 H₃O⁺ 绕到 C1–Hg 键的前方来表示。',
    },
    {
      title: 'H₃O⁺ 到达 C1 前方', pos: k[8], lpSpec: ENOL_O, q: { Hg: '+', Ox: '+' }, ep: 0.66,
      text: 'H₃O⁺ 从分子平面的前方（π 键一侧）接近 C1。',
    },
    {
      title: 'H₃O⁺ 接近 C1–Hg 键', pos: k[9], lpSpec: ENOL_O, q: { Hg: '+', Ox: '+' }, arrows: ['s1', 's2'], orbs: ['se2'], ep: 0.7,
      text: 'H⁺ 从前方进攻富电子的 C1–Hg σ 键（SE2 型取代）。',
      orb: 'C–Hg σ 键（HOMO，C–Hg 键很弱、偏向碳）与 O–H σ* 的 H 端同相重叠。',
    },
    {
      title: '过渡态 4（TS4‡，质子解汞）', ts: true, pos: k[10], bonds: { 'C1-Hg': 0.5, 'C1-Hw1': 0.5, 'Ox-Hw1': 0.5 }, lp: { oxA: 0.5 }, lpSpec: ENOL_O, q: { Hg: 'δ+', Ox: 'δ+' }, arrows: ['s1', 's2'], orbs: ['se2'], ep: 0.8,
      text: 'C1–H 键形成、C1–Hg 键断裂，H 占据 Hg 原来的位置（构型保持）。',
    },
    {
      title: '烯醇 + Hg²⁺（Enol）', pos: k[11], bonds: { 'C1-Hg': 0, 'C1-Hw1': 1, 'Ox-Hw1': 0 }, lp: { oxA: 1 }, lpSpec: { ...ENOL_O, oxA: { opp: ['Hx1', 'Hx2', 'C1'] } }, q: { Hg: '2+' }, ep: 1,
      text: '得到丙-1-烯-2-醇（烯醇），Hg²⁺ 和 H⁺ 都再生：两者只起催化作用。烯醇不稳定，很快互变为丙酮（切换“阶段”查看）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.1, E: 0.66, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.2, E: 0.56, type: 'I', label: '汞鎓离子' },
      { id: 'TS2', x: 0.32, E: 0.8, type: 'TS', label: 'TS2‡（决速）' },
      { id: 'I2', x: 0.44, E: 0.4, type: 'I', label: '氧鎓离子' },
      { id: 'TS3', x: 0.52, E: 0.47, type: 'TS', label: 'TS3‡' },
      { id: 'I3', x: 0.6, E: 0.34, type: 'I', label: '汞代烯醇' },
      { id: 'TS4', x: 0.8, E: 0.6, type: 'TS', label: 'TS4‡' },
      { id: 'P', x: 1, E: 0.42, type: 'P', label: '烯醇' },
    ],
  },
  caveats: [
    '汞催化水合各步的相对快慢、哪一步决速，教材多不讨论（待核实）；能量图仅示意。',
    '质子解汞画成一步的 SE2（H⁺ 直接进攻 C–Hg 键，构型保持）；也有教材写成先质子化 C1 生成碳正离子、再失去 Hg²⁺ 的两步过程（待核实）。',
    'Hg²⁺ 实际带有水或硫酸根配体；图中只画 Hg。',
  ],
};

/* ================= stage 2: acid-catalysed enol → ketone tautomerization ================= */
/* enol / ketone skeleton: C1 sp2 (m = 0) → CH3 (m = 1, new H from +z) */
const tdz = (s: Vec3, m: number) => vnorm(vlerp(s, vsub(vmul(s, 0.943), vmul(Z, 1 / 3)), m));
function keto(m1: number, dCO: number): Pos {
  const p: Pos = { C1: [-1.34 - 0.16 * m1, 0, 0], C2: [0, 0, 0] };
  const d3 = ang(60);
  p.C3 = vfrom(p.C2, d3, 1.5);
  tet3(d3, Z, 0).forEach((d, k2) => (p['H3' + 'abc'[k2]] = vfrom(p.C3, d, 1.09)));
  p.H1 = vfrom(p.C1, tdz(ang(240), m1), 1.08);
  p.Hw1 = vfrom(p.C1, tdz(ang(120), m1), 1.08);
  p.Ow = vfrom(p.C2, ang(-60), dCO);
  return p;
}
const dOH = ang(11);
const T: Pos[] = [];
const HyDir: Vec3 = [0, 0, 1];
const hydro = (O: Vec3, dirToH: Vec3): Pos => {
  const t = tet3(vmul(dirToH, -1), Y, 0);
  return { Ox: O, Hy: vfrom(O, dirToH, 0.98), Hx1: vfrom(O, t[0], 0.98), Hx2: vfrom(O, t[1], 0.98) };
};
const waterAt = (O: Vec3, dirToT: Vec3): Pos => {
  const t = tet3(vmul(dirToT, -1), Y, 0);
  return { Ox: O, Hx1: vfrom(O, t[0], 0.97), Hx2: vfrom(O, t[1], 0.97) };
};
const kE = keto(0, 1.36);
const kI = keto(1, 1.29);
const kP = keto(1, 1.22);
const HyOn = vfrom(kI.C1, tdz([0, 0, 1], 0), 1.09);
const OHp = (p: Pos, d: number) => vfrom(p.Ow, dOH, d);
T.push({ ...kE, Hw2: OHp(kE, 0.97), ...hydro(vfrom(kE.C1, HyDir, 3.3), [0, 0, -1]) });
T.push({ ...keto(0.45, 1.33), Hw2: OHp(kE, 0.97), ...hydro(vfrom(kE.C1, HyDir, 2.65), [0, 0, -1]), Hy: vfrom(keto(0.45, 1.33).C1, HyDir, 1.4) });
T.push({ ...kI, Hw2: OHp(kI, 0.98), Hy: HyOn, ...waterAt(vfrom(kI.C1, HyDir, 3.3), [0, 0, -1]) });
const OxW: Pos = waterAt([1.6, 0.4, 3.0], vnorm(vsub(OHp(kI, 2.72), [1.6, 0.4, 3.0])));
T.push({ ...kI, Hw2: OHp(kI, 0.98), Hy: HyOn, ...OxW });
T.push({ ...kI, Hw2: OHp(kI, 0.98), Hy: HyOn, ...waterAt(OHp(kI, 2.72), vmul(dOH, -1)) });
T.push({ ...keto(1, 1.25), Hw2: OHp(kI, 1.25), Hy: HyOn, ...waterAt(OHp(kI, 2.45), vmul(dOH, -1)) });
T.push({ ...kP, Hw2: OHp(kP, 2.93), Hy: HyOn, ...waterAt(OHp(kP, 3.9), vmul(dOH, -1)) });
/* when Hw2 has joined Ox, redraw the hydronium hydrogens tetrahedrally around it */
{
  const O = T[6].Ox;
  const t = tet3(dOH, Y, 0);
  T[6].Hx1 = vfrom(O, t[0], 0.98);
  T[6].Hx2 = vfrom(O, t[1], 0.98);
}

const TAUT: Partial<ReactionBody> = {
  netCharge: 1,
  equation: 'CH₂=C(OH)CH₃ —H₃O⁺→ CH₃COCH₃（烯醇–酮互变）',
  view: { target: [0, 0, 0.8], dir: [0.45, 0.35, 1], dist: 15 },
  atoms: [...PROPYNE_ATOMS, { id: 'Hw1', el: 'H' }, { id: 'Ow', el: 'O' }, { id: 'Hw2', el: 'H' }, { id: 'Ox', el: 'O' }, { id: 'Hy', el: 'H' }, { id: 'Hx1', el: 'H' }, { id: 'Hx2', el: 'H' }],
  bonds: [
    ...propBonds(2), { a: 'C1', b: 'Hw1', o: 1 }, { a: 'C2', b: 'Ow', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 },
    { a: 'Ox', b: 'Hy', o: 1 }, { a: 'Ox', b: 'Hx1', o: 1 }, { a: 'Ox', b: 'Hx2', o: 1 }, { a: 'C1', b: 'Hy', o: 0 }, { a: 'Ox', b: 'Hw2', o: 0 },
  ],
  centers: {},
  lps: [
    { id: 'owB', atom: 'Ow', tet: ['C2', 'Hw2'], k: 0 }, { id: 'owH', atom: 'Ow', tet: ['C2', 'Hw2'], k: 1 },
    { id: 'oxA', atom: 'Ox', opp: ['Hy', 'Hx1', 'Hx2'] }, { id: 'oxB', atom: 'Ox', toward: 'Hy', on: 0 },
  ],
  orbitals: [
    {
      id: 'enolHomo',
      lobes: [
        { at: 'C1', dir: [0, 0, 1], len: 1.1, w: 0.66, ph: 1 }, { at: 'C1', dir: [0, 0, -1], len: 1.1, w: 0.66, ph: -1 },
        { at: 'C2', dir: [0, 0, 1], len: 0.55, w: 0.4, ph: 1 }, { at: 'C2', dir: [0, 0, -1], len: 0.55, w: 0.4, ph: -1 },
        { at: 'Ow', dir: [0, 0, 1], len: 0.8, w: 0.5, ph: -1 }, { at: 'Ow', dir: [0, 0, -1], len: 0.8, w: 0.5, ph: 1 },
      ],
      nodes: [{ between: ['C2', 'Ow'], f: 0.4, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 't1', from: { bond: ['C1', 'C2'] }, to: { atom: 'Hy' }, side: [-1, 0, 0], bend: 0.5 },
    { id: 't2', from: { bond: ['Ox', 'Hy'] }, to: { atom: 'Ox' }, side: [-1, 0, 0], bend: 0.4 },
    { id: 't3', from: { lp: 'oxB' }, to: { atom: 'Hw2' }, side: [0, 1, 0] },
    { id: 't4', from: { bond: ['Ow', 'Hw2'] }, to: { atom: 'Ow' }, side: [0, 1, 0], bend: 0.5 },
    { id: 't0', from: { lp: 'owH' }, to: { bond: ['C2', 'Ow'] }, side: [0, -1, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '烯醇 + H₃O⁺（Enol）', pos: T[0], q: { Ox: '+' }, arrows: ['t1', 't2', 't0'], orbs: ['enolHomo'], ep: 0,
      text: '烯醇的 C=C 因 OH 的孤对电子共轭而富电子（类似烯醇醚），末端 C1 是亲核位点，被 H₃O⁺ 质子化。',
      orb: '烯醇的 HOMO 由 O 的孤对电子与 C=C π 组合而成，在 C1 上系数最大；H⁺ 加到 C1。',
    },
    {
      title: '过渡态 1（TS1‡，C-质子化，决速步）', ts: true, pos: T[1], bonds: { 'C1-C2': 1.5, 'C1-Hy': 0.5, 'Ox-Hy': 0.5, 'C2-Ow': 1.5 }, lp: { oxB: 0.5, owH: 0.5 }, q: { Ox: 'δ+', Ow: 'δ+' }, arrows: ['t1', 't2', 't0'], orbs: ['enolHomo'], ep: 0.25,
      text: '质子加到 C1，正电荷由 O 的孤对电子分担。',
    },
    {
      title: '质子化的酮（Oxocarbenium）', pos: T[2], bonds: { 'C1-C2': 1, 'C1-Hy': 1, 'Ox-Hy': 0, 'C2-Ow': 2 }, lp: { oxB: 1, owH: 0 }, lpSpec: { oxA: { tet: ['Hx1', 'Hx2'], k: 0 }, oxB: { tet: ['Hx1', 'Hx2'], k: 1 } }, q: { Ow: '+' }, ep: 0.45,
      text: '得到质子化的丙酮（C=O⁺–H ↔ ⁺C–OH）。',
    },
    {
      title: '水移向 O–H', pos: T[3], lpSpec: { oxB: { toward: 'Hw2' }, oxA: { opp: ['Hx1', 'Hx2', 'Hw2'] } }, q: { Ow: '+' }, ep: 0.55,
      text: '溶液中由另一分子水夺取 O–H 质子；图中用同一分子水绕过去表示。',
    },
    {
      title: '水接近 O–H', pos: T[4], lpSpec: { oxB: { toward: 'Hw2' }, oxA: { opp: ['Hx1', 'Hx2', 'Hw2'] } }, q: { Ow: '+' }, arrows: ['t3', 't4'], ep: 0.62,
      text: '水夺取 O 上的质子，O–H 键的电子对回到 C=O。',
    },
    {
      title: '过渡态 2（TS2‡，去质子）', ts: true, pos: T[5], bonds: { 'Ow-Hw2': 0.5, 'Ox-Hw2': 0.5 }, lp: { oxB: 0.5 }, lpSpec: { oxB: { toward: 'Hw2' }, oxA: { opp: ['Hx1', 'Hx2', 'Hw2'] } }, q: { Ow: 'δ+', Ox: 'δ+' }, arrows: ['t3', 't4'], ep: 0.75,
      text: '质子转移给水。',
    },
    {
      title: '丙酮 + H₃O⁺（Ketone）', pos: T[6], bonds: { 'Ow-Hw2': 0, 'Ox-Hw2': 1 }, lp: { oxB: 0, owH: 1 }, lpSpec: { oxA: { opp: ['Hx1', 'Hx2', 'Hw2'] }, owB: { away: 'C2', ang: 60, az: 0, ref: 'C3' }, owH: { away: 'C2', ang: 60, az: 180, ref: 'C3' } }, q: { Ox: '+' }, ep: 1,
      text: '得到丙酮，H₃O⁺ 再生。酮式比烯醇式稳定得多（C=O 键比 C=C 键强），所以平衡几乎完全偏向酮。末端炔总是得到甲基酮。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '烯醇' },
      { id: 'TS1', x: 0.25, E: 0.75, type: 'TS', label: 'TS1‡（决速）' },
      { id: 'I1', x: 0.45, E: 0.55, type: 'I', label: '质子化酮' },
      { id: 'TS2', x: 0.75, E: 0.6, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '丙酮' },
    ],
  },
  caveats: ['烯醇–酮互变也可被碱催化（经烯醇负离子）；这里是酸性条件，走酸催化途径。'],
};

const factors: Factor[] = [
  {
    id: 'stage', label: '阶段（Stage）', def: 0,
    options: [
      { label: '汞催化加水（得烯醇）', variant: 'merc', text: '第一阶段：Hg²⁺ 活化炔烃，水按 Markovnikov 方向反式加成，质子解汞得到烯醇。' },
      { label: '烯醇–酮互变', variant: 'taut', text: '第二阶段：烯醇在酸中 C-质子化、O-去质子化，变为丙酮。' },
    ],
  },
  {
    id: 'cat', label: 'Hg²⁺（Catalyst）', def: 0,
    options: [
      { label: '有 HgSO₄（本例）', text: 'Hg²⁺ 使第一步不必生成游离的乙烯基正离子，反应在温和条件下进行。' },
      { label: '只用 H₂SO₄', dE: { TS1: 0.2, I1: 0.18, TS2: 0.15 }, text: '只能经乙烯基正离子，反应慢得多（示意）；产物仍是 Markovnikov 方向的甲基酮。' },
    ],
  },
  {
    id: 'sub', label: '底物（Substrate）', def: 0,
    options: [
      { label: '丙炔（本例）', text: '末端炔：O 加到内部碳，得到甲基酮。' },
      { label: '2-戊炔（不对称内炔）', text: '两个炔碳取代程度相近，得到 2-戊酮与 3-戊酮的混合物。' },
      { label: '要得到醛', text: '末端炔经硼氢化–氧化，OH 加到末端碳，互变后得到醛（反 Markovnikov）。', jump: 'alkyne-hydroboration' },
    ],
  },
];
function evalFactors(sel: Record<string, number>): FactorResult {
  const taut = (sel.stage ?? 0) === 1;
  const dE: Record<string, number> = {};
  const lines: { f: string; t: string }[] = [];
  const jumps: string[] = [];
  factors.forEach((F) => {
    const o = F.options[sel[F.id] ?? F.def ?? 0];
    if (!taut) for (const kk in o.dE ?? {}) dE[kk] = (dE[kk] ?? 0) + o.dE![kk];
    if (o.text) lines.push({ f: F.label.replace(/（.*$/, ''), t: o.text });
    if (o.jump) jumps.push(o.jump);
  });
  return { dE, lines, jumps };
}

const rx: Reaction = {
  id: 'alkyne-hydration',
  module: 'addition',
  ...(MERC as ReactionBody),
  factors,
  evalFactors,
  variantFactor: 'stage',
  variants: { merc: MERC, taut: TAUT },
};
export default rx;
