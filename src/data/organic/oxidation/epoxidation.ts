import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { bent, fill2, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { pz } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
const CC_DIR: Vec3 = [0, 0.35, 0.94];
const OD_ANG = 124;
/*
 * trans-2-Butene in the xz plane (C=C along x, π along y). Peracetic acid (stands in for mCPBA) above it in the
 * "butterfly" (spiro) arrangement: its O–O bond vertical over the C=C midpoint, its plane (yz) perpendicular to both
 * the alkene plane and the C=C axis. The terminal O (Oa) is delivered to one face → trans-2,3-dimethyloxirane.
 */
const lastM: Record<string, Vec3[]> = {};
function methyl(key: string, C: Vec3, d: Vec3, p: string): Pos {
  let best = tet3(d, Y, 0);
  const prev = lastM[key];
  if (prev) {
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const t = tet3(d, Y, r);
      const sc = t.reduce((s, x, i) => s + vdot(x, prev[i]), 0);
      if (sc > bs) [bs, best] = [sc, t];
    }
  }
  lastM[key] = best;
  return { [p]: C, [p + 'a']: vfrom(C, best[0], 1.09), [p + 'b']: vfrom(C, best[1], 1.09), [p + 'c']: vfrom(C, best[2], 1.09) };
}
/* alkene / epoxide carbons: s = 0 planar sp2, 1 sp3 (substituents bent down, away from O) */
const C1: Vec3 = [0.67, 0, 0];
const C2: Vec3 = [-0.67, 0, 0];
const sp2Me1 = vnorm([0.5, 0, 0.866]);
const sp2H1 = vnorm([0.5, 0, -0.866]);
const sp2Me2 = vnorm([-0.5, 0, -0.866]); /* trans */
const sp2H2 = vnorm([-0.5, 0, 0.866]);
const OaP: Vec3 = [0, 1.23, 0];
const P1 = fill2(vadd(C1, [0.04, 0, 0]), C2, OaP);
const P2 = fill2(vadd(C2, [-0.04, 0, 0]), C1, OaP);
const pick = (pair: Vec3[], ref: Vec3) => (vdot(pair[0], ref) >= vdot(pair[1], ref) ? [pair[0], pair[1]] : [pair[1], pair[0]]);
const [me1P, h1P] = pick(P1, sp2Me1);
const [me2P, h2P] = pick(P2, sp2Me2);
function alkene(s: number, dC: number): Pos {
  const c1 = vfrom([0, 0, 0], X, dC / 2);
  const c2 = vfrom([0, 0, 0], X, -dC / 2);
  const d = (a: Vec3, b: Vec3) => vnorm(vlerp(a, b, s));
  const m1 = d(sp2Me1, me1P);
  const m2 = d(sp2Me2, me2P);
  return {
    C1: c1, C2: c2, H1: vfrom(c1, d(sp2H1, h1P), 1.08 + 0.01 * s), H2: vfrom(c2, d(sp2H2, h2P), 1.08 + 0.01 * s),
    ...methyl('1', vfrom(c1, m1, 1.5), m1, 'M1'), ...methyl('2', vfrom(c2, m2, 1.5), m2, 'M2'),
  };
}
/* peracid in the yz plane: Oa at height h; Ob above; acetyl toward +z; Od bent back toward Oa (intramolecular H-bond) */
function peracid(h: number, dOO: number, hOn: 'Oa' | 'mid' | 'Od', lift = 0): Pos {
  const Oa: Vec3 = [0, h, 0];
  const Ob = vfrom(Oa, Y, dOO);
  const Cc = vfrom(Ob, vnorm(CC_DIR), 1.34);
  const Od = vfrom(Cc, bent(vnorm(vsub(Ob, Cc)), [0, -1, 0], OD_ANG), 1.22);
  const dq = vnorm(vmul(vadd(vnorm(vsub(Ob, Cc)), vnorm(vsub(Od, Cc))), -1));
  const Cq = vfrom(Cc, dq, 1.5);
  const t = tet3(dq, X, 0);
  const p: Pos = { Oa, Ob, Cc, Od, Cq, Hq1: vfrom(Cq, t[0], 1.09), Hq2: vfrom(Cq, t[1], 1.09), Hq3: vfrom(Cq, t[2], 1.09) };
  const toOd = vnorm(vsub(Od, Oa));
  p.Hp = hOn === 'Oa' ? vfrom(Oa, bent(vnorm(vsub(Ob, Oa)), toOd, 100), 0.98) : hOn === 'mid' ? vlerp(Oa, Od, 0.5) : vfrom(Od, bent(vnorm(vsub(Cc, Od)), vsub(Ob, Cc), 107), 0.98);
  if (lift) for (const k of ['Ob', 'Cc', 'Od', 'Cq', 'Hq1', 'Hq2', 'Hq3', 'Hp']) p[k] = vadd(p[k], [0, lift, lift * 0.4]);
  return p;
}
const F: Pos[] = [
  { ...alkene(0, 1.34), ...peracid(3.2, 1.47, 'Oa') },
  { ...alkene(0, 1.34), ...peracid(2.6, 1.47, 'Oa') },
  { ...alkene(0.45, 1.41), ...peracid(1.95, 1.75, 'mid') },
  { ...alkene(1, 1.47), ...peracid(1.23, 1.47, 'Od', 1.6), Oa: OaP },
];

const rx: Reaction = {
  id: 'epoxidation',
  module: 'oxidation',
  netCharge: 0,
  equation: '反-2-丁烯 + RCO₃H → 反-2,3-二甲基环氧乙烷（外消旋）+ RCO₂H（图中用过乙酸代替 mCPBA）',
  view: { target: [0, 1.4, 0.4], dir: [0.55, 0.3, 0.8], dist: 15 },
  atoms: [
    { id: 'C1', el: 'C' }, { id: 'C2', el: 'C' }, { id: 'H1', el: 'H' }, { id: 'H2', el: 'H' },
    ...['M1', 'M2'].flatMap((m) => [{ id: m, el: 'C' }, ...['a', 'b', 'c'].map((s) => ({ id: m + s, el: 'H' }))]),
    { id: 'Oa', el: 'O' }, { id: 'Ob', el: 'O' }, { id: 'Cc', el: 'C' }, { id: 'Od', el: 'O' }, { id: 'Cq', el: 'C' }, ...['Hq1', 'Hq2', 'Hq3', 'Hp'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    { a: 'C1', b: 'C2', o: 2 }, { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
    ...['1', '2'].flatMap((k) => [{ a: 'C' + k, b: 'M' + k, o: 1 }, ...['a', 'b', 'c'].map((s) => ({ a: 'M' + k, b: 'M' + k + s, o: 1 }))]),
    { a: 'Oa', b: 'Ob', o: 1 }, { a: 'Ob', b: 'Cc', o: 1 }, { a: 'Cc', b: 'Od', o: 2 }, { a: 'Cc', b: 'Cq', o: 1 }, { a: 'Oa', b: 'Hp', o: 1 }, { a: 'Od', b: 'Hp', o: 0 },
    { a: 'Cq', b: 'Hq1', o: 1 }, { a: 'Cq', b: 'Hq2', o: 1 }, { a: 'Cq', b: 'Hq3', o: 1 },
    { a: 'C1', b: 'Oa', o: 0 }, { a: 'C2', b: 'Oa', o: 0 },
  ],
  lps: [
    { id: 'oa1', atom: 'Oa', dir: [0, 0, -1] }, { id: 'oa2', atom: 'Oa', dir: [0, 0.3, -1] },
    { id: 'ob1', atom: 'Ob', tet: ['Oa', 'Cc'], k: 0 }, { id: 'ob2', atom: 'Ob', tet: ['Oa', 'Cc'], k: 1 },
    { id: 'od1', atom: 'Od', away: 'Cc', ang: 60, az: 90, ref: 'Ob' }, { id: 'od2', atom: 'Od', away: 'Cc', ang: 60, az: 270, ref: 'Ob' },
  ],
  orbitals: [
    {
      id: 'fmo',
      lobes: [...pz('C1', 1, 1.0, 0.6), ...pz('C2', 1, 1.0, 0.6), { at: 'Oa', away: 'Ob', len: 0.9, w: 0.55, ph: 1 }, { at: 'Ob', away: 'Oa', len: 0.6, w: 0.42, ph: -1 }],
      nodes: [{ between: ['Oa', 'Ob'], f: 0.5, r: 0.5 }],
    },
  ],
  arrows: [
    { id: 'e1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C1', 'Oa'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'e2', from: { bond: ['Oa', 'Hp'] }, to: { bond: ['C2', 'Oa'] }, side: [-1, 0, 0], bend: 0.45 },
    { id: 'e3', from: { bond: ['Oa', 'Ob'] }, to: { bond: ['Ob', 'Cc'] }, side: [-1, 0, 0], bend: 0.45 },
    { id: 'e4', from: { bond: ['Cc', 'Od'] }, to: { bond: ['Od', 'Hp'] }, side: [-1, 0, 0], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '反-2-丁烯 + 过氧酸（Reactants）', pos: F[0], ep: 0,
      text: '过氧酸的 O–O 键很弱，末端 O（Oa）是亲电的氧。过氧酸的 OH 与自身羰基 O 形成分子内氢键。',
    },
    {
      title: '“蝴蝶”过渡态之前（Butterfly approach）', pos: F[1], arrows: ['e1', 'e2', 'e3', 'e4'], orbs: ['fmo'], ep: 0.3,
      text: '烯烃 π 电子沿 O–O 轴进攻 Oa，O–O 键断裂；Oa 上的 H 同时转移到羰基 O，Oa 同时与两个碳成键。',
      orb: '烯烃 HOMO（π）与过氧酸 LUMO（O–O σ*，在 Oa 一端沿 O–O 轴伸出）同相重叠。富电子烯烃（HOMO 高）反应更快。',
    },
    {
      title: '过渡态（蝴蝶型，协同‡）', ts: true, pos: F[2], bonds: { 'C1-Oa': 0.5, 'C2-Oa': 0.5, 'C1-C2': 1.5, 'Oa-Ob': 0.5, 'Ob-Cc': 1.5, 'Cc-Od': 1.5, 'Oa-Hp': 0.5, 'Od-Hp': 0.5 }, arrows: ['e1', 'e2', 'e3', 'e4'], orbs: ['fmo'], ep: 0.5,
      text: '过氧酸平面垂直于烯烃平面（“蝴蝶”或 spiro 取向）。两个 C–O 键在烯烃同一面形成，所以烯烃的构型保持：立体专一。',
    },
    {
      title: '反-2,3-二甲基环氧乙烷 + 乙酸', pos: F[3], bonds: { 'C1-Oa': 1, 'C2-Oa': 1, 'C1-C2': 1, 'Oa-Ob': 0, 'Ob-Cc': 2, 'Cc-Od': 1, 'Oa-Hp': 0, 'Od-Hp': 1 }, lpSpec: { oa1: { tet: ['C1', 'C2'], k: 0 }, oa2: { tet: ['C1', 'C2'], k: 1 }, ob1: { away: 'Cc', ang: 60, az: 90, ref: 'Od' }, ob2: { away: 'Cc', ang: 60, az: 270, ref: 'Od' }, od1: { tet: ['Cc', 'Hp'], k: 0 }, od2: { tet: ['Cc', 'Hp'], k: 1 } }, ep: 1,
      text: '反式烯烃只得到反式环氧化物（一对对映体），顺式烯烃只得到顺式（内消旋）环氧化物。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '烯烃 + 过氧酸' },
      { id: 'TS1', x: 0.5, E: 0.82, type: 'TS', label: 'TS‡（蝴蝶型）' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '环氧化物 + 羧酸' },
    ],
  },
  factors: [
    {
      id: 'alkene', label: '烯烃（Alkene）', def: 0,
      options: [
        { label: '反-2-丁烯（本例）', text: '得到反式环氧化物。' },
        { label: '顺-2-丁烯', text: '得到顺式（内消旋）环氧化物：立体专一。' },
        { label: '四取代烯烃', dE: { TS1: -0.12 }, text: '烷基越多，π 电子越富，反应越快（示意）。' },
        { label: '缺电子烯烃（α,β-不饱和酮）', dE: { TS1: 0.25 }, text: '反应很慢，通常改用碱性 H₂O₂（亲核环氧化，Weitz–Scheffer）（示意）。' },
      ],
    },
    {
      id: 'ox', label: '氧化剂（Oxidant）', def: 0,
      options: [
        { label: 'mCPBA / 过乙酸（本例）', text: '常用过氧酸。' },
        { label: 'CF₃CO₃H', dE: { TS1: -0.1 }, text: '吸电子的 CF₃ 使 O–O σ* 更低，反应更快（示意）。' },
        { label: 'Sharpless 不对称环氧化', text: '烯丙醇用 Ti/酒石酸酯/TBHP 进行对映选择性环氧化。', jump: 'sharpless-epoxidation' },
      ],
    },
  ],
  caveats: ['用过乙酸代替 mCPBA（芳基换成甲基），机理相同。'],
};
export default rx;
