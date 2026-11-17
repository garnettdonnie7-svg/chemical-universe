import type { AtomDef, BondDef, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, fill2, tet3, vadd, vfrom, vlerp, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const DN: Vec3 = [0, -1, 0];
/* sec-butyltrimethylammonium: C2 at the origin, N straight up; C3 (ethyl CH2), C1 (methyl) and H2 point down */
const tdir = (deg: number): Vec3 => [0.943 * Math.cos(deg * D2R), -1 / 3, 0.943 * Math.sin(deg * D2R)];
const dC3 = tdir(0);
const dC1 = tdir(120);
const dH2 = tdir(240);
const flat = (d: Vec3, m: number) => vnorm(vlerp(d, vnorm([d[0], 0, d[2]]), m));

/** path h: H1a (on the CH3, anti to N) removed → 1-butene; path z: H3a (on CH2) removed → (E)-2-butene */
function skel(m: number, path: 'h' | 'z', dN: number): Pos {
  const p: Pos = { C2: [0, 0, 0], N: vfrom([0, 0, 0], Y, dN) };
  const mz = path === 'z' ? m : 0;
  const mh = path === 'h' ? m : 0;
  const C3t = vfrom(p.C2, dC3, 1.53);
  p.C3 = vfrom(p.C2, flat(dC3, mz), 1.53 - 0.19 * mz);
  const H3a0 = vfrom(C3t, DN, 1.09);
  const [u3, v3] = fill2(C3t, [0, 0, 0], H3a0);
  /* for (E)-2-butene the methyl C4 must end trans to C1: put it on the slot away from C1 */
  const [dC4, dH3b] = u3[2] > v3[2] ? [v3, u3] : [u3, v3];
  p.H3a = vadd(H3a0, vsub(p.C3, C3t));
  p.C4 = vfrom(p.C3, flat(dC4, mz), 1.53);
  p.H3b = vfrom(p.C3, flat(dH3b, mz), 1.09);
  tet3(flat(dC4, mz), Y, 60).forEach((h, k) => (p['H4' + (k + 1)] = vfrom(p.C4, h, 1.09)));
  const C1t = vfrom(p.C2, dC1, 1.53);
  p.C1 = vfrom(p.C2, flat(dC1, mh), 1.53 - 0.19 * mh);
  const H1a0 = vfrom(C1t, DN, 1.09);
  const [u1, v1] = fill2(C1t, [0, 0, 0], H1a0);
  p.H1a = vadd(H1a0, vsub(p.C1, C1t));
  p.H1b = vfrom(p.C1, flat(u1, mh), 1.09);
  p.H1c = vfrom(p.C1, flat(v1, mh), 1.09);
  p.H2 = vfrom(p.C2, flat(dH2, m), 1.09);
  /* NMe3 */
  tet3(Y, [1, 0, 0], 0).forEach((d, k) => {
    const C = vfrom(p.N, d, 1.49);
    p['Cn' + (k + 1)] = C;
    tet3(d, Y, 30).forEach((h, j) => (p['Hn' + (k + 1) + (j + 1)] = vfrom(C, h, 1.09)));
  });
  return p;
}
const ATOMS: AtomDef[] = [
  ...['C1', 'C2', 'C3', 'C4'].map((id) => ({ id, el: 'C' })), ...['H1a', 'H1b', 'H1c', 'H2', 'H3a', 'H3b', 'H41', 'H42', 'H43'].map((id) => ({ id, el: 'H' })),
  { id: 'N', el: 'N' }, ...[1, 2, 3].flatMap((k) => [{ id: 'Cn' + k, el: 'C' }, ...[1, 2, 3].map((j) => ({ id: 'Hn' + k + j, el: 'H' }))]),
  { id: 'Ob', el: 'O' }, { id: 'Hb', el: 'H' },
];
const BONDS: BondDef[] = [
  { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C2', b: 'N', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
  { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C1', b: 'H1c', o: 1 }, { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 },
  { a: 'C4', b: 'H41', o: 1 }, { a: 'C4', b: 'H42', o: 1 }, { a: 'C4', b: 'H43', o: 1 },
  ...[1, 2, 3].flatMap((k) => [{ a: 'N', b: 'Cn' + k, o: 1 }, ...[1, 2, 3].map((j) => ({ a: 'Cn' + k, b: 'Hn' + k + j, o: 1 }))]),
  { a: 'Ob', b: 'Hb', o: 1 }, { a: 'Ob', b: 'H1a', o: 0 }, { a: 'Ob', b: 'H3a', o: 0 },
];
const hydroxide = (O: Vec3): Pos => ({ Ob: O, Hb: vfrom(O, vnorm([0.5, -0.85, 0.1]), 0.97) });

function body(path: 'h' | 'z'): Partial<ReactionBody> {
  const H = path === 'h' ? 'H1a' : 'H3a';
  const Cb = path === 'h' ? 'C1' : 'C3';
  const s0 = skel(0, path, 1.53);
  const s1 = skel(0.5, path, 2.05);
  const s2 = skel(1, path, 3.4);
  const Hp = s0[H];
  const h = path === 'h';
  return {
    arrows: [
      { id: 'a1', from: { lp: 'obA' }, to: { atom: H }, side: [1, 0, 0] },
      { id: 'a2', from: { bond: [Cb, H] }, to: { bond: ['C2', Cb] }, side: [0, 0, 1], bend: 0.5 },
      { id: 'a3', from: { bond: ['C2', 'N'] }, to: { atom: 'N' }, side: [1, 0, 0], bend: 0.4 },
    ],
    keyframes: [
      {
        title: '季铵氢氧化物（Reactants）', pos: { ...s0, ...hydroxide(vfrom(Hp, DN, 1.75)) }, q: { N: '+', Ob: '−' }, lpSpec: { obA: { toward: H } }, arrows: ['a1', 'a2', 'a3'], orbs: ['anti'], ep: 0,
        text: h
          ? '2-丁基三甲基铵：胺经彻底甲基化（过量 CH₃I）再用 Ag₂O / H₂O 换成氢氧化物，加热即发生 E2。HO⁻ 夺取末端 CH₃ 上与 N⁺ 反式共平面的 H。'
          : 'HO⁻ 夺取 CH₂（C3）上与 N⁺ 反式共平面的 H：这条路生成更稳定的 2-丁烯，但只是次要途径。',
        orb: 'C–H σ 键与 C–N⁺ σ* 反式共平面、同相重叠。N⁺ 的强吸电子作用使 β-H 酸性增强，过渡态中 C–H 断裂较多（偏向“类 E1cB”）。',
      },
      {
        title: '过渡态（E2 TS‡）', ts: true, pos: { ...s1, ...hydroxide(vfrom(Hp, DN, 1.55)), [H]: vfrom(Hp, DN, 0.32) }, bonds: { ['Ob-' + H]: 0.5, [Cb + '-' + H]: 0.5, ['C2-' + Cb]: 1.5, 'C2-N': 0.5 }, lp: { obA: 0.5, nL: 0.5 }, lpSpec: { obA: { toward: H } }, q: { N: 'δ+', Ob: 'δ−', [Cb]: 'δ−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['anti'], ep: 0.45,
        text: h
          ? '过渡态带有碳负离子性质：伯碳（CH₃）上的负电荷比仲碳上的稳定，且 CH₃ 上的 H 更易接近，所以这条路较快。'
          : '仲碳上的部分负电荷较不稳定，大体积的 NMe₃⁺ 也使 C3–H 处于不利构象，过渡态较高。',
      },
      {
        title: h ? '1-丁烯 + NMe₃ + H₂O（Hofmann 产物）' : '(E)-2-丁烯 + NMe₃ + H₂O（次要）', pos: { ...s2, ...hydroxide(vfrom(Hp, DN, 1.95)), [H]: vfrom(Hp, DN, 0.97) }, bonds: { ['Ob-' + H]: 1, [Cb + '-' + H]: 0, ['C2-' + Cb]: 2, 'C2-N': 0 }, lp: { obA: 0, nL: 1 }, lpSpec: { nL: { dir: [0, -1, 0] } }, ep: 1,
        text: h
          ? '主要得到取代较少的 1-丁烯（Hofmann 规则，约 95%，待核实）——与卤代烷 E2 的 Zaitsev 选择性相反。'
          : '2-丁烯只占少量。',
      },
    ],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.5, type: 'R', label: 'R–NMe₃⁺ HO⁻' },
        { id: 'TS', x: 0.45, E: h ? 0.82 : 0.9, type: 'TS', label: h ? 'TS‡（1-丁烯）' : 'TS‡（2-丁烯）' },
        { id: 'P', x: 1, E: h ? 0.2 : 0.15, type: 'P', label: h ? '1-丁烯' : '2-丁烯' },
      ],
    },
  };
}
const BH = body('h');
const BZ = body('z');

const rx: Reaction = {
  id: 'hofmann-elimination',
  module: 'elimination',
  netCharge: 0,
  equation: 'CH₃CH₂CH(CH₃)N⁺(CH₃)₃ HO⁻ —加热→ CH₂=CHCH₂CH₃（主）+ N(CH₃)₃ + H₂O',
  view: { target: [0, 0.2, 0], dir: [0.35, 0.25, 1], dist: 16 },
  atoms: ATOMS,
  bonds: BONDS,
  centers: {},
  lps: [
    { id: 'nL', atom: 'N', toward: 'C2', on: 0 },
    { id: 'obA', atom: 'Ob', dir: [0, 1, 0] }, { id: 'obB', atom: 'Ob', away: 'Hb', ang: 70.5, az: 120 }, { id: 'obC', atom: 'Ob', away: 'Hb', ang: 70.5, az: 240 },
  ],
  orbitals: [
    { id: 'anti', lobes: [{ at: 'C2', away: 'N', len: 0.85, w: 0.52, ph: 1 }, { at: 'N', away: 'C2', len: 0.6, w: 0.42, ph: -1 }], nodes: [{ between: ['C2', 'N'], f: 0.45, r: 0.7 }] },
  ],
  ...(BH as Pick<ReactionBody, 'arrows' | 'keyframes' | 'profile'>),
  variantFactor: 'path',
  variants: { h: BH, z: BZ },
  factors: [
    {
      id: 'path', label: '失去哪个 β-H（Which β-H）', def: 0,
      options: [
        { label: 'CH₃ 上的 H → 1-丁烯（主）', variant: 'h', text: 'Hofmann 产物：取代最少的烯烃为主。' },
        { label: 'CH₂ 上的 H → 2-丁烯（次）', variant: 'z', text: 'Zaitsev 方向的产物为次要。' },
      ],
    },
    {
      id: 'why', label: 'Hofmann 规则的成因（存在争议）', def: 0,
      options: [
        { label: '类 E1cB 过渡态（电子效应）', text: 'N⁺ 是差的离去基团，过渡态中 C–H 断得多、C–N 断得少，碳上积累负电荷；伯碳负离子更稳定，所以取代少的烯烃形成更快。' },
        { label: '空间效应', text: '大体积的 –NMe₃⁺ 使分子难以采取让内部 β-H 与之反式共平面的构象，碱也更容易接近末端 CH₃。两种解释的相对重要性存在争议，可能同时起作用。' },
      ],
    },
    {
      id: 'lg', label: '与卤代烷对比（Comparison）', def: 0,
      options: [
        { label: '季铵盐（本例）', text: 'Hofmann 选择性。' },
        { label: '2-溴丁烷 + EtO⁻', dE: { TS: 0.05 }, text: '好的离去基团、中心型 E2 过渡态：以 2-丁烯（Zaitsev）为主（示意）。', jump: 'zaitsev-hofmann' },
      ],
    },
  ],
  caveats: [
    'Hofmann 规则的成因（空间位阻 vs 类 E1cB 的电子效应）存在争议；图中两种解释都在影响因素中列出。',
    '产物比例为教材常见数值的量级（待核实）。',
  ],
};
export default rx;
