import type { AtomDef, BondDef, Keyframe, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, fill2, tet3, vadd, vfrom, vlerp, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const DN: Vec3 = [0, -1, 0];
const Z: Vec3 = [0, 0, 1];
/* 2-methyl-2-butanol: C2 at the origin, O straight up; C3 (ethyl CH2), C1 and Cm (methyls) point down */
const tdir = (deg: number): Vec3 => [0.943 * Math.cos(deg * D2R), -1 / 3, 0.943 * Math.sin(deg * D2R)];
const dC3 = tdir(0);
const dC1 = tdir(120);
const dCm = tdir(240);
const flat = (d: Vec3, m: number) => vnorm(vlerp(d, vnorm([d[0], 0, d[2]]), m));

/** m2 = sp2 character of C2 (cation), mb = sp2 character of the β carbon (alkene); path z: C3–H3a removed, h: C1–H1a */
function skel(m2: number, mb: number, path: 'z' | 'h'): Pos {
  const p: Pos = { C2: [0, 0, 0] };
  const mz = path === 'z' ? mb : 0;
  const mh = path === 'h' ? mb : 0;
  const C3t = vfrom(p.C2, dC3, 1.53);
  p.C3 = vfrom(p.C2, flat(dC3, Math.max(m2, mz)), 1.53 - (path === 'z' ? 0.19 * mb : 0));
  const H3a0 = vfrom(C3t, DN, 1.09);
  const [u3, v3] = fill2(C3t, [0, 0, 0], H3a0);
  const [dC4, dH3b] = u3[2] > v3[2] ? [u3, v3] : [v3, u3];
  p.H3a = vadd(H3a0, vsub(p.C3, C3t));
  p.C4 = vfrom(p.C3, flat(dC4, mz), 1.53);
  p.H3b = vfrom(p.C3, flat(dH3b, mz), 1.09);
  tet3(flat(dC4, mz), Y, 60).forEach((h, k) => (p['H4' + (k + 1)] = vfrom(p.C4, h, 1.09)));
  const C1t = vfrom(p.C2, dC1, 1.53);
  p.C1 = vfrom(p.C2, flat(dC1, Math.max(m2, mh)), 1.53 - (path === 'h' ? 0.19 * mb : 0));
  const H1a0 = vfrom(C1t, DN, 1.09);
  const [u1, v1] = fill2(C1t, [0, 0, 0], H1a0);
  p.H1a = vadd(H1a0, vsub(p.C1, C1t));
  p.H1b = vfrom(p.C1, flat(u1, mh), 1.09);
  p.H1c = vfrom(p.C1, flat(v1, mh), 1.09);
  p.Cm = vfrom(p.C2, flat(dCm, m2), 1.53);
  tet3(flat(dCm, m2), Y, 60).forEach((h, k) => (p['Hm' + (k + 1)] = vfrom(p.Cm, h, 1.09)));
  return p;
}
const ATOMS: AtomDef[] = [
  ...['C1', 'C2', 'C3', 'C4', 'Cm'].map((id) => ({ id, el: 'C' })),
  ...['H1a', 'H1b', 'H1c', 'H3a', 'H3b', 'H41', 'H42', 'H43', 'Hm1', 'Hm2', 'Hm3'].map((id) => ({ id, el: 'H' })),
  { id: 'Ol', el: 'O' }, { id: 'Hl', el: 'H' }, { id: 'O1', el: 'O' }, { id: 'J1', el: 'H' }, { id: 'J2', el: 'H' }, { id: 'J3', el: 'H' },
  { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' },
];
const BONDS: BondDef[] = [
  { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C2', b: 'Cm', o: 1 },
  { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C1', b: 'H1c', o: 1 }, { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 },
  { a: 'C4', b: 'H41', o: 1 }, { a: 'C4', b: 'H42', o: 1 }, { a: 'C4', b: 'H43', o: 1 }, { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
  { a: 'C2', b: 'Ol', o: 1 }, { a: 'Ol', b: 'Hl', o: 1 }, { a: 'O1', b: 'J1', o: 1 }, { a: 'O1', b: 'J2', o: 1 }, { a: 'O1', b: 'J3', o: 1 }, { a: 'Ol', b: 'J1', o: 0 },
  { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'Ow', b: 'H3a', o: 0 }, { a: 'Ow', b: 'H1a', o: 0 },
];
/* hydroxyl: O up, its H bent toward +x; the free lone pair used for protonation points toward −x/up */
const OlAt = (d: number): Vec3 => vfrom([0, 0, 0], Y, d);
const HlDir = vnorm([Math.sin(72 * D2R), Math.cos(72 * D2R), 0]);
const dLp = vnorm([-0.55, 0.35, 0.76]);
/* hydronium: J1 pointing at the O lone pair */
const h3o = (O: Vec3, toJ: Vec3): Pos => {
  const t = tet3(vnorm(vsub(O, vadd(O, toJ))), Z, 0);
  return { O1: O, J1: vfrom(O, toJ, 0.98), J2: vfrom(O, t[0], 0.98), J3: vfrom(O, t[1], 0.98) };
};
const waterBelow = (H: Vec3, d: number): Pos => {
  const O = vfrom(H, DN, d);
  const t = tet3(DN, Z, 0);
  return { Ow: O, Hw1: vfrom(O, t[0], 0.97), Hw2: vfrom(O, t[1], 0.97) };
};

function frames(path: 'z' | 'h'): Keyframe[] {
  const H = path === 'z' ? 'H3a' : 'H1a';
  const Cb = path === 'z' ? 'C3' : 'C1';
  const s = (m2: number, mb: number) => skel(m2, mb, path);
  const O0 = OlAt(1.43);
  const OT = OlAt(2.05);
  const OI = OlAt(3.1);
  const leave = (O: Vec3): Pos => ({ Ol: O, Hl: vfrom(O, HlDir, 0.97), J1: vfrom(O, dLp, 0.98) });
  const H3Ofar = h3o(vfrom(O0, dLp, 2.6), vnorm(vsub(O0, vfrom(O0, dLp, 2.6))));
  const Wpark = (p: Pos) => waterBelow(p[H], 2.9);
  const p0 = s(0, 0);
  const pw = s(1, 0);
  const pb = s(1, 0.5);
  const pp = s(1, 1);
  const waterAfter = (O1: Vec3): Pos => {
    const t = tet3(vnorm(vsub(O1, O0)), Z, 0);
    return { O1, J2: vfrom(O1, t[0], 0.97), J3: vfrom(O1, t[1], 0.97) };
  };
  const O1p = vfrom(O0, dLp, 3.2);
  return [
    {
      title: '醇 + H₃O⁺（Reactants）', pos: { ...p0, Ol: O0, Hl: vfrom(O0, HlDir, 0.97), ...H3Ofar, ...Wpark(p0) }, q: { O1: '+' }, arrows: ['p1', 'p2'], ep: 0,
      text: '浓硫酸中，醇羟基先被质子化（快速可逆）。HO⁻ 是很差的离去基团，质子化后变成好的离去基团 H₂O。',
    },
    {
      title: '过渡态 1（TS1‡，质子化）', ts: true, pos: { ...p0, Ol: O0, Hl: vfrom(O0, HlDir, 0.97), ...H3Ofar, J1: vfrom(O0, dLp, 1.22), ...Wpark(p0) }, bonds: { 'Ol-J1': 0.5, 'O1-J1': 0.5 }, lp: { olB: 0.5, o1b: 0.5 }, q: { Ol: 'δ+', O1: 'δ+' }, arrows: ['p1', 'p2'], ep: 0.1,
      text: '质子转移。',
    },
    {
      title: '质子化的醇（Oxonium）', pos: { ...p0, ...leave(O0), ...waterAfter(O1p), ...Wpark(p0) }, bonds: { 'Ol-J1': 1, 'O1-J1': 0 }, lp: { olB: 0, o1b: 1 }, q: { Ol: '+' }, arrows: ['l1'], orbs: ['sig'], ep: 0.2,
      text: 'C–OH₂⁺ 键异裂，水离去。',
      orb: 'σ*(C–OH₂⁺) 在碳上的大叶：键断裂后它变成碳正离子的空 p 轨道。',
    },
    {
      title: '过渡态 2（TS2‡，失水，决速步）', ts: true, pos: { ...s(0.55, 0), ...leave(OT), ...waterAfter(O1p), ...Wpark(p0) }, bonds: { 'C2-Ol': 0.5 }, lp: { olC: 0.5 }, q: { C2: 'δ+', Ol: 'δ+' }, arrows: ['l1'], orbs: ['sig'], ep: 0.36,
      text: '决速步只涉及底物（单分子），速率 = k[ROH₂⁺]，与碱无关。生成的叔碳正离子由超共轭稳定。',
    },
    {
      title: '叔碳正离子（3° carbocation）', pos: { ...pw, ...leave(OI), ...waterAfter(O1p), ...Wpark(pw) }, bonds: { 'C2-Ol': 0 }, lp: { olC: 1 }, lpSpec: { olC: { away: 'C2' } }, q: { C2: '+' }, exceptions: { C2: 'carbocation' },
      orbs: ['hyper'], arrows: ['d1', 'd2'], ep: 0.52,
      text: path === 'z'
        ? '溶剂水（弱碱）夺取 β-H。与空 p 轨道平行的 C3–H 键最容易断：失去 C3 上的 H 生成三取代烯烃。'
        : '若失去 CH₃（C1）上的 H，则生成二取代烯烃；这条路过渡态较高，是次要途径。',
      orb: '平面碳正离子的空 p 轨道与相邻 C–H σ 键平行（超共轭）；正是这根 C–H 键的电子在去质子时变成新的 π 键。',
    },
    {
      title: '过渡态 3（TS3‡，去质子）', ts: true, pos: { ...pb, ...leave(OI), ...waterAfter(O1p), ...waterBelow(pb[H], 2.45), [H]: vfrom(waterBelow(pb[H], 2.45).Ow, Y, 1.25) }, bonds: { [`Ow-${H}`]: 0.5, [`${Cb}-${H}`]: 0.5, [`C2-${Cb}`]: 1.5 }, lp: { owA: 0.5 }, lpSpec: { olC: { away: 'C2' } }, q: { C2: 'δ+', Ow: 'δ+' }, arrows: ['d1', 'd2'], orbs: ['hyper'], ep: 0.66,
      text: 'C–H 电子对流入空 p 轨道，形成 C=C。',
    },
    {
      title: path === 'z' ? '2-甲基-2-丁烯 + H₃O⁺（Zaitsev）' : '2-甲基-1-丁烯 + H₃O⁺（次要）', pos: { ...pp, ...leave(OI), ...waterAfter(O1p), ...waterBelow(pp[H], 2.9), [H]: vfrom(waterBelow(pp[H], 2.9).Ow, Y, 0.98) }, bonds: { [`Ow-${H}`]: 1, [`${Cb}-${H}`]: 0, [`C2-${Cb}`]: 2 }, lp: { owA: 0 }, lpSpec: { olC: { away: 'C2' } }, q: { Ow: '+' }, ep: 1,
      text: path === 'z'
        ? 'E1 在热力学控制下以更稳定的多取代烯烃为主（Zaitsev 规则）；H₃O⁺ 再生，酸只起催化作用。加热并蒸出烯烃推动平衡。'
        : '二取代烯烃为次要产物。E1 中碳正离子也可能重排或被水捕获（SN1，逆反应即烯烃水合）。',
    },
  ];
}
const profile = (path: 'z' | 'h') => ({
  points: [
    { id: 'R', x: 0, E: 0.35, type: 'R' as const, label: '醇 + H₃O⁺' },
    { id: 'TS1', x: 0.1, E: 0.45, type: 'TS' as const, label: 'TS1‡' },
    { id: 'I1', x: 0.2, E: 0.4, type: 'I' as const, label: 'ROH₂⁺' },
    { id: 'TS2', x: 0.36, E: 0.85, type: 'TS' as const, label: 'TS2‡（决速）' },
    { id: 'I2', x: 0.52, E: 0.65, type: 'I' as const, label: '3° 碳正离子' },
    { id: 'TS3', x: 0.66, E: path === 'z' ? 0.7 : 0.74, type: 'TS' as const, label: 'TS3‡' },
    { id: 'P', x: 1, E: path === 'z' ? 0.25 : 0.31, type: 'P' as const, label: path === 'z' ? 'Zaitsev 产物' : 'Hofmann 产物' },
  ],
});
const body = (path: 'z' | 'h'): Partial<ReactionBody> => ({ keyframes: frames(path), profile: profile(path) });

const arrowsFor = (H: string, Cb: string) => [
  { id: 'd1', from: { lp: 'owA' }, to: { atom: H }, side: [1, 0, 0] as Vec3 },
  { id: 'd2', from: { bond: [Cb, H] as [string, string] }, to: { bond: ['C2', Cb] as [string, string] }, side: [0, 0, 1] as Vec3, bend: 0.5 },
];

const rx: Reaction = {
  id: 'e1',
  module: 'elimination',
  netCharge: 1,
  equation: '(CH₃)₂C(OH)CH₂CH₃ —H₂SO₄, 加热→ (CH₃)₂C=CHCH₃（主）+ CH₂=C(CH₃)CH₂CH₃ + H₂O',
  view: { target: [0, 0.6, 0], dir: [0.35, 0.25, 1], dist: 18 },
  atoms: ATOMS,
  bonds: BONDS,
  centers: {},
  lps: [
    { id: 'olA', atom: 'Ol', tet: ['C2', 'Hl'], k: 0 }, { id: 'olB', atom: 'Ol', toward: 'J1' }, { id: 'olC', atom: 'Ol', toward: 'C2', on: 0 },
    { id: 'o1a', atom: 'O1', opp: ['J1', 'J2', 'J3'] }, { id: 'o1b', atom: 'O1', toward: 'J1', on: 0 },
    { id: 'owA', atom: 'Ow', dir: [0, 1, 0] }, { id: 'owB', atom: 'Ow', opp: ['Hw1', 'Hw2', 'C2'] },
  ],
  orbitals: [
    { id: 'sig', lobes: [{ at: 'C2', away: 'Ol', len: 1.0, w: 0.6, ph: 1 }, { at: 'C2', toward: 'Ol', len: 0.45, w: 0.32, ph: -1 }, { at: 'Ol', away: 'C2', len: 0.5, w: 0.35, ph: 1 }], nodes: [{ between: ['C2', 'Ol'], f: 0.45, r: 0.6 }] },
    { id: 'hyper', lobes: [{ at: 'C2', dir: [0, 1, 0], len: 1.1, w: 0.66, ph: 1 }, { at: 'C2', dir: [0, -1, 0], len: 1.1, w: 0.66, ph: -1 }, { between: ['C3', 'H3a'], w: 0.42, ph: -1 }, { between: ['C1', 'H1a'], w: 0.42, ph: -1 }] },
  ],
  arrows: [
    { id: 'p1', from: { lp: 'olB' }, to: { atom: 'J1' }, side: [0, 1, 0] },
    { id: 'p2', from: { bond: ['O1', 'J1'] }, to: { atom: 'O1' }, side: [0, 1, 0], bend: 0.4 },
    { id: 'l1', from: { bond: ['C2', 'Ol'] }, to: { atom: 'Ol' }, side: [1, 0, 0], bend: 0.4 },
    ...arrowsFor('H3a', 'C3'),
  ],
  keyframes: frames('z'),
  profile: profile('z'),
  variantFactor: 'path',
  variants: { z: body('z'), h: { ...body('h'), arrows: [
    { id: 'p1', from: { lp: 'olB' }, to: { atom: 'J1' }, side: [0, 1, 0] },
    { id: 'p2', from: { bond: ['O1', 'J1'] }, to: { atom: 'O1' }, side: [0, 1, 0], bend: 0.4 },
    { id: 'l1', from: { bond: ['C2', 'Ol'] }, to: { atom: 'Ol' }, side: [1, 0, 0], bend: 0.4 },
    ...arrowsFor('H1a', 'C1'),
  ] } },
  factors: [
    {
      id: 'path', label: '失去哪个 β-H（Which β-H）', def: 0,
      options: [
        { label: 'C3–H → 三取代烯烃（主）', variant: 'z', text: 'Zaitsev 产物：2-甲基-2-丁烯为主。' },
        { label: 'C1–H → 二取代烯烃（次）', variant: 'h', text: '2-甲基-1-丁烯为次要产物。' },
      ],
    },
    {
      id: 'sub', label: '醇的级数（Alcohol）', def: 0,
      options: [
        { label: '叔醇（本例）', text: '经稳定的叔碳正离子，较低温度即可脱水。' },
        { label: '仲醇', dE: { TS2: 0.12, I2: 0.14, TS3: 0.12 }, text: '仲碳正离子较不稳定，需要更高温度；还常发生重排（示意）。', jump: 'wagner-meerwein' },
        { label: '伯醇', dE: { TS2: 0.3, I2: 0.35, TS3: 0.33 }, text: '伯碳正离子极不稳定，一般改走 E2 型（质子化的醇被碱进攻 β-H）或先重排（示意）。', jump: 'e2' },
      ],
    },
    {
      id: 'reverse', label: '逆反应（Reverse）', def: 0,
      options: [
        { label: '加热、蒸出烯烃（本例）', text: '熵有利，平衡偏向烯烃 + 水。' },
        { label: '稀酸、大量水、低温', dE: { P: 0.3 }, text: '平衡反向：烯烃酸催化水合生成醇（同一组中间体，微观可逆，示意）。', jump: 'acid-hydration' },
      ],
    },
  ],
  caveats: [
    '浓硫酸中参与质子转移的可以是 H₃O⁺、H₂SO₄、HSO₄⁻ 或水；图中用 H₃O⁺ 质子化、溶剂水去质子化表示。',
    'E1 与 SN1 经同一个碳正离子，二者竞争；加热有利于消除。',
  ],
};
export default rx;
