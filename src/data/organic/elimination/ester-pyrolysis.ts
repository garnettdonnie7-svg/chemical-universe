import type { AtomDef, BondDef, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { fill1, tet3, vadd, vdot, vfrom, vlen, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { alkenePair } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
/**
 * 2-butyl acetate. C2 (the ester carbon) is the left carbon of the alkenePair core, the β-carbon the right one;
 * the acetate O on C2 and the syn β-H (Hx) on Cβ both point to +y (same face), as the six-membered TS needs.
 * path c1: β = C1 (methyl) → 1-butene; path c3: β = C3 → (E)-2-butene.
 */
function skel(m: number, path: 'c1' | 'c3'): { p: Pos; Hx: string; Cb: string; aX: Vec3; bX: Vec3 } {
  const g = alkenePair(1.34 + 0.19 * m, m, 1, m, 1);
  const p: Pos = { C2: g.Ca };
  const c1 = path === 'c1';
  const Cb = c1 ? 'C1' : 'C3';
  const Hx = c1 ? 'H1a' : 'H3a';
  p[Cb] = g.Cb;
  p.H2 = vfrom(g.Ca, g.a2, 1.09);
  if (c1) {
    p.H1b = vfrom(g.Cb, g.b1, 1.09);
    p.H1c = vfrom(g.Cb, g.b2, 1.09);
    /* ethyl on C2 (back) */
    p.C3 = vfrom(g.Ca, g.a1, 1.53);
    const t = tet3(g.a1, Y, 60);
    p.C4 = vfrom(p.C3, t[1], 1.53);
    p.H3a = vfrom(p.C3, t[0], 1.09);
    p.H3b = vfrom(p.C3, t[2], 1.09);
    tet3(t[1], [1, 0, 0], 60).forEach((h, k) => (p['H4' + 'abc'[k]] = vfrom(p.C4, h, 1.09)));
  } else {
    p.H3b = vfrom(g.Cb, g.b1, 1.09);
    p.C4 = vfrom(g.Cb, g.b2, 1.53); // front: trans to C1 → (E)-2-butene
    tet3(g.b2, Y, 60).forEach((h, k) => (p['H4' + 'abc'[k]] = vfrom(p.C4, h, 1.09)));
    p.C1 = vfrom(g.Ca, g.a1, 1.53);
    tet3(g.a1, Y, 60).forEach((h, k) => (p['H1' + 'abc'[k]] = vfrom(p.C1, h, 1.09)));
  }
  return { p, Hx, Cb, aX: g.aX, bX: g.bX };
}
/** acetate: Oe (ester O), Cc, Oc (carbonyl O), Cm (+3 H); placed from Oe and Oc positions */
function acetyl(Oe: Vec3, Oc: Vec3, dEC: number, dCO: number): Pos {
  const e = vsub(Oc, Oe);
  const d = vlen(e);
  const u = vnorm(e);
  const a = (dEC * dEC - dCO * dCO + d * d) / (2 * d);
  const h = Math.sqrt(Math.max(0.05, dEC * dEC - a * a));
  const n = vnorm(vsub(Y, vmul(u, vdot(Y, u))));
  const Cc = vadd(vadd(Oe, vmul(u, a)), vmul(n, h));
  const dM = fill1(Cc, Oe, Oc);
  const Cm = vfrom(Cc, dM, 1.5);
  const o: Pos = { Oe, Cc, Oc, Cm };
  tet3(dM, Y, 60).forEach((hh, k) => (o['Hm' + (k + 1)] = vfrom(Cm, hh, 1.09)));
  return o;
}
const ATOMS: AtomDef[] = [
  ...['C1', 'C2', 'C3', 'C4'].map((id) => ({ id, el: 'C' })), ...['H1a', 'H1b', 'H1c', 'H2', 'H3a', 'H3b', 'H4a', 'H4b', 'H4c'].map((id) => ({ id, el: 'H' })),
  { id: 'Oe', el: 'O' }, { id: 'Cc', el: 'C' }, { id: 'Oc', el: 'O' }, { id: 'Cm', el: 'C' }, { id: 'Hm1', el: 'H' }, { id: 'Hm2', el: 'H' }, { id: 'Hm3', el: 'H' },
];
const BONDS: BondDef[] = [
  { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
  { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C1', b: 'H1c', o: 1 }, { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 },
  { a: 'C4', b: 'H4a', o: 1 }, { a: 'C4', b: 'H4b', o: 1 }, { a: 'C4', b: 'H4c', o: 1 },
  { a: 'C2', b: 'Oe', o: 1 }, { a: 'Oe', b: 'Cc', o: 1 }, { a: 'Cc', b: 'Oc', o: 2 }, { a: 'Cc', b: 'Cm', o: 1 }, { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
  { a: 'Oc', b: 'H1a', o: 0 }, { a: 'Oc', b: 'H3a', o: 0 },
];

function body(path: 'c1' | 'c3'): Partial<ReactionBody> {
  const s0 = skel(1, path);
  const s1 = skel(0.5, path);
  const s2 = skel(0, path);
  const { Hx, Cb } = s0;
  const Hx0 = vfrom(s0.p[Cb], s0.bX, 1.09);
  const Oe0 = vfrom(s0.p.C2, s0.aX, 1.45);
  /* the carbonyl O sits about 2 Å above-front of Hx, so the six atoms C2–Oe–Cc–Oc···H–Cβ can close a ring */
  const Oc0 = vadd(Hx0, vmul(vnorm(vadd(vmul(vsub(Oe0, Hx0), 0.3), [0, 1, 1.1])), 2.05));
  const HxT = vfrom(s1.p[Cb], s1.bX, 1.35);
  const OeT = vfrom(s1.p.C2, s1.aX, 1.95);
  const OcT = vadd(HxT, vmul(vnorm(vsub(vadd(Oc0, vmul(vsub(OeT, Oe0), 0.5)), HxT)), 1.28));
  const HxP0 = vfrom(s2.p[Cb], s2.bX, 2.6);
  const lift: Vec3 = [-0.6, 1.4, 0.8];
  const OcP = vadd(vadd(HxP0, vmul(vnorm(vsub(Oc0, Hx0)), 0.98)), lift);
  const OeP = vadd(vfrom(s2.p.C2, s2.aX, 3.0), lift);
  const c1 = path === 'c1';
  return {
    arrows: [
      { id: 'a1', from: { lp: 'ocA' }, to: { atom: Hx }, side: [0, 1, 0] },
      { id: 'a2', from: { bond: [Cb, Hx] }, to: { bond: ['C2', Cb] }, side: [0, 0, -1], bend: 0.5 },
      { id: 'a3', from: { bond: ['C2', 'Oe'] }, to: { bond: ['Oe', 'Cc'] }, side: [-1, 0, 0], bend: 0.5 },
      { id: 'a4', from: { bond: ['Cc', 'Oc'] }, to: { atom: 'Oc' }, side: [0, 1, 0], bend: 0.4 },
    ],
    keyframes: [
      {
        title: '乙酸 2-丁酯（Reactant）', pos: { ...s0.p, [Hx]: Hx0, ...acetyl(Oe0, Oc0, 1.34, 1.21) }, lpSpec: { ocA: { toward: Hx } }, arrows: ['a1', 'a2', 'a3', 'a4'], orbs: ['ring6'], ep: 0,
        text: c1
          ? '约 450 °C 气相热解。羰基氧够到与酯氧同侧的 β-H（这里是甲基 C1 上的 H），通过六元环状过渡态消除，不需要外加碱。'
          : '羰基氧也可以够到 C3 上同侧的 H，生成 2-丁烯（以 E 型为主）。',
        orb: '羰基氧的孤对电子、C–H σ 键、C–O σ* 与 C=O π 在六元环中依次相连：六个电子在环上协同流动（类似逆烯反应）。',
      },
      {
        title: '六元环过渡态（Ei TS‡）', ts: true, pos: { ...s1.p, [Hx]: HxT, ...acetyl(OeT, OcT, 1.3, 1.28) }, bonds: { ['Oc-' + Hx]: 0.5, [Cb + '-' + Hx]: 0.5, ['C2-' + Cb]: 1.5, 'C2-Oe': 0.5, 'Oe-Cc': 1.5, 'Cc-Oc': 1.5 }, lp: { ocA: 0.5, ocP: 0.5 }, lpSpec: { ocA: { toward: Hx } }, arrows: ['a1', 'a2', 'a3', 'a4'], orbs: ['ring6'], ep: 0.45,
        text: '顺式（syn）消除：离去的 O 与被夺取的 H 在 C–C 键同一侧。高温下熵效应（一分子变两分子）推动反应。',
      },
      {
        title: c1 ? '1-丁烯 + 乙酸' : '(E)-2-丁烯 + 乙酸', pos: { ...s2.p, ...acetyl(OeP, OcP, 1.25, 1.33), [Hx]: vadd(HxP0, lift) }, bonds: { ['Oc-' + Hx]: 1, [Cb + '-' + Hx]: 0, ['C2-' + Cb]: 2, 'C2-Oe': 0, 'Oe-Cc': 2, 'Cc-Oc': 1 }, lp: { ocA: 0, ocP: 1 }, lpSpec: { ocP: { tet: ['Cc', Hx] as [string, string], k: 0 }, ocB: { tet: ['Cc', Hx] as [string, string], k: 1 } }, ep: 1,
        text: c1
          ? '得到 1-丁烯。区域选择性主要由可供夺取的 β-H 数目决定（C1 上 3 个，C3 上 2 个），以末端烯烃略多（约 57%，待核实）。'
          : '得到 2-丁烯（E 型为主，因为生成 Z 型的过渡态中两个甲基同侧重叠）。',
      },
    ],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.4, type: 'R', label: '酯' },
        { id: 'TS', x: 0.45, E: c1 ? 0.92 : 0.94, type: 'TS', label: 'Ei TS‡' },
        { id: 'P', x: 1, E: c1 ? 0.32 : 0.28, type: 'P', label: c1 ? '1-丁烯' : '2-丁烯' },
      ],
    },
  };
}
const B1 = body('c1');
const B3 = body('c3');

const rx: Reaction = {
  id: 'ester-pyrolysis',
  module: 'elimination',
  netCharge: 0,
  equation: 'CH₃COOCH(CH₃)CH₂CH₃ —约 450 °C→ CH₂=CHCH₂CH₃ + CH₃CH=CHCH₃ + CH₃COOH',
  view: { target: [-0.6, 1.2, 0.6], dir: [0.35, 0.3, 1], dist: 16 },
  atoms: ATOMS,
  bonds: BONDS,
  centers: {},
  lps: [
    { id: 'ocA', atom: 'Oc', away: 'Cc', ang: 60, az: 0, ref: 'Cm' }, { id: 'ocB', atom: 'Oc', away: 'Cc', ang: 60, az: 180, ref: 'Cm' }, { id: 'ocP', atom: 'Oc', away: 'Cc', ang: 90, az: 90, ref: 'Cm', on: 0 },
    { id: 'oe1', atom: 'Oe', tet: ['C2', 'Cc'], k: 0 }, { id: 'oe2', atom: 'Oe', tet: ['C2', 'Cc'], k: 1 },
  ],
  orbitals: [
    {
      id: 'ring6',
      lobes: [{ at: 'Oc', away: 'Cc', len: 0.75, w: 0.48, ph: 1 }, { at: 'C2', away: 'Oe', len: 0.7, w: 0.45, ph: 1 }, { at: 'Oe', away: 'C2', len: 0.5, w: 0.35, ph: -1 }],
      nodes: [{ between: ['C2', 'Oe'], f: 0.45, r: 0.6 }],
    },
  ],
  ...(B1 as Pick<ReactionBody, 'arrows' | 'keyframes' | 'profile'>),
  variantFactor: 'path',
  variants: { c1: B1, c3: B3 },
  factors: [
    {
      id: 'path', label: '夺取哪个 β-H（Which β-H）', def: 0,
      options: [
        { label: 'C1 上的 H → 1-丁烯', variant: 'c1', text: '末端烯烃（3 个可选的 H）。' },
        { label: 'C3 上的 H → 2-丁烯', variant: 'c3', text: '内部烯烃（2 个可选的 H），E 型为主。' },
      ],
    },
    {
      id: 'stereo', label: '立体要求（Stereochemistry）', def: 0,
      options: [
        { label: '顺式消除（本例）', text: '在环状底物中只能夺取与酯基顺式的 β-H。' },
        { label: '对比 E2（反式）', text: 'E2 要求反式共平面；两种方法可从同一前体得到不同的烯烃。', jump: 'e2' },
      ],
    },
    {
      id: 'lg', label: '离去基团（Leaving group）', def: 0,
      options: [
        { label: '乙酸酯（本例）', text: '需要约 400–500 °C。' },
        { label: '黄原酸酯（Chugaev）', dE: { TS: -0.2 }, text: 'C=S 的 S 更易成键、C=O 生成放能更多，温度降到约 150–250 °C（示意）。', jump: 'chugaev' },
        { label: '胺氧化物（Cope）', dE: { TS: -0.28 }, text: '五元环过渡态，约 100–150 °C（示意）。', jump: 'cope-elimination' },
      ],
    },
  ],
  caveats: ['产物比例与反应温度为常见数值（待核实）；高温下可能伴随烯烃异构化。'],
};
export default rx;
