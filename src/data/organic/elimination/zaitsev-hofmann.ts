import type { AtomDef, BondDef, LpDef, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, fill2, tet3, vadd, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { lp3, lp3Spec } from '../helpers.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const DN: Vec3 = [0, -1, 0];
/* 2-bromo-2-methylbutane: C2 at the origin, Br straight up; C3 (ethyl CH2), C1 and Cm (methyls) point down */
const tdir = (deg: number): Vec3 => [0.943 * Math.cos(deg * D2R), -1 / 3, 0.943 * Math.sin(deg * D2R)];
const dC3 = tdir(0);
const dC1 = tdir(120);
const dCm = tdir(240);
/** remove the y component (sp3 → trigonal, π along y) by fraction m */
const flat = (d: Vec3, m: number) => vnorm(vlerp(d, vnorm([d[0], 0, d[2]]), m));

/**
 * mZ / mH: sp2 character of C2 (and of C3 for the Zaitsev path, of C1 for the Hofmann path).
 * path 'z': H3a (on C3, anti to Br) is removed; path 'h': H1a (on C1, anti to Br) is removed.
 */
function skel(m: number, path: 'z' | 'h', dBr: number): Pos {
  const p: Pos = { C2: [0, 0, 0], Br: vfrom([0, 0, 0], Y, dBr) };
  const L = (b: number) => b - 0.15 * m; // C=C shortening on the reacting bond
  /* C3: ethyl CH2; H3a anti-periplanar to Br */
  const mz = path === 'z' ? m : 0;
  const mh = path === 'h' ? m : 0;
  p.C3 = vfrom(p.C2, flat(dC3, mz), path === 'z' ? L(1.53) - 0.04 * m : 1.53);
  const C3t = vfrom(p.C2, dC3, 1.53);
  const H3a0 = vfrom(C3t, DN, 1.09);
  const [u3, v3] = fill2(C3t, [0, 0, 0], H3a0);
  const [dC4, dH3b] = u3[2] > v3[2] ? [u3, v3] : [v3, u3];
  const off3 = vsub(p.C3, C3t);
  p.H3a = vadd(H3a0, off3);
  p.C4 = vfrom(p.C3, flat(dC4, mz), 1.53);
  p.H3b = vfrom(p.C3, flat(dH3b, mz), 1.09);
  tet3(flat(dC4, mz), Y, 60).forEach((h, k) => (p['H4' + (k + 1)] = vfrom(p.C4, h, 1.09)));
  /* C1: methyl; H1a anti-periplanar to Br */
  p.C1 = vfrom(p.C2, flat(dC1, mh), path === 'h' ? L(1.53) - 0.04 * m : 1.53);
  const C1t = vfrom(p.C2, dC1, 1.53);
  const H1a0 = vfrom(C1t, DN, 1.09);
  const [u1, v1] = fill2(C1t, [0, 0, 0], H1a0);
  const off1 = vsub(p.C1, C1t);
  p.H1a = vadd(H1a0, off1);
  p.H1b = vfrom(p.C1, flat(u1, mh), 1.09);
  p.H1c = vfrom(p.C1, flat(v1, mh), 1.09);
  /* Cm: methyl */
  p.Cm = vfrom(p.C2, flat(dCm, m), 1.53);
  tet3(flat(dCm, m), Y, 60).forEach((h, k) => (p['Hm' + (k + 1)] = vfrom(p.Cm, h, 1.09)));
  return p;
}
const SKEL_ATOMS: AtomDef[] = [
  ...['C1', 'C2', 'C3', 'C4', 'Cm'].map((id) => ({ id, el: 'C' })), { id: 'Br', el: 'Br' },
  ...['H1a', 'H1b', 'H1c', 'H3a', 'H3b', 'H41', 'H42', 'H43', 'Hm1', 'Hm2', 'Hm3'].map((id) => ({ id, el: 'H' })),
];
const SKEL_BONDS: BondDef[] = [
  { a: 'C2', b: 'Br', o: 1 }, { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C2', b: 'Cm', o: 1 },
  { a: 'C1', b: 'H1a', o: 1 }, { a: 'C1', b: 'H1b', o: 1 }, { a: 'C1', b: 'H1c', o: 1 }, { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 },
  { a: 'C4', b: 'H41', o: 1 }, { a: 'C4', b: 'H42', o: 1 }, { a: 'C4', b: 'H43', o: 1 }, { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
];

/** alkoxide base: O with its carbon pointing away (down); bulky = tert-butoxide */
function base(O: Vec3, bulky: boolean): Pos {
  const out = vnorm([0.2, -1, 0.15]);
  const C = vfrom(O, out, 1.43);
  const o: Pos = { Ob: O, Cb: C };
  if (bulky) {
    tet3(out, [1, 0, 0], 0).forEach((d, k) => {
      const Ck = vfrom(C, d, 1.53);
      o['Cb' + (k + 1)] = Ck;
      tet3(d, Y, 60).forEach((h, j) => (o['Hb' + (k + 1) + (j + 1)] = vfrom(Ck, h, 1.09)));
    });
  } else {
    const t = tet3(out, [1, 0, 0], 0);
    o.Cb1 = vfrom(C, t[0], 1.52);
    o.Hb1 = vfrom(C, t[1], 1.09);
    o.Hb2 = vfrom(C, t[2], 1.09);
    tet3(t[0], Y, 60).forEach((h, j) => (o['Hb1' + (j + 1)] = vfrom(o.Cb1, h, 1.09)));
  }
  return o;
}
const baseAtoms = (bulky: boolean): AtomDef[] =>
  bulky
    ? [{ id: 'Ob', el: 'O' }, { id: 'Cb', el: 'C' }, ...[1, 2, 3].flatMap((k) => [{ id: 'Cb' + k, el: 'C' }, ...[1, 2, 3].map((j) => ({ id: 'Hb' + k + j, el: 'H' }))])]
    : [{ id: 'Ob', el: 'O' }, { id: 'Cb', el: 'C' }, { id: 'Cb1', el: 'C' }, { id: 'Hb1', el: 'H' }, { id: 'Hb2', el: 'H' }, ...[1, 2, 3].map((j) => ({ id: 'Hb1' + j, el: 'H' }))];
const baseBonds = (bulky: boolean): BondDef[] =>
  bulky
    ? [{ a: 'Ob', b: 'Cb', o: 1 }, ...[1, 2, 3].flatMap((k) => [{ a: 'Cb', b: 'Cb' + k, o: 1 }, ...[1, 2, 3].map((j) => ({ a: 'Cb' + k, b: 'Hb' + k + j, o: 1 }))])]
    : [{ a: 'Ob', b: 'Cb', o: 1 }, { a: 'Cb', b: 'Cb1', o: 1 }, { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, ...[1, 2, 3].map((j) => ({ a: 'Cb1', b: 'Hb1' + j, o: 1 }))];

function body(path: 'z' | 'h', bulky: boolean): Partial<ReactionBody> {
  const H = path === 'z' ? 'H3a' : 'H1a';
  const Cb = path === 'z' ? 'C3' : 'C1';
  const s0 = skel(0, path, 1.97);
  const s1 = skel(0.5, path, 2.45);
  const s2 = skel(1, path, 3.6);
  const Hpos = s0[H];
  const O0 = vfrom(Hpos, DN, 2.7);
  const O1 = vfrom(Hpos, DN, 1.6);
  const OP = vfrom(s0[Cb], DN, 3.1);
  const s1H = vfrom(O1, Y, 1.25);
  const s2H = vfrom(OP, Y, 0.97);
  const pos = [
    { ...s0, ...base(O0, bulky) },
    { ...s1, ...base(O1, bulky), [H]: s1H },
    { ...s2, ...base(OP, bulky), [H]: s2H },
  ];
  const z = path === 'z';
  const prodName = z ? '2-甲基-2-丁烯（三取代，Zaitsev 产物）' : '2-甲基-1-丁烯（二取代，Hofmann 产物）';
  const lps: LpDef[] = [
    ...lp3('Br', 'C2', [1, 0, 0]), { id: 'BrL4', atom: 'Br', toward: 'C2', on: 0 },
    { id: 'obA', atom: 'Ob', toward: H }, { id: 'obB', atom: 'Ob', tet: ['Cb', H], k: 0 }, { id: 'obC', atom: 'Ob', tet: ['Cb', H], k: 1 },
  ];
  return {
    equation: `2-溴-2-甲基丁烷 + ${bulky ? 't-BuO⁻' : 'EtO⁻'} → ${prodName} + ${bulky ? 't-BuOH' : 'EtOH'} + Br⁻`,
    atoms: [...SKEL_ATOMS, ...baseAtoms(bulky)],
    bonds: [...SKEL_BONDS, ...baseBonds(bulky), { a: 'Ob', b: H, o: 0 }, { a: 'C2', b: Cb, o: 1 }].filter((b, i, arr) => arr.findIndex((x) => (x.a === b.a && x.b === b.b) || (x.a === b.b && x.b === b.a)) === i),
    lps,
    orbitals: [
      {
        id: 'anti',
        lobes: [
          { between: [Cb, H], w: 0.5, ph: 1 }, { at: 'C2', away: 'Br', len: 0.9, w: 0.55, ph: 1 }, { at: 'Br', away: 'C2', len: 0.7, w: 0.5, ph: -1 },
          { at: 'Ob', toward: H, len: 0.8, w: 0.5, ph: 1 },
        ],
        nodes: [{ between: ['C2', 'Br'], f: 0.45, r: 0.7 }],
      },
      { id: 'pi', lobes: [{ at: 'C2', dir: [0, 1, 0], len: 0.9, w: 0.58, ph: 1 }, { at: 'C2', dir: [0, -1, 0], len: 0.9, w: 0.58, ph: -1 }, { at: Cb, dir: [0, 1, 0], len: 0.9, w: 0.58, ph: 1 }, { at: Cb, dir: [0, -1, 0], len: 0.9, w: 0.58, ph: -1 }] },
    ],
    arrows: [
      { id: 'a1', from: { lp: 'obA' }, to: { atom: H }, side: [1, 0, 0] },
      { id: 'a2', from: { bond: [Cb, H] }, to: { bond: ['C2', Cb] }, side: [0, 0, 1], bend: 0.5 },
      { id: 'a3', from: { bond: ['C2', 'Br'] }, to: { atom: 'Br' }, side: [1, 0, 0], bend: 0.4 },
    ],
    keyframes: [
      {
        title: '反应物（Reactants）', pos: pos[0], q: { Ob: '−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['anti'], ep: 0,
        text: z
          ? 'EtO⁻ 体积小，可以接近内部的 C3–H（亚甲基上的 H）。被夺取的 H 与 Br 处于反式共平面（二面角 180°）。'
          : 't-BuO⁻ 体积大，难以接近被乙基和甲基包围的 C3–H，转而夺取外侧位阻小的 CH₃（C1）上的 H。该 H 同样与 Br 反式共平面。',
        orb: 'C–H σ 键（HOMO 一侧）与 C–Br σ*（LUMO）在反式共平面时平行、同相重叠，电子可连续地从 C–H 流向 C–Br 的背面，形成新的 π 键。',
      },
      {
        title: '过渡态（E2 TS‡）', ts: true, pos: pos[1], bonds: { [`Ob-${H}`]: 0.5, [`${Cb}-${H}`]: 0.5, [`C2-${Cb}`]: 1.5, 'C2-Br': 0.5 }, lp: { obA: 0.5, BrL4: 0.5 }, q: { Ob: 'δ−', Br: 'δ−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['anti'], ep: 0.45,
        text: 'O–H 形成、C–H 断裂、C=C 形成、C–Br 断裂在同一过渡态中协同完成。' + (z ? '过渡态带有部分双键性质，取代较多的双键更稳定，所以能垒较低。' : '虽然生成的双键较不稳定，但体积大的碱接近 C3–H 的空间位阻更严重，C1–H 路径反而更快。'),
      },
      {
        title: '产物（Products）', pos: pos[2], bonds: { [`Ob-${H}`]: 1, [`${Cb}-${H}`]: 0, [`C2-${Cb}`]: 2, 'C2-Br': 0 }, lp: { obA: 0, BrL4: 1 }, lpSpec: { BrL4: { away: 'C2' }, ...lp3Spec('Br', 'C2', [1, 0, 0]) }, q: { Br: '−' }, orbs: ['pi'], ep: 1,
        text: `得到${prodName}。新 π 键由原来反式共平面的 C–H 与 C–Br 两个轨道转化而来。`,
      },
    ],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.45, type: 'R', label: '反应物' },
        { id: 'TS', x: 0.45, E: z ? 0.78 : 0.8, type: 'TS', label: z ? 'TS‡（Zaitsev）' : 'TS‡（Hofmann）' },
        { id: 'P', x: 1, E: z ? 0.12 : 0.18, type: 'P', label: z ? 'Zaitsev 产物' : 'Hofmann 产物' },
      ],
    },
  };
}
const EZ = body('z', false);
const TH = body('h', true);
const EH = body('h', false);
const TZ = body('z', true);

const rx: Reaction = {
  id: 'zaitsev-hofmann',
  module: 'elimination',
  netCharge: -1,
  view: { target: [0, -0.8, 0], dir: [0.35, 0.25, 1], dist: 16 },
  centers: {},
  ...(EZ as Pick<ReactionBody, 'equation' | 'atoms' | 'bonds' | 'lps' | 'orbitals' | 'arrows' | 'keyframes' | 'profile'>),
  factors: [
    {
      id: 'base', label: '碱与路径（Base / pathway）', def: 0,
      options: [
        { label: 'EtO⁻ → Zaitsev（主）', variant: 'ez', text: '小体积碱：主要得到三取代的 2-甲基-2-丁烯（约 70%，待核实）。' },
        { label: 'EtO⁻ → Hofmann（次）', variant: 'eh', dE: { TS: 0.04 }, text: '小体积碱也能进攻 CH₃，但生成较不稳定的双键，过渡态较高，为次要产物。' },
        { label: 't-BuO⁻ → Hofmann（主）', variant: 'th', text: '大体积碱：主要得到二取代的 2-甲基-1-丁烯（约 70%，待核实）。' },
        { label: 't-BuO⁻ → Zaitsev（次）', variant: 'tz', dE: { TS: 0.06 }, text: '大体积碱接近 C3–H 位阻大，过渡态升高，为次要产物。' },
      ],
    },
    {
      id: 'lg', label: '离去基团（Leaving group）', def: 0,
      options: [
        { label: 'Br（本例）', text: '好的离去基团，过渡态偏中心（类 E2 中心型）。' },
        { label: 'F', dE: { TS: 0.15 }, text: 'F⁻ 离去能力差，过渡态偏向“类 E1cB”（C–H 断得多），倾向生成 Hofmann 产物（示意）。' },
        { label: 'NMe₃⁺（季铵盐）', text: '带正电的离去基团同样偏向 Hofmann 产物。', jump: 'hofmann-elimination' },
      ],
    },
  ],
  caveats: [
    'Zaitsev / Hofmann 产物比例随碱、溶剂、温度变化，图中百分数为常见教材数值的量级（待核实）。',
    '碱的溶剂化与反离子（Na⁺、K⁺）未画出。',
  ],
  variantFactor: 'base',
  variants: { ez: EZ, eh: EH, th: TH, tz: TZ },
};
export default rx;
void vmul;
