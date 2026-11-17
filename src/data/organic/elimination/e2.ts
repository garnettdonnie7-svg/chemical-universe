import type { AtomDef, BondDef, Keyframe, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, fill1, fill2, tet3, vdot, vfrom, vlerp, vmul, vnorm } from '../../../engine/geom.ts';
import { lp3, lp3Spec } from '../helpers.ts';

type Pos = Record<string, Vec3>;
export type Slot = [number, 'ax' | 'eq'];
const Y: Vec3 = [0, 1, 0];
/* chair cyclohexane in the xz plane: C1 (Cl), C2 (isopropyl), C5 (methyl) — menthane skeleton */
const R0 = 1.446;
const H0 = 0.25;
const s = (k: number) => (k % 2 ? 1 : -1);
/** ring carbon positions for chair conformer sgn (+1 = A, −1 = flipped B); flat[k] flattens Ck toward the mean plane */
export function ring(sgn: number, flat: Record<number, number> = {}): Pos {
  const p: Pos = {};
  for (let k = 1; k <= 6; k++) {
    const th = (k - 1) * 60 * D2R;
    p['C' + k] = [R0 * Math.cos(th), sgn * s(k) * H0 * (1 - (flat[k] ?? 0)), R0 * Math.sin(th)];
  }
  return p;
}
const nb = (k: number): [number, number] => [((k + 4) % 6) + 1, (k % 6) + 1];
/** axial / equatorial directions at Ck */
export function axEq(p: Pos, k: number, sgn: number): { ax: Vec3; eq: Vec3 } {
  const [a, b] = nb(k);
  const [u, v] = fill2(p['C' + k], p['C' + a], p['C' + b]);
  const up: Vec3 = vmul(Y, sgn * s(k));
  return vdot(u, up) > vdot(v, up) ? { ax: u, eq: v } : { ax: v, eq: u };
}
/* substituent slots */
const NEO: Record<string, Slot> = {
  Cl: [1, 'ax'], H1: [1, 'eq'], H2: [2, 'ax'], Ci: [2, 'eq'], H3a: [3, 'ax'], H3b: [3, 'eq'], H4a: [4, 'ax'], H4b: [4, 'eq'], H5: [5, 'ax'], Cm: [5, 'eq'], H6a: [6, 'ax'], H6b: [6, 'eq'],
};
export const MEN_A: Record<string, Slot> = { ...NEO, Cl: [1, 'eq'], H1: [1, 'ax'] };
const flipSlots = (o: Record<string, Slot>): Record<string, Slot> => {
  const r: Record<string, Slot> = {};
  for (const k in o) r[k] = [o[k][0], o[k][1] === 'ax' ? 'eq' : 'ax'];
  return r;
};
const MEN_B = flipSlots(MEN_A);
const LEN: Record<string, number> = { Cl: 1.8, Ci: 1.54, Cm: 1.53, Ox: 1.43 };

/**
 * Build a conformer. alk = [Cα, Cβ] ring carbons becoming the alkene, m = progress (0 sp3 … 1 sp2);
 * gone = substituents leaving (Cl, the removed H) — they are placed separately by the caller.
 */
export let IPR_ROLL = 0; // isopropyl rotamer (deg); chosen per variant to keep clear of the base
export function build(slots: Record<string, Slot>, sgn: number, alk: [number, number] | null, m: number, gone: string[]): Pos {
  const flat: Record<number, number> = {};
  if (alk) alk.forEach((k) => (flat[k] = m));
  const p = ring(sgn, flat);
  const ref = ring(sgn);
  for (const id in slots) {
    if (gone.includes(id)) continue;
    const [k, w] = slots[id];
    const d0 = axEq(ref, k, sgn)[w];
    let d = d0;
    if (alk && alk.includes(k)) {
      const [a, b] = nb(k);
      d = vnorm(vlerp(d0, fill1(p['C' + k], p['C' + a], p['C' + b]), m));
    }
    p[id] = vfrom(p['C' + k], d, LEN[id] ?? 1.09);
  }
  groups(p);
  return p;
}
/** isopropyl and methyl hydrogens; the isopropyl C–H points over the ring, its two methyls outward */
function groups(p: Pos) {
  const inward = (C: Vec3): Vec3 => vnorm([-C[0], 0, -C[2]]);
  const dir = (a: Vec3, b: Vec3) => vnorm([b[0] - a[0], b[1] - a[1], b[2] - a[2]]);
  const dCi = dir(p.C2, p.Ci);
  const ti = tet3(dCi, inward(p.C2), IPR_ROLL);
  p.Hi = vfrom(p.Ci, ti[0], 1.09);
  p.Ci1 = vfrom(p.Ci, ti[1], 1.53);
  p.Ci2 = vfrom(p.Ci, ti[2], 1.53);
  (['Ci1', 'Ci2'] as const).forEach((C) => tet3(dir(p.Ci, p[C]), inward(p.C2), 60).forEach((h, j) => (p['H' + C + (j + 1)] = vfrom(p[C], h, 1.09))));
  tet3(dir(p.C5, p.Cm), inward(p.C5), 60).forEach((h, j) => (p['Hm' + (j + 1)] = vfrom(p.Cm, h, 1.09)));
}
/** ring-flip transition region: flattened ring, every substituent halfway between its two chair directions */
function flipMid(A: Record<string, Slot>, B: Record<string, Slot>): Pos {
  const p = ring(1, { 1: 1, 2: 1, 3: 1, 4: 1, 5: 1, 6: 1 });
  const rA = ring(1);
  const rB = ring(-1);
  for (const id in A) {
    const [k, wa] = A[id];
    const d = vnorm(vlerp(axEq(rA, k, 1)[wa], axEq(rB, k, -1)[B[id][1]], 0.5));
    p[id] = vfrom(p['C' + k], d, LEN[id] ?? 1.09);
  }
  groups(p);
  return p;
}
/** a leaving / transferred atom along its starting slot direction at distance d */
const along = (slots: Record<string, Slot>, sgn: number, id: string, d: number): Vec3 => {
  const ref = ring(sgn);
  const [k, w] = slots[id];
  return vfrom(ref['C' + k], axEq(ref, k, sgn)[w], d);
};
/** ethoxide on the line of the removed H; its ethyl leans outward (away from the ring centre) */
function ethoxide(O: Vec3, out: Vec3, sideIn?: Vec3): Pos {
  const side = sideIn ?? vnorm([O[0], 0, O[2]]);
  const t = tet3(out, side, 0);
  const C = vfrom(O, t[0], 1.43);
  const t2 = tet3(t[0], side, 60);
  const Cx = vfrom(C, t2[0], 1.52);
  const o: Pos = { Ob: O, Cb: C, Cb1: Cx, Hb1: vfrom(C, t2[1], 1.09), Hb2: vfrom(C, t2[2], 1.09) };
  tet3(t2[0], Y, 0).forEach((h, j) => (o['Hb1' + (j + 1)] = vfrom(Cx, h, 1.09)));
  return o;
}

export const ATOMS: AtomDef[] = [
  ...[1, 2, 3, 4, 5, 6].map((k) => ({ id: 'C' + k, el: 'C' })), { id: 'Cl', el: 'Cl' },
  ...['H1', 'H2', 'H3a', 'H3b', 'H4a', 'H4b', 'H5', 'H6a', 'H6b'].map((id) => ({ id, el: 'H' })),
  { id: 'Ci', el: 'C' }, { id: 'Hi', el: 'H' }, { id: 'Ci1', el: 'C' }, { id: 'Ci2', el: 'C' }, ...['Ci1', 'Ci2'].flatMap((C) => [1, 2, 3].map((j) => ({ id: 'H' + C + j, el: 'H' }))),
  { id: 'Cm', el: 'C' }, { id: 'Hm1', el: 'H' }, { id: 'Hm2', el: 'H' }, { id: 'Hm3', el: 'H' },
  { id: 'Ob', el: 'O' }, { id: 'Cb', el: 'C' }, { id: 'Cb1', el: 'C' }, { id: 'Hb1', el: 'H' }, { id: 'Hb2', el: 'H' }, { id: 'Hb11', el: 'H' }, { id: 'Hb12', el: 'H' }, { id: 'Hb13', el: 'H' },
];
const BONDS: BondDef[] = [
  ...[1, 2, 3, 4, 5, 6].map((k) => ({ a: 'C' + k, b: 'C' + ((k % 6) + 1), o: 1 })),
  { a: 'C1', b: 'Cl', o: 1 }, { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C2', b: 'Ci', o: 1 }, { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 },
  { a: 'C4', b: 'H4a', o: 1 }, { a: 'C4', b: 'H4b', o: 1 }, { a: 'C5', b: 'H5', o: 1 }, { a: 'C5', b: 'Cm', o: 1 }, { a: 'C6', b: 'H6a', o: 1 }, { a: 'C6', b: 'H6b', o: 1 },
  { a: 'Ci', b: 'Hi', o: 1 }, { a: 'Ci', b: 'Ci1', o: 1 }, { a: 'Ci', b: 'Ci2', o: 1 }, ...['Ci1', 'Ci2'].flatMap((C) => [1, 2, 3].map((j) => ({ a: C, b: 'H' + C + j, o: 1 }))),
  { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
  { a: 'Ob', b: 'Cb', o: 1 }, { a: 'Cb', b: 'Cb1', o: 1 }, { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, { a: 'Cb1', b: 'Hb11', o: 1 }, { a: 'Cb1', b: 'Hb12', o: 1 }, { a: 'Cb1', b: 'Hb13', o: 1 },
  { a: 'Ob', b: 'H2', o: 0 }, { a: 'Ob', b: 'H6a', o: 0 }, { a: 'Ob', b: 'H6b', o: 0 }, { a: 'C1', b: 'C2', o: 1 },
].filter((b, i, arr) => arr.findIndex((x) => (x.a === b.a && x.b === b.b) || (x.a === b.b && x.b === b.a)) === i);

/** E2 frames for slots / conformer sgn: removes H (on ring carbon kb), forming C1=Ckb */
function e2Frames(slots: Record<string, Slot>, sgn: number, H: string, kb: number, ep0: number, title0: string, text0: string, extra: Partial<Keyframe> = {}, side?: Vec3): Keyframe[] {
  const Cb = 'C' + kb;
  const clAx = along(slots, sgn, 'Cl', 1.0);
  const up = vnorm([clAx[0] - ring(sgn).C1[0], clAx[1] - ring(sgn).C1[1], clAx[2] - ring(sgn).C1[2]]);
  const Hd = vmul(up, -1); // the removed H points anti to Cl
  const H0p = along(slots, sgn, H, 1.09);
  const base = (d: number) => ethoxide(vfrom(H0p, Hd, d), Hd, side);
  const p0 = { ...build(slots, sgn, [1, kb], 0, []), ...base(1.65) };
  const p1 = { ...build(slots, sgn, [1, kb], 0.5, ['Cl', H]), Cl: along(slots, sgn, 'Cl', 2.35), [H]: vfrom(H0p, Hd, 0.32), ...base(1.55) };
  const p2 = { ...build(slots, sgn, [1, kb], 1, ['Cl', H]), Cl: along(slots, sgn, 'Cl', 3.6), [H]: vfrom(H0p, Hd, 0.95), ...base(1.92) };
  const lpH = { obA: { toward: H }, obB: { tet: ['Cb', H] as [string, string], k: 0 as const }, obC: { tet: ['Cb', H] as [string, string], k: 1 as const } };
  return [
    { title: title0, pos: p0, q: { Ob: '−' }, lpSpec: lpH, arrows: ['x1', 'x2', 'x3'], orbs: ['anti'], ep: ep0, text: text0, ...extra },
    {
      title: '过渡态（E2 TS‡）', ts: true, pos: p1, bonds: { ['Ob-' + H]: 0.5, [Cb + '-' + H]: 0.5, ['C1-' + Cb]: 1.5, 'C1-Cl': 0.5 }, lp: { obA: 0.5, ClL4: 0.5 }, lpSpec: lpH, q: { Ob: 'δ−', Cl: 'δ−' }, arrows: ['x1', 'x2', 'x3'], orbs: ['anti'], ep: ep0 + (1 - ep0) * 0.45,
      text: '碱夺取 H、C=C 形成、Cl⁻ 离去协同完成。只有与 Cl 反式共平面（都在直立键上）的 β-H 才能这样反应。',
    },
    {
      title: kb === 2 ? '3-薄荷烯（三取代）+ EtOH + Cl⁻' : '2-薄荷烯（二取代）+ EtOH + Cl⁻', pos: p2, bonds: { ['Ob-' + H]: 1, [Cb + '-' + H]: 0, ['C1-' + Cb]: 2, 'C1-Cl': 0 }, lp: { obA: 0, ClL4: 1 }, lpSpec: { ...lpH, ClL4: { away: 'C1' }, ...lp3Spec('Cl', 'C1', [1, 0, 0]) }, q: { Cl: '−' }, ep: 1,
      text: kb === 2
        ? '失去 C2 上的直立 H，生成更稳定的三取代烯烃（3-薄荷烯，Zaitsev 产物）。'
        : '失去 C6 上与 Cl 反式共平面的 H，生成二取代烯烃（2-薄荷烯）。',
    },
  ];
}

const neoText = '新薄荷基氯：最稳定的椅式中，异丙基与甲基都在平伏键，Cl 恰好在直立键上（向上）。C2 和 C6 上各有一个与 Cl 反式共平面的直立 H（向下），两条消除路径都可行。';
IPR_ROLL = 300;
const NEO_Z: Partial<ReactionBody> = {
  keyframes: e2Frames(NEO, 1, 'H2', 2, 0, '新薄荷基氯 + EtO⁻（Cl 直立）', neoText + '这里 EtO⁻ 进攻 C2 上的 H。', {
    orb: '直立的 C2–H σ 键与直立的 C1–Cl σ* 互相平行（反式共平面），同相重叠最好，E2 很快。',
  }, vnorm([ring(1).C1[0] - ring(1).C3[0], 0, ring(1).C1[2] - ring(1).C3[2]])),
  profile: { points: [{ id: 'R', x: 0, E: 0.4, type: 'R', label: '新薄荷基氯' }, { id: 'TS2', x: 0.45, E: 0.7, type: 'TS', label: 'E2 TS‡' }, { id: 'P', x: 1, E: 0.1, type: 'P', label: '3-薄荷烯' }] },
  arrows: arrows('H2', 'C2'),
};
const NEO_H: Partial<ReactionBody> = {
  keyframes: e2Frames(NEO, 1, 'H6a', 6, 0, '新薄荷基氯 + EtO⁻（Cl 直立）', neoText + '这里 EtO⁻ 进攻 C6 上的直立 H。', {
    orb: '直立的 C6–H σ 键与直立的 C1–Cl σ* 互相平行（反式共平面）。',
  }),
  profile: { points: [{ id: 'R', x: 0, E: 0.4, type: 'R', label: '新薄荷基氯' }, { id: 'TS2', x: 0.45, E: 0.74, type: 'TS', label: 'E2 TS‡' }, { id: 'P', x: 1, E: 0.16, type: 'P', label: '2-薄荷烯' }] },
  arrows: arrows('H6a', 'C6'),
};
/* menthyl chloride: the stable chair has Cl equatorial; ring flip first */
IPR_ROLL = 0;
const menFrames: Keyframe[] = (() => {
  const pA = { ...build(MEN_A, 1, null, 0, []), ...ethoxide(vfrom(along(MEN_B, -1, 'H6b', 1.09), Y, 2.6), Y) };
  const e2 = e2Frames(MEN_B, -1, 'H6b', 6, 0.5, '翻转后的椅式（三个取代基都直立）', '翻转后 Cl 变为直立（向下），但异丙基与甲基也都变成直立，能量高、所占比例很小。C2 上的直立位置被异丙基占据，C2–H 在平伏键上，不能与 Cl 反式共平面；只有 C6 上的直立 H 可以。', {
    orb: '只有 C6–H（直立，向上）与 C1–Cl σ*（直立，向下）平行，所以只能生成 2-薄荷烯。',
  });
  const pB = e2[0].pos!;
  const mid: Pos = { ...flipMid(MEN_A, MEN_B) };
  for (const k of ['Ob', 'Cb', 'Cb1', 'Hb1', 'Hb2', 'Hb11', 'Hb12', 'Hb13']) mid[k] = vlerp(pA[k], pB[k], 0.5);
  return [
    {
      title: '薄荷基氯 + EtO⁻（Cl 平伏）', pos: pA, q: { Ob: '−' }, ep: 0,
      text: '薄荷基氯：最稳定的椅式中三个取代基都在平伏键上，Cl 平伏。此时没有任何 β-H 与 Cl 反式共平面，不能直接发生 E2。',
    },
    {
      title: '环翻转（Ring flip‡）', ts: true, pos: mid, q: { Ob: '−' }, ep: 0.25,
      text: '椅式–椅式翻转经过半椅式过渡态（图中线性插值只作示意）。',
    },
    ...e2,
  ];
})();
const MEN: Partial<ReactionBody> = {
  keyframes: menFrames,
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.3, type: 'R', label: '薄荷基氯（全平伏）' },
      { id: 'TS1', x: 0.25, E: 0.58, type: 'TS', label: '环翻转‡' },
      { id: 'I', x: 0.5, E: 0.5, type: 'I', label: '全直立构象' },
      { id: 'TS2', x: 0.725, E: 0.88, type: 'TS', label: 'E2 TS‡' },
      { id: 'P', x: 1, E: 0.12, type: 'P', label: '2-薄荷烯' },
    ],
  },
  arrows: arrows('H6b', 'C6'),
};
function arrows(H: string, Cb: string) {
  return [
    { id: 'x1', from: { lp: 'obA' }, to: { atom: H }, side: [1, 0, 0] as Vec3 },
    { id: 'x2', from: { bond: [Cb, H] as [string, string] }, to: { bond: ['C1', Cb] as [string, string] }, side: [0, 0, 1] as Vec3, bend: 0.5 },
    { id: 'x3', from: { bond: ['C1', 'Cl'] as [string, string] }, to: { atom: 'Cl' }, side: [1, 0, 0] as Vec3, bend: 0.4 },
  ];
}

const rx: Reaction = {
  id: 'e2',
  module: 'elimination',
  netCharge: -1,
  equation: '新薄荷基氯 / 薄荷基氯 + NaOEt → 3-薄荷烯 / 2-薄荷烯 + EtOH + NaCl',
  view: { target: [0, 0, 0], dir: [0.3, 0.2, 1], dist: 18 },
  atoms: ATOMS,
  bonds: BONDS,
  centers: {},
  lps: [
    ...lp3('Cl', 'C1', [1, 0, 0]), { id: 'ClL4', atom: 'Cl', toward: 'C1', on: 0 },
    { id: 'obA', atom: 'Ob', dir: [0, 1, 0] }, { id: 'obB', atom: 'Ob', away: 'Cb', ang: 70.5, az: 120 }, { id: 'obC', atom: 'Ob', away: 'Cb', ang: 70.5, az: 240 },
  ],
  orbitals: [
    {
      id: 'anti',
      lobes: [{ at: 'C1', away: 'Cl', len: 0.85, w: 0.52, ph: 1 }, { at: 'Cl', away: 'C1', len: 0.7, w: 0.5, ph: -1 }],
      nodes: [{ between: ['C1', 'Cl'], f: 0.45, r: 0.7 }],
    },
  ],
  ...(NEO_Z as Pick<ReactionBody, 'keyframes' | 'profile' | 'arrows'>),
  variantFactor: 'sub',
  variants: { neoZ: NEO_Z, neoH: NEO_H, men: MEN },
  factors: [
    {
      id: 'sub', label: '底物与路径（Substrate / path）', def: 0,
      options: [
        { label: '新薄荷基氯 → 3-薄荷烯（主）', variant: 'neoZ', text: '反应快；约 3/4 为三取代的 3-薄荷烯（Zaitsev，待核实）。' },
        { label: '新薄荷基氯 → 2-薄荷烯（次）', variant: 'neoH', text: '约 1/4 为 2-薄荷烯（待核实）。' },
        { label: '薄荷基氯 → 2-薄荷烯（唯一）', variant: 'men', text: '必须先翻转成三个基团都直立的高能构象，反应慢得多（约慢两个数量级，待核实）；且只能得到 2-薄荷烯——反式共平面要求压倒了 Zaitsev 规则。' },
      ],
    },
    {
      id: 'base', label: '反应条件（Conditions）', def: 0,
      options: [
        { label: 'NaOEt / EtOH（E2，本例）', text: '强碱、较高浓度：双分子消除，速率 = k[RCl][EtO⁻]。' },
        { label: '无强碱、极性溶剂加热（E1）', text: '经碳正离子，不需要反式共平面：薄荷基氯也给出以 3-薄荷烯为主的混合物，并伴随取代与重排。', jump: 'e1' },
      ],
    },
  ],
  caveats: [
    '环己烷骨架用理想椅式（键长、键角为示意）；环翻转画成两种椅式之间的线性插值，实际经过半椅式 / 扭船式。',
    '产物比例与相对速率为教材常见的量级，随温度和溶剂变化（待核实）。',
  ],
};
export default rx;
