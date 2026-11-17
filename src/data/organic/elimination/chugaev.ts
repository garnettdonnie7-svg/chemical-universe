import type { BondDef, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { fill1, tet3, vadd, vdot, vfrom, vlen, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { ATOMS as E2_ATOMS, MEN_A, axEq, build, ring, type Slot } from './e2.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
/* menthyl S-methyl xanthate: the menthyl chair (all substituents equatorial) with O–C(=S)–S–CH3 on C1 (equatorial) */
const SLOTS: Record<string, Slot> = { ...MEN_A, Ox: [1, 'eq'] };
delete SLOTS.Cl;
const RING_ATOMS = E2_ATOMS.filter((a) => !['Cl', 'Ob', 'Cb', 'Cb1', 'Hb1', 'Hb2', 'Hb11', 'Hb12', 'Hb13'].includes(a.id));
const RING_BONDS: BondDef[] = [
  ...[1, 2, 3, 4, 5, 6].map((k) => ({ a: 'C' + k, b: 'C' + ((k % 6) + 1), o: 1 })),
  { a: 'C1', b: 'Ox', o: 1 }, { a: 'C1', b: 'H1', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C2', b: 'Ci', o: 1 }, { a: 'C3', b: 'H3a', o: 1 }, { a: 'C3', b: 'H3b', o: 1 },
  { a: 'C4', b: 'H4a', o: 1 }, { a: 'C4', b: 'H4b', o: 1 }, { a: 'C5', b: 'H5', o: 1 }, { a: 'C5', b: 'Cm', o: 1 }, { a: 'C6', b: 'H6a', o: 1 }, { a: 'C6', b: 'H6b', o: 1 },
  { a: 'Ci', b: 'Hi', o: 1 }, { a: 'Ci', b: 'Ci1', o: 1 }, { a: 'Ci', b: 'Ci2', o: 1 }, ...['Ci1', 'Ci2'].flatMap((C) => [1, 2, 3].map((j) => ({ a: C, b: 'H' + C + j, o: 1 }))),
  { a: 'Cm', b: 'Hm1', o: 1 }, { a: 'Cm', b: 'Hm2', o: 1 }, { a: 'Cm', b: 'Hm3', o: 1 },
];
/** C=S carbon Cx placed between Ox and S (1.34 / 1.65 Å), bent away from the ring; S2–CH3 on Cx */
function xanthate(Ox: Vec3, S: Vec3, dOC: number, dCS: number): Pos {
  const u = vnorm(vsub(S, Ox));
  const d = vlen(vsub(S, Ox));
  const a = (dOC * dOC - dCS * dCS + d * d) / (2 * d);
  const h = Math.sqrt(Math.max(0.05, dOC * dOC - a * a));
  const out = vnorm([Ox[0] + S[0], 0, Ox[2] + S[2]]); // away from the ring centre
  const n = vnorm(vsub(vadd(out, [0, -0.8, 0]), vmul(u, vdot(vadd(out, [0, -0.8, 0]), u))));
  const Cx = vadd(vadd(Ox, vmul(u, a)), vmul(n, h));
  const dS2 = fill1(Cx, Ox, S);
  const S2 = vfrom(Cx, dS2, 1.75);
  const dMe = vnorm(vadd(dS2, vmul(u, 0.6)));
  const Cs = vfrom(S2, dMe, 1.81);
  const o: Pos = { Ox, Cx, S, S2, Cs };
  tet3(dMe, Y, 60).forEach((hh, k) => (o['Hs' + (k + 1)] = vfrom(Cs, hh, 1.09)));
  return o;
}

/** path c6: H on C6 removed → 2-menthene (major); path c2: H2 → 3-menthene (minor) */
function body(path: 'c6' | 'c2'): Partial<ReactionBody> {
  const kb = path === 'c6' ? 6 : 2;
  const ref = ring(1);
  /* the β-H that is syn-clinal and closest to the xanthate oxygen */
  const Ox0 = vfrom(ref.C1, axEq(ref, 1, 1).eq, 1.43);
  const cands = path === 'c6' ? ['H6a'] : ['H2'];
  const pos0 = build(SLOTS, 1, [1, kb], 0, []);
  const H = cands.reduce((b, c) => (vlen(vsub(pos0[c], Ox0)) < vlen(vsub(pos0[b], Ox0)) ? c : b));
  const Cb = 'C' + kb;
  const Hdir = vnorm(vsub(pos0[H], pos0[Cb]));
  const radH = vnorm([pos0[H][0], 0, pos0[H][2]]);
  // S lies 2.55 Å from Ox (O–C=S bite) and 2.2 Å from the β-H, on the side away from the ring
  const eOH = vnorm(vsub(pos0[H], Ox0));
  const dOH = vlen(vsub(pos0[H], Ox0));
  const aS = (2.55 ** 2 - 2.2 ** 2 + dOH ** 2) / (2 * dOH);
  const hS = Math.sqrt(Math.max(0.05, 2.55 ** 2 - aS * aS));
  const pref = vadd(vmul(radH, 1), [0, -0.6, 0]);
  const nS = vnorm(vsub(pref, vmul(eOH, vdot(pref, eOH))));
  const S0 = vadd(vadd(Ox0, vmul(eOH, aS)), vmul(nS, hS));
  const p1 = build(SLOTS, 1, [1, kb], 0.5, ['Ox', H]);
  const OxT = vfrom(ref.C1, axEq(ref, 1, 1).eq, 1.95);
  const HT = vfrom(pos0[Cb], Hdir, 1.38);
  const ST = vadd(HT, vmul(vnorm(vsub(S0, pos0[H])), 1.42));
  const p2 = build(SLOTS, 1, [1, kb], 1, ['Ox', H]);
  const outP = vnorm([Ox0[0], 0, Ox0[2]]);
  const lift: Vec3 = vadd(vmul(outP, 1.2), [0, -2.6, 0]);
  const OxP = vadd(Ox0, lift);
  const SP = vadd(S0, lift);
  const HP = vadd(SP, vmul(vnorm(vsub(pos0[H], S0)), 1.34));
  const c6 = path === 'c6';
  return {
    arrows: [
      { id: 'a1', from: { lp: 'sA' }, to: { atom: H }, side: [0, 1, 0] },
      { id: 'a2', from: { bond: [Cb, H] }, to: { bond: ['C1', Cb] }, side: [0, -1, 0], bend: 0.5 },
      { id: 'a3', from: { bond: ['C1', 'Ox'] }, to: { bond: ['Ox', 'Cx'] }, side: [0, 1, 0], bend: 0.5 },
      { id: 'a4', from: { bond: ['Cx', 'S'] }, to: { atom: 'S' }, side: [0, 1, 0], bend: 0.4 },
    ],
    bonds: [...RING_BONDS, { a: 'Ox', b: 'Cx', o: 1 }, { a: 'Cx', b: 'S', o: 2 }, { a: 'Cx', b: 'S2', o: 1 }, { a: 'S2', b: 'Cs', o: 1 }, { a: 'Cs', b: 'Hs1', o: 1 }, { a: 'Cs', b: 'Hs2', o: 1 }, { a: 'Cs', b: 'Hs3', o: 1 }, { a: 'S', b: H, o: 0 }],
    keyframes: [
      {
        title: '薄荷醇黄原酸甲酯（Xanthate）', pos: { ...pos0, ...xanthate(Ox0, S0, 1.34, 1.65) }, lpSpec: { sA: { toward: H } }, arrows: ['a1', 'a2', 'a3', 'a4'], orbs: ['ring6'], ep: 0,
        text: '醇依次与 NaH、CS₂、CH₃I 作用得到 S-甲基黄原酸酯（图中从它开始）。加热时 C=S 的硫够到同侧（顺式）的 β-H，经六元环过渡态消除。' + (c6 ? '这里是 C6 上的 H。' : '这里是 C2 上的 H。'),
        orb: 'S 的孤对电子、C–H σ 键、C–O σ* 与 C=S π 在六元环中协同相连；与酯热解相同，但 C=S 中的 S 碱性 / 亲核性更强，所需温度低得多。',
      },
      {
        title: '六元环过渡态（Ei TS‡）', ts: true, pos: { ...p1, [H]: HT, ...xanthate(OxT, ST, 1.29, 1.72) }, bonds: { ['S-' + H]: 0.5, [Cb + '-' + H]: 0.5, ['C1-' + Cb]: 1.5, 'C1-Ox': 0.5, 'Ox-Cx': 1.5, 'Cx-S': 1.5 }, lp: { sA: 0.5, sP: 0.5 }, lpSpec: { sA: { toward: H } }, arrows: ['a1', 'a2', 'a3', 'a4'], orbs: ['ring6'], ep: 0.45,
        text: '顺式消除：O 与 H 在 C1–C' + kb + ' 键的同一侧（二面角约 60°，椅式中邻位平伏–平伏或平伏–直立均可）。不经碳正离子，不重排。',
      },
      {
        title: c6 ? '2-薄荷烯（主）+ MeS–C(O)–SH' : '3-薄荷烯（次）+ MeS–C(O)–SH', pos: { ...p2, ...xanthate(OxP, SP, 1.22, 1.75), [H]: HP }, bonds: { ['S-' + H]: 1, [Cb + '-' + H]: 0, ['C1-' + Cb]: 2, 'C1-Ox': 0, 'Ox-Cx': 2, 'Cx-S': 1 }, lp: { sA: 0, sP: 1 }, lpSpec: { sP: { tet: ['Cx', H] as [string, string], k: 0 }, sB: { tet: ['Cx', H] as [string, string], k: 1 } }, ep: 1,
        text: (c6 ? '得到 2-薄荷烯（约 70%，待核实）。' : '得到 3-薄荷烯（约 30%，待核实）。') + '副产物 S-甲基二硫代碳酸 MeS–C(=O)–SH 不稳定，随即分解为 COS 与 CH₃SH。与 E2（薄荷基氯只给 2-薄荷烯）比较：两种方法立体要求不同，产物比例也不同。',
      },
    ],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.4, type: 'R', label: '黄原酸酯' },
        { id: 'TS', x: 0.45, E: c6 ? 0.78 : 0.81, type: 'TS', label: 'Ei TS‡' },
        { id: 'P', x: 1, E: c6 ? 0.22 : 0.18, type: 'P', label: c6 ? '2-薄荷烯' : '3-薄荷烯' },
      ],
    },
  };
}
const B6 = body('c6');

const rx: Reaction = {
  id: 'chugaev',
  module: 'elimination',
  netCharge: 0,
  equation: '薄荷醇 S-甲基黄原酸酯 —约 200 °C→ 2-薄荷烯 + 3-薄荷烯 + COS + CH₃SH',
  view: { target: [0.4, 0.8, 0], dir: [0.3, 0.45, 1], dist: 20 },
  atoms: [...RING_ATOMS, { id: 'Ox', el: 'O' }, { id: 'Cx', el: 'C' }, { id: 'S', el: 'S' }, { id: 'S2', el: 'S' }, { id: 'Cs', el: 'C' }, { id: 'Hs1', el: 'H' }, { id: 'Hs2', el: 'H' }, { id: 'Hs3', el: 'H' }],
  centers: {},
  lps: [
    { id: 'sA', atom: 'S', away: 'Cx', ang: 60, az: 0, ref: 'S2' }, { id: 'sB', atom: 'S', away: 'Cx', ang: 60, az: 180, ref: 'S2' }, { id: 'sP', atom: 'S', away: 'Cx', ang: 90, az: 90, ref: 'S2', on: 0 },
    { id: 'ox1', atom: 'Ox', tet: ['C1', 'Cx'], k: 0 }, { id: 'ox2', atom: 'Ox', tet: ['C1', 'Cx'], k: 1 },
    { id: 's21', atom: 'S2', tet: ['Cx', 'Cs'], k: 0 }, { id: 's22', atom: 'S2', tet: ['Cx', 'Cs'], k: 1 },
  ],
  orbitals: [
    {
      id: 'ring6',
      lobes: [{ at: 'S', away: 'Cx', len: 0.8, w: 0.5, ph: 1 }, { at: 'C1', away: 'Ox', len: 0.7, w: 0.45, ph: 1 }, { at: 'Ox', away: 'C1', len: 0.5, w: 0.35, ph: -1 }],
      nodes: [{ between: ['C1', 'Ox'], f: 0.45, r: 0.6 }],
    },
  ],
  ...(B6 as Pick<ReactionBody, 'arrows' | 'keyframes' | 'profile' | 'bonds'>),
  factors: [
    {
      id: 'path', label: '夺取哪个 β-H（Which β-H）', def: 0,
      options: [
        { label: 'C6–H → 2-薄荷烯（主，本例）', text: 'C6 上两个 H 都与 C1–O 顺错，均可被夺取（图中画直立的那个）。' },
        { label: 'C2–H → 3-薄荷烯（次）', dE: { TS: 0.04, P: -0.04 }, text: 'C2 上只有一个 H，且黄原酸酯基要伸到大体积的异丙基旁边，过渡态较高；生成的三取代烯烃更稳定（示意）。' },
      ],
    },
    {
      id: 'cmp', label: '与 E2 对比（Comparison）', def: 0,
      options: [
        { label: 'Chugaev（顺式，本例）', text: '平伏的 C1–O 可与平伏或直立的邻位 H 顺错，不需要环翻转。' },
        { label: '薄荷基氯 + EtO⁻（反式 E2）', dE: { TS: 0.12 }, text: '需要翻转到全直立构象，速率慢、只得到 2-薄荷烯（示意）。', jump: 'e2' },
      ],
    },
    {
      id: 'temp', label: '温度（Temperature）', def: 0,
      options: [
        { label: '黄原酸酯，约 150–250 °C（本例）', text: '比酯热解温和，适合对酸敏感、易重排的醇脱水。' },
        { label: '乙酸酯，约 400–500 °C', dE: { TS: 0.15 }, text: '同类的六元环顺式消除，但需要高得多的温度（示意）。', jump: 'ester-pyrolysis' },
      ],
    },
  ],
  caveats: [
    '产物比例、反应温度为常见数值（待核实）。',
    '环己烷骨架为理想椅式；黄原酸酯基团的取向是为显示六元环过渡态而选取的构象。',
  ],
};
export default rx;
