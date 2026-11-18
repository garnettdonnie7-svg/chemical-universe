import type { ArrowDef, AtomDef, BondDef, Keyframe, LpDef, LpMode, OrbitalDef, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { bent, tet3, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, addH, lerpPos, relax } from '../helpers.ts';

type Pos = Record<string, Vec3>;
type Path = 'ketone' | 'enone14' | 'luche';
const D2R = Math.PI / 180;

/*
 * Three branches on one builder (chair guess in the xy plane, z up, C1 = carbonyl carbon on +x):
 *  ketone  : cyclohexanone + BH4− → (axial H− delivery) alkoxide + BH3 → MeOH protonates O → cyclohexanol + MeO−
 *  enone14 : 2-cyclohexenone + BH4− → H− to C3 (conjugate) → enolate → MeOH protonates C2 → cyclohexanone
 *  luche   : 2-cyclohexenone + MeOBH3− (formed with CeCl3/MeOH) → H− to C1 → allylic alkoxide → cyclohex-2-en-1-ol
 * Na+ and Ce3+ are omitted (stated in the caveats).
 */
const RING = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'];
function chair(): Pos {
  const p: Pos = {};
  RING.forEach((k, i) => {
    const a = i * 60 * D2R;
    p[k] = [1.45 * Math.cos(a), 1.45 * Math.sin(a), i % 2 ? -0.25 : 0.25];
  });
  p.O = vfrom(p.C1, [1, 0, 0], 1.22);
  return p;
}
const up = (C: Vec3, a: Vec3, b: Vec3): Vec3 => {
  const n = vnorm(vcross(vsub(a, C), vsub(b, C)));
  return n[2] < 0 ? vmul(n, -1) : n;
};

function build(path: Path) {
  const enone = path !== 'ketone';
  const target = path === 'enone14' ? 'C3' : 'C1';
  const hRing: Record<string, string[]> = enone
    ? { C2: ['H2'], C3: ['H3'], C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'], C6: ['H6a', 'H6b'] }
    : { C2: ['H2a', 'H2b'], C3: ['H3a', 'H3b'], C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'], C6: ['H6a', 'H6b'] };
  const ringB = (s: 'R' | 'I' | 'P'): DistC[] => {
    const b: DistC[] = [['C3', 'C4', 1.53], ['C4', 'C5', 1.53], ['C5', 'C6', 1.53], ['C6', 'C1', 1.52]];
    if (!enone) return [...b, ['C1', 'C2', 1.52], ['C2', 'C3', 1.53], ['C1', 'O', s === 'R' ? 1.22 : 1.42]];
    if (path === 'luche') return [...b, ['C1', 'C2', s === 'R' ? 1.47 : 1.5], ['C2', 'C3', 1.34], ['C1', 'O', s === 'R' ? 1.22 : 1.42]];
    /* enone14: R enone, I enolate (C1=C2, C1–O−), P saturated ketone */
    if (s === 'R') return [...b, ['C1', 'C2', 1.47], ['C2', 'C3', 1.34], ['C1', 'O', 1.22]];
    if (s === 'I') return [...b, ['C1', 'C2', 1.36], ['C2', 'C3', 1.51], ['C1', 'O', 1.29]];
    return [...b, ['C1', 'C2', 1.52], ['C2', 'C3', 1.53], ['C1', 'O', 1.22]];
  };
  const memo: Record<string, Vec3> = {};
  const pairs = (b: DistC[]) => b.map(([a, c]) => [a, c] as [string, string]);
  const R = relax(chair(), ringB('R'), { iters: 600 });
  /* attack direction at the target carbon: from the top face, ~107° to the C=O (or ~105° to C3=C2) */
  const n = up(R[target], R[target === 'C1' ? 'C2' : 'C2'], R[target === 'C1' ? 'C6' : 'C4']);
  const away = vnorm(vsub(R[target], R[target === 'C1' ? 'O' : 'C2']));
  const dAtt = bent(vmul(away, -1), n, 107);
  /* pre-pyramidalise the attacked carbon (its heavy neighbours bend away from the incoming H) so relax keeps that configuration */
  const Ig: Pos = { ...R };
  const nbOf = target === 'C1' ? ['C2', 'C6', 'O'] : ['C2', 'C4'];
  nbOf.forEach((k) => (Ig[k] = vadd(R[k], vmul(dAtt, -0.35))));
  const I = relax(Ig, ringB('I'), { iters: 600 });
  const P = relax({ ...I }, ringB('P'), { iters: 600 });
  /* methanol, hydrogen-bonded to O (ketone / luche) or poised under C2 (enone14) from the bottom face */
  const nO = up(R.C1, R.C2, R.C6);
  const uCO = vnorm(vsub(R.O, R.C1));
  const acc = path === 'enone14' ? 'C2' : 'O';
  const wM = path === 'enone14' ? vnorm(vmul(up(R.C2, R.C1, R.C3), -1)) : vnorm(vadd(vmul(uCO, 0.55), vmul(nO, -0.85)));
  const methanol = (Opos: Vec3, dHm: number, toward: Vec3): Pos => {
    const Om = vfrom(Opos, wM, dHm + 0.98);
    const Hm = vfrom(Om, vsub(toward, Om), 0.98);
    const Cm = vfrom(Om, vadd(vmul(wM, 0.4), vnorm(vcross(wM, [0, 1, 0]))), 1.42);
    return { Om, Hm, Cm };
  };
  /* hydride donor: BH4− (B, Hb1..Hb4) or MeO–BH3− (B, Hb1..Hb3, Ob, Cb) */
  const donor = (Hpos: Vec3, dirB: Vec3, planar: boolean): Pos => {
    const B = vfrom(Hpos, dirB, planar ? 3.1 : 1.21);
    const t = tet3(dirB, [0, 1, 0], 15);
    const o: Pos = { B, Hb1: Hpos };
    const sp = (d: Vec3) => (planar ? vnorm(vsub(d, vmul(dirB, vdot(d, dirB)))) : d);
    o.Hb2 = vfrom(B, sp(t[0]), 1.21);
    o.Hb3 = vfrom(B, sp(t[1]), 1.21);
    if (path === 'luche') {
      o.Ob = vfrom(B, sp(t[2]), 1.42);
      o.Cb = vfrom(o.Ob, vadd(sp(t[2]), dirB), 1.42);
    } else o.Hb4 = vfrom(B, sp(t[2]), 1.21);
    return o;
  };
  const F: Pos[] = [];
  /* k0 */
  const Hfar = vfrom(R[target], dAtt, 2.75);
  F[0] = { ...R, ...donor(Hfar, dAtt, false), ...methanol(R[acc], 1.95, R[acc]) };
  /* k2: hydride delivered */
  const HI = vfrom(I[target], dAtt, 1.1);
  F[2] = { ...I, ...donor(HI, dAtt, true), ...methanol(I[acc], path === 'enone14' ? 2.05 : 1.75, I[acc]) };
  /* k4: protonated; MeO− slightly retreats */
  F[4] = { ...P, ...donor(vfrom(P[target], dAtt, 1.1), dAtt, true), ...methanol(P[acc], 2.0, P[acc]) };
  F[4].Hm = vfrom(P[acc], vsub(vfrom(P[acc], wM, 1), P[acc]), path === 'enone14' ? 1.1 : 0.97);
  /* hydrogens on ring / methyls */
  const hsFor = (k: number): Record<string, string[]> => {
    const h: Record<string, string[]> = { ...hRing, Cm: ['Hc1', 'Hc2', 'Hc3'] };
    if (path === 'luche') h.Cb = ['Hd1', 'Hd2', 'Hd3'];
    if (k >= 2) h[target] = [...(h[target] ?? []), 'Hb1'];
    if (path === 'enone14' && k >= 4) h.C2 = ['H2', 'Hm'];
    return h;
  };
  const heavyB = (k: number): [string, string][] => {
    const s = k === 0 ? 'R' : k === 2 ? 'I' : 'P';
    const b = pairs(ringB(s as 'R' | 'I' | 'P'));
    b.push(['Om', 'Cm']);
    if (path === 'luche') b.push(['Ob', 'Cb']);
    return b;
  };
  for (const k of [0, 2, 4]) {
    if (k === 2) memo.Hb1 = dAtt;
    if (k === 4 && path === 'enone14') memo.Hm = vmul(wM, 1);
    const keep = { Hb1: F[k].Hb1, Hm: F[k].Hm };
    const withH = addH(F[k], heavyB(k), hsFor(k), memo);
    F[k] = { ...withH, Hb1: k >= 2 ? withH.Hb1 : keep.Hb1, Hm: path === 'enone14' && k >= 4 ? withH.Hm : keep.Hm };
  }
  /* transition states: midpoints, the moving H placed on its axis */
  F[1] = lerpPos(F[0], F[2], 0.5);
  {
    /* TS: re-aim along ~107° to the (partly pyramidal) acceptor in this frame */
    const T = F[1];
    const nT = up(T[target], T.C2, T[target === 'C1' ? 'C6' : 'C4']);
    const aT = vnorm(vsub(T[target], T[target === 'C1' ? 'O' : 'C2']));
    const dT = bent(vmul(aT, -1), nT, 107);
    const sh = vsub(vfrom(T[target], dT, 2.85), T.B);
    for (const k of ['B', 'Hb2', 'Hb3', 'Hb4', 'Ob', 'Cb', 'Hd1', 'Hd2', 'Hd3']) if (T[k]) T[k] = vadd(T[k], sh);
    T.Hb1 = vfrom(T[target], dT, 1.5);
  }
  F[3] = lerpPos(F[2], F[4], 0.5);
  F[3].Hm = vlerp(F[3][acc], F[3].Om, 0.5);
  return F;
}

/* ---------- topology per branch ---------- */
function body(path: Path): Omit<ReactionBody, 'view'> & { view: ReactionBody['view'] } {
  const F = build(path);
  const enone = path !== 'ketone';
  const target = path === 'enone14' ? 'C3' : 'C1';
  const ringH = enone ? ['H2', 'H3', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b'] : ['H2a', 'H2b', 'H3a', 'H3b', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b'];
  const atoms: AtomDef[] = [
    ...RING.map((id) => ({ id, el: 'C' })), { id: 'O', el: 'O' }, ...ringH.map((id) => ({ id, el: 'H' })),
    { id: 'B', el: 'B' }, ...['Hb1', 'Hb2', 'Hb3', ...(path === 'luche' ? [] : ['Hb4'])].map((id) => ({ id, el: 'H' })),
    ...(path === 'luche' ? [{ id: 'Ob', el: 'O' }, { id: 'Cb', el: 'C' }, ...['Hd1', 'Hd2', 'Hd3'].map((id) => ({ id, el: 'H' }))] : []),
    { id: 'Om', el: 'O' }, { id: 'Hm', el: 'H' }, { id: 'Cm', el: 'C' }, ...['Hc1', 'Hc2', 'Hc3'].map((id) => ({ id, el: 'H' })),
  ];
  const ringBonds: BondDef[] = [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: enone ? 2 : 1, ref: 'C5' }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
    { a: 'C1', b: 'O', o: 2 },
  ];
  const hb = (C: string, ids: string[]) => ids.map((h) => ({ a: C, b: h, o: 1 }));
  const bonds: BondDef[] = [
    ...ringBonds,
    ...(enone ? [...hb('C2', ['H2']), ...hb('C3', ['H3'])] : [...hb('C2', ['H2a', 'H2b']), ...hb('C3', ['H3a', 'H3b'])]),
    ...hb('C4', ['H4a', 'H4b']), ...hb('C5', ['H5a', 'H5b']), ...hb('C6', ['H6a', 'H6b']),
    ...hb('B', ['Hb1', 'Hb2', 'Hb3', ...(path === 'luche' ? [] : ['Hb4'])]),
    ...(path === 'luche' ? [{ a: 'B', b: 'Ob', o: 1 }, { a: 'Ob', b: 'Cb', o: 1 }, ...hb('Cb', ['Hd1', 'Hd2', 'Hd3'])] : []),
    { a: 'Om', b: 'Hm', o: 1 }, { a: 'Om', b: 'Cm', o: 1 }, ...hb('Cm', ['Hc1', 'Hc2', 'Hc3']),
    { a: target, b: 'Hb1', o: 0 }, { a: path === 'enone14' ? 'C2' : 'O', b: 'Hm', o: 0 },
  ];
  const lps: LpDef[] = [
    { id: 'o1', atom: 'O', away: 'C1', ang: 60, az: 90, ref: 'C2' }, { id: 'o2', atom: 'O', away: 'C1', ang: 60, az: 270, ref: 'C2' },
    { id: 'o3', atom: 'O', away: 'C1', ang: 0, on: 0 },
    { id: 'om1', atom: 'Om', tet: ['Cm', 'Hm'], k: 0 }, { id: 'om2', atom: 'Om', tet: ['Cm', 'Hm'], k: 1 }, { id: 'om3', atom: 'Om', toward: 'Hm', on: 0 },
    ...(path === 'luche' ? [{ id: 'ob1', atom: 'Ob', tet: ['B', 'Cb'] as [string, string], k: 0 as const }, { id: 'ob2', atom: 'Ob', tet: ['B', 'Cb'] as [string, string], k: 1 as const }] : []),
  ];
  const arrows: ArrowDef[] = [
    { id: 'h1', from: { bond: ['B', 'Hb1'] }, to: { bond: [target, 'Hb1'] }, side: [0, 0, 1], bend: 0.45 },
    path === 'enone14'
      ? { id: 'h2', from: { bond: ['C2', 'C3'] }, to: { bond: ['C1', 'C2'] }, side: [0, 0, 1], bend: 0.45 }
      : { id: 'h2', from: { bond: ['C1', 'O'] }, to: { atom: 'O' }, side: [0, 0, 1], bend: 0.45 },
    ...(path === 'enone14' ? [{ id: 'h3', from: { bond: ['C1', 'O'] }, to: { atom: 'O' }, side: [0, 0, 1], bend: 0.45 } as ArrowDef] : []),
    ...(path === 'enone14'
      ? [
          { id: 'p1', from: { bond: ['C1', 'C2'] }, to: { bond: ['C2', 'Hm'] }, side: [0, 0, -1], bend: 0.45 } as ArrowDef,
          { id: 'p2', from: { lp: 'o3' }, to: { bond: ['C1', 'O'] }, side: [1, 0, 0] } as ArrowDef,
        ]
      : [{ id: 'p1', from: { lp: 'o3' }, to: { bond: ['O', 'Hm'] }, side: [0, 0, -1] } as ArrowDef]),
    { id: 'p3', from: { bond: ['Om', 'Hm'] }, to: { atom: 'Om' }, side: [0, 0, -1], bend: 0.45 },
  ];
  const A1 = path === 'enone14' ? ['h1', 'h2', 'h3'] : ['h1', 'h2'];
  const A2 = path === 'enone14' ? ['p1', 'p2', 'p3'] : ['p1', 'p3'];
  /* LUMO pictures (qualitative) */
  const orbitals: OrbitalDef[] = [
    path === 'ketone' || path === 'luche'
      ? {
          id: 'lumo',
          lobes: [
            { between: ['B', 'Hb1'], w: 0.42, ph: 1 }, { at: 'C1', toward: 'Hb1', len: 1.0, w: 0.58, ph: 1 }, { at: 'C1', away: 'Hb1', len: 0.8, w: 0.5, ph: -1 },
            { at: 'O', par: ['C1', 'Hb1'], len: 0.65, w: 0.44, ph: -1 }, { at: 'O', par: ['Hb1', 'C1'], len: 0.65, w: 0.44, ph: 1 },
          ],
          nodes: [{ between: ['C1', 'O'], f: 0.45, r: 0.45 }],
        }
      : {
          id: 'lumo',
          lobes: [
            { between: ['B', 'Hb1'], w: 0.42, ph: 1 }, { at: 'C3', toward: 'Hb1', len: 1.05, w: 0.6, ph: 1 }, { at: 'C3', away: 'Hb1', len: 0.85, w: 0.52, ph: -1 },
            { at: 'C2', par: ['C3', 'Hb1'], len: 0.5, w: 0.34, ph: -1 }, { at: 'C2', par: ['Hb1', 'C3'], len: 0.5, w: 0.34, ph: 1 },
            { at: 'C1', par: ['C3', 'Hb1'], len: 0.7, w: 0.42, ph: -1 }, { at: 'C1', par: ['Hb1', 'C3'], len: 0.7, w: 0.42, ph: 1 },
            { at: 'O', par: ['C3', 'Hb1'], len: 0.55, w: 0.38, ph: 1 }, { at: 'O', par: ['Hb1', 'C3'], len: 0.55, w: 0.38, ph: -1 },
          ],
        },
  ];
  const donorName = path === 'luche' ? 'MeOBH₃⁻' : 'BH₄⁻';
  const sub = enone ? '2-环己烯酮' : '环己酮';
  const prod = path === 'ketone' ? '环己醇' : path === 'luche' ? '环己-2-烯-1-醇' : '环己酮';
  const LP_I: Record<string, LpMode> = path === 'enone14'
    ? { o1: { away: 'C1', ang: 60, az: 90, ref: 'C2' }, o2: { away: 'C1', ang: 60, az: 270, ref: 'C2' }, o3: { away: 'C1', ang: 0 } }
    : { o1: { away: 'C1', ang: 70.5, az: 0, ref: target === 'C1' ? 'Hb1' : 'C2' }, o2: { away: 'C1', ang: 70.5, az: 120, ref: 'Hb1' }, o3: { away: 'C1', ang: 70.5, az: 240, ref: 'Hb1' } };
  const LP_P: Record<string, LpMode> = path === 'enone14'
    ? { o1: { away: 'C1', ang: 60, az: 90, ref: 'C2' }, o2: { away: 'C1', ang: 60, az: 270, ref: 'C2' }, om1: { away: 'Cm', ang: 70.5, az: 0 }, om2: { away: 'Cm', ang: 70.5, az: 120 }, om3: { away: 'Cm', ang: 70.5, az: 240 } }
    : { o1: { tet: ['C1', 'Hm'], k: 0 }, o2: { tet: ['C1', 'Hm'], k: 1 }, om1: { away: 'Cm', ang: 70.5, az: 0 }, om2: { away: 'Cm', ang: 70.5, az: 120 }, om3: { away: 'Cm', ang: 70.5, az: 240 } };
  const qR = path === 'luche' ? { B: '−' } : { B: '−' };
  const keyframes: Keyframe[] = [
    {
      title: `${sub} + ${donorName}（MeOH 中）`, pos: F[0], q: qR, arrows: A1, orbs: ['lumo'], ep: 0,
      text: path === 'ketone'
        ? 'BH₄⁻ 的 B–H 键是负氢（H⁻）来源。甲醇的 O–H 与羰基 O 形成氢键，使 C=O 更缺电子；负氢沿 Bürgi–Dunitz 角（约 107°）从直立方向进攻羰基碳。'
        : path === 'luche'
          ? 'CeCl₃ 催化 BH₄⁻ 的甲醇解，生成烷氧基硼氢化物（这里用 MeOBH₃⁻ 代表），它是较“硬”的负氢供体；Ce³⁺ 还与甲醇 / 羰基 O 配位（图中省略）。负氢进攻 C1（1,2-加成）。'
          : 'BH₄⁻ 是较“软”的负氢供体：没有 Ce³⁺ 时，它对 2-环己烯酮相当大比例地进行 1,4-（共轭）还原，负氢加到 β-碳 C3 上。',
      orb: path === 'enone14'
        ? '烯酮 LUMO（定性示意）：β-碳 C3 的系数最大，C1 次之。软的负氢供体受轨道控制，进攻 LUMO 系数最大的 C3。'
        : 'B–H σ（HOMO）与 C=O π*（LUMO）重叠：π* 在 C 上的瓣较大，所以负氢加到 C 上；沿约 107° 进攻可避开 O 的孤对电子并与 π* 最好重叠（定性示意）。',
    },
    {
      title: '过渡态 1（TS1‡，负氢转移，决速）', ts: true, pos: F[1],
      bonds: path === 'enone14' ? { 'B-Hb1': 0.5, 'C3-Hb1': 0.5, 'C2-C3': 1.5, 'C1-C2': 1.5, 'C1-O': 1.5 } : { 'B-Hb1': 0.5, [`${target}-Hb1`]: 0.5, 'C1-O': 1.5 },
      lp: { o3: 0.5 }, q: { B: 'δ−', O: 'δ−' }, arrows: A1, orbs: ['lumo'], ep: 0.22,
      text: path === 'enone14' ? '负氢加到 C3，电子经 C2=C1 推到 O 上，生成烯醇负离子（烯醇盐）。' : 'B–H 键断裂、C–H 键形成，C=O 的 π 电子流向 O，C1 从平面三角形变为四面体。',
    },
    {
      title: path === 'enone14' ? '烯醇负离子（Enolate）+ BH₃' : '醇盐（Alkoxide）+ BH₃', pos: F[2],
      bonds: path === 'enone14' ? { 'B-Hb1': 0, 'C3-Hb1': 1, 'C2-C3': 1, 'C1-C2': 2, 'C1-O': 1 } : { 'B-Hb1': 0, [`${target}-Hb1`]: 1, 'C1-O': 1 },
      lp: { o3: 1 }, lpSpec: LP_I, q: { O: '−' }, exceptions: { B: 'electron-deficient' }, arrows: A2, ep: 0.48,
      text: path === 'enone14'
        ? '负电荷离域在 O 和 C2 上。甲醇从 C2 质子化（也可先 O-质子化成烯醇再互变），得到饱和酮；它会被 NaBH₄ 继续还原为环己醇，所以产物混杂。'
        : '烷氧负离子被甲醇质子化。生成的 BH₃ 与 MeO⁻ 结合成 MeOBH₃⁻，可继续供负氢：1 mol NaBH₄ 理论上可还原 4 mol 酮。',
    },
    {
      title: '过渡态 2（TS2‡，质子转移）', ts: true, pos: F[3],
      bonds: path === 'enone14' ? { 'C2-Hm': 0.5, 'Om-Hm': 0.5, 'C1-C2': 1.5, 'C1-O': 1.5 } : { 'O-Hm': 0.5, 'Om-Hm': 0.5 },
      lp: { o3: 0.5, om3: 0.5 }, lpSpec: LP_I, q: { O: 'δ−', Om: 'δ−' }, exceptions: { B: 'electron-deficient' }, arrows: A2, ep: 0.62,
      text: path === 'enone14' ? '甲醇的质子加到 C2，O 上的负电荷回到 C=O。' : '快速的质子转移。',
    },
    {
      title: `${prod} + MeO⁻ + ${path === 'luche' ? 'MeOBH₂' : 'BH₃'}`, pos: F[4],
      bonds: path === 'enone14' ? { 'C2-Hm': 1, 'Om-Hm': 0, 'C1-C2': 1, 'C1-O': 2 } : { 'O-Hm': 1, 'Om-Hm': 0 },
      lp: { o3: 0, om3: 1 }, lpSpec: LP_P, q: { Om: '−' }, exceptions: { B: 'electron-deficient' }, ep: 1,
      text: path === 'ketone'
        ? '得到环己醇。NaBH₄ 温和、可在质子性溶剂中使用；它还原醛、酮，但一般不还原酯、酰胺和羧酸。'
        : path === 'luche'
          ? '得到烯丙醇（1,2-还原产物），C=C 保留。Luche 条件下 1,2-选择性很高，且对酮比对醛更有利（醛在甲醇中形成缩醛而被保护）。'
          : '1,4-还原得到饱和酮；它会被继续还原为环己醇，所以单用 NaBH₄ 还原烯酮常得到烯丙醇与饱和醇的混合物。',
    },
  ];
  return {
    equation: path === 'ketone'
      ? '环己酮 + NaBH₄ / MeOH → 环己醇（图中：BH₄⁻ 供负氢，MeOH 质子化醇盐）'
      : path === 'luche'
        ? '2-环己烯酮 + NaBH₄ / CeCl₃ / MeOH → 环己-2-烯-1-醇（Luche，1,2-还原；图中用 MeOBH₃⁻ 代表烷氧基硼氢化物）'
        : '2-环己烯酮 + NaBH₄ / MeOH → 1,4-还原 → 环己酮（→ 环己醇）',
    netCharge: -1,
    view: { target: [0.6, 0.2, 0.6], dir: [0.35, -0.75, 0.55], dist: 16 },
    atoms, bonds, lps, orbitals, arrows, keyframes,
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.55, type: 'R', label: `${sub} + ${donorName}` },
        { id: 'TS1', x: 0.22, E: 0.85, type: 'TS', label: 'TS1‡（负氢转移，决速）' },
        { id: 'I1', x: 0.48, E: 0.35, type: 'I', label: path === 'enone14' ? '烯醇负离子' : '醇盐' },
        { id: 'TS2', x: 0.62, E: path === 'enone14' ? 0.5 : 0.42, type: 'TS', label: 'TS2‡' },
        { id: 'P', x: 1, E: path === 'enone14' ? 0.2 : 0.15, type: 'P', label: prod },
      ],
    },
    caveats: [
      'Na⁺ 抗衡离子未画出；溶剂甲醇只画出参与质子转移的一个分子。',
      ...(path === 'luche' ? ['Ce³⁺ 的配位作用只在说明中描述，图中用 MeOBH₃⁻ 代表 CeCl₃ / MeOH 中生成的烷氧基硼氢化物。'] : []),
      '硼的产物在说明中简化处理（BH₃ 实际与 MeO⁻ / 溶剂结合）。',
    ],
  };
}

const KET = body('ketone');
const rx: Reaction = {
  id: 'nabh4',
  module: 'reduction',
  ...KET,
  factors: [
    {
      id: 'path', label: '底物与条件（Substrate / conditions）', def: 0,
      options: [
        { label: '环己酮 + NaBH₄（本例）', variant: '', text: '负氢加到羰基碳上，得到环己醇。' },
        { label: '2-环己烯酮 + NaBH₄', variant: 'enone14', text: '较软的 BH₄⁻ 有相当比例进行 1,4-还原（加到 C3），得到饱和酮并可被继续还原：产物混杂。' },
        { label: '2-环己烯酮 + NaBH₄ / CeCl₃（Luche）', variant: 'luche', text: 'CeCl₃ / MeOH 使硼氢化物变“硬”、并活化羰基 O，几乎只发生 1,2-还原，得到烯丙醇（软硬酸碱的解释为定性说法）。' },
      ],
    },
    {
      id: 'solv', label: '溶剂（Solvent）', def: 0,
      options: [
        { label: 'MeOH / EtOH（本例）', text: '质子性溶剂通过氢键活化羰基，并质子化醇盐。' },
        { label: 'iPrOH', dE: { TS1: 0.08 }, text: '较慢，溶剂本身与 NaBH₄ 的反应也更慢（示意）。' },
        { label: 'THF（非质子）', dE: { TS1: 0.2 }, text: '没有质子性溶剂的活化，NaBH₄ 还原酮很慢（示意）。' },
      ],
    },
    {
      id: 'chemo', label: '化学选择性（Chemoselectivity）', def: 0,
      options: [
        { label: '醛、酮（本例）', text: 'NaBH₄ 很快还原醛和酮。' },
        { label: '酯、酰胺', dE: { TS1: 0.3 }, text: '羰基被 OR / NR₂ 的给电子共轭钝化，NaBH₄ 通常不还原；需要更强的 LiAlH₄（示意）。', jump: 'lialh4' },
        { label: '取代环己酮的面选择性', text: '小的负氢试剂倾向直立进攻，得到平伏 OH；大位阻试剂相反。', jump: 'stereoselective-hydride' },
      ],
    },
  ],
  variantFactor: 'path',
  variants: { enone14: body('enone14'), luche: body('luche') },
};
export default rx;
