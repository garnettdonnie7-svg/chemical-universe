import type { LpMode, Reaction, Vec3 } from '../../../engine/types.ts';
import { fill1, fill2, tet3, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
/*
 * Simplified oxazaborolidine (five-membered ring Br–Nr–Ca–Cb–Or in the xz plane, B–Me, N–Me; the prolinol-derived
 * bicyclic and the CPh2 group are drawn as CH2 groups) + BH3 (Bb) + acetophenone. BH3 binds the ring N on the
 * +y face; the ketone O binds the ring B on the same face, with the large phenyl pointing away from the catalyst;
 * the B–H hydride (Hx) is delivered through a six-membered chair-like TS Bb–Hx···C7=O–Br–Nr. The arrangement drawn
 * gives (R)-1-phenylethanol, the product of (S)-Me-CBS.
 */
const Y: Vec3 = [0, 1, 0];
const ring: Pos = {};
const RN = ['Br', 'Nr', 'Ca', 'Cb', 'Or'];
RN.forEach((k, i) => {
  const t = ((90 + 72 * i) * Math.PI) / 180;
  ring[k] = [1.23 * Math.cos(t), 0, 1.23 * Math.sin(t) - 1.23];
});
const exo = (k: string) => fill1(ring[k], ...RN.filter((x) => x !== k && vsub(ring[x], ring[k]).reduce((s, v) => s + v * v, 0) < 1.6 * 1.6).map((x) => ring[x]));
/* ring hydrogens / methyls */
const ringH = (): Pos => {
  const o: Pos = {};
  for (const C of ['Ca', 'Cb']) {
    const nb = RN.filter((x) => x !== C && Math.hypot(...vsub(ring[x], ring[C])) < 1.6);
    const [a, b] = fill2(ring[C], ring[nb[0]], ring[nb[1]]);
    o['H' + C.toLowerCase() + '1'] = vfrom(ring[C], a, 1.09);
    o['H' + C.toLowerCase() + '2'] = vfrom(ring[C], b, 1.09);
  }
  return o;
};
const last: Record<string, Vec3[]> = {};
const ROLL0: Record<string, number> = { b: 60, n: 60 };
function methyl(key: string, C: Vec3, from: Vec3, ids: string[]): Pos {
  const d = vnorm(vsub(C, from));
  let best = tet3(d, Y, ROLL0[key] ?? 0);
  if (last[key]) {
    let bs = -Infinity;
    for (let r = 0; r < 120; r += 5) {
      const t = tet3(d, Y, r);
      const sc = t.reduce((s, x, i) => s + vdot(x, last[key][i]), 0);
      if (sc > bs) [bs, best] = [sc, t];
    }
  }
  last[key] = best;
  return Object.fromEntries(ids.map((h, i) => [h, vfrom(C, best[i], 1.09)]));
}
function phenyl(C7: Vec3, dPh: Vec3, inPlane: Vec3): Pos {
  const u = vnorm(dPh);
  const n = vnorm(vcross(u, inPlane));
  const w = vnorm(vcross(n, u));
  const C1 = vfrom(C7, u, 1.49);
  const cen = vfrom(C1, u, 1.39);
  const p: Pos = { C1 };
  for (let k = 2; k <= 6; k++) {
    const a = ((k - 1) * 60 * Math.PI) / 180;
    const d = vnorm(vadd(vmul(u, -Math.cos(a)), vmul(w, Math.sin(a))));
    p['C' + k] = vfrom(cen, d, 1.39);
    p['H' + k] = vfrom(cen, d, 2.47);
  }
  return p;
}
/* catalyst frame (B tetrahedral when tet = true: Me tilts to −y) */
function catalyst(tetB: boolean, tetN: boolean): Pos {
  const eB = exo('Br');
  const eN = exo('Nr');
  const dBm = tetB ? vnorm(vadd(vmul(eB, 0.9), vmul(Y, -0.6))) : eB;
  const dNm = tetN ? vnorm(vadd(vmul(eN, 0.6), vmul(Y, -0.8))) : vnorm(vadd(eN, vmul(Y, -0.5)));
  const Cbm = vfrom(ring.Br, dBm, 1.58);
  const Cnm = vfrom(ring.Nr, dNm, 1.47);
  return { ...ring, ...ringH(), Cbm, Cnm, ...methyl('b', Cbm, ring.Br, ['Hbm1', 'Hbm2', 'Hbm3']), ...methyl('n', Cnm, ring.Nr, ['Hnm1', 'Hnm2', 'Hnm3']) };
}
/* BH3 on the +y face of N; Hx is the hydride that will be delivered */
const dNB = vnorm(vadd(vmul(exo('Nr'), 1.2), Y));
function borane(dist: number, aimAt: Vec3 | null, hx: number): Pos {
  const Bb = vfrom(ring.Nr, dNB, dist);
  const t = tet3(vmul(dNB, 1), [1, 0, 0], 0);
  let dirs = t;
  if (aimAt) {
    let best = t;
    let bs = -Infinity;
    for (let r = 0; r < 360; r += 5) {
      const tt = tet3(dNB, [1, 0, 0], r);
      const sc = vdot(tt[0], vnorm(vsub(aimAt, Bb)));
      if (sc > bs) [bs, best] = [sc, tt];
    }
    dirs = best;
  }
  const o: Pos = { Bb };
  const flat = (d: Vec3) => (dist > 2.5 ? vnorm(vsub(d, vmul(dNB, vdot(d, dNB)))) : d);
  o.Hx = vfrom(Bb, flat(dirs[0]), hx);
  o.Hy1 = vfrom(Bb, flat(dirs[1]), 1.2);
  o.Hy2 = vfrom(Bb, flat(dirs[2]), 1.2);
  return o;
}
/* ketone on the ring B (+y face): O above B, C7 leaning over toward Bb; plane ⟂ to C7→Bb */
const dBO = vnorm(vadd(vmul(exo('Br'), 1.0), Y));
const BbI = vfrom(ring.Nr, dNB, 1.62);
function ketone(oDist: number, sp3: number, phSign: number): Pos {
  const O = vfrom(ring.Br, dBO, oDist);
  const C7 = vfrom(O, vnorm([-0.3 - 0.15 * sp3, 1, 0.2]), sp3 ? 1.42 : 1.23 + 0.09 * Math.min(1, sp3 * 2));
  const n = vnorm(vsub(BbI, C7));
  const back = vnorm(vsub(O, C7));
  const side = vnorm(vcross(n, back));
  /* planar directions (sp2) and tetrahedral ones (sp3: the H takes the slot facing Bb) */
  const pA = vnorm(vadd(vmul(back, -0.5), vmul(side, 0.866)));
  const pB = vnorm(vadd(vmul(back, -0.5), vmul(side, -0.866)));
  const t = tet3(vmul(back, -1), n, 0);
  const slotH = t.reduce((b, d) => (vdot(d, n) > vdot(b, n) ? d : b));
  const others = t.filter((d) => d !== slotH);
  const [tA, tB] = vdot(others[0], side) > 0 ? [others[0], others[1]] : [others[1], others[0]];
  const dA = vnorm(vlerp(pA, tA, sp3));
  const dB = vnorm(vlerp(pB, tB, sp3));
  const [dPh, dMe] = phSign > 0 ? [dA, dB] : [dB, dA];
  const C8 = vfrom(C7, dMe, 1.51);
  return { O, C7, C8, ...methyl('k', C8, C7, ['Hk1', 'Hk2', 'Hk3']), ...phenyl(C7, dPh, n) };
}
/* choose the phenyl side that gives (R) at C7 in the product (CIP: O > Ph > Me > H; R ⇔ det(v1, v2, v3) < 0) */
const PH = (() => {
  const k = ketone(1.5, 1, 1);
  const H = vfrom(k.C7, vnorm(vsub(BbI, k.C7)), 1.1);
  void H;
  const det = vdot(vsub(k.O, k.C7), vcross(vsub(k.C1, k.C7), vsub(k.C8, k.C7)));
  return det < 0 ? 1 : -1;
})();
const F: Pos[] = [];
/* k0: catalyst + free BH3 + free ketone (above) */
const lift = (p: Pos, d: Vec3): Pos => Object.fromEntries(Object.entries(p).map(([k, v]) => [k, vadd(v, d)]));
F[0] = { ...catalyst(false, false), ...borane(3.4, null, 1.2), ...lift(ketone(1.55, 0, PH), [1.4, 2.2, 1.2]) };
F[2] = { ...catalyst(false, true), ...borane(1.62, null, 1.2), ...lift(ketone(1.55, 0, PH), [1.0, 1.6, 0.9]) };
F[1] = { ...catalyst(false, true), ...borane(2.4, null, 1.2), ...lift(ketone(1.55, 0, PH), [1.2, 1.9, 1.05]) };
/* k4: ternary complex (O–B bonded); Hx rotated toward C7 */
const K4 = ketone(1.55, 0, PH);
F[4] = { ...catalyst(true, true), ...borane(1.62, K4.C7, 1.2), ...K4 };
F[3] = { ...catalyst(true, true), ...borane(1.62, null, 1.2), ...lift(ketone(1.55, 0, PH), [0.5, 0.8, 0.45]) };
/* k6: product alkoxyborane; Hx on C7 */
const K6 = ketone(1.5, 1, PH);
F[6] = { ...catalyst(true, true), ...borane(1.62, K6.C7, 1.2), ...K6 };
F[6].Hx = vfrom(K6.C7, fill1(K6.C7, K6.O, K6.C1, K6.C8), 1.1);
{
  const t = tet3(dNB, [1, 0, 0], 0);
  void t;
}
const K5 = ketone(1.52, 0.5, PH);
F[5] = { ...catalyst(true, true), ...borane(1.62, K5.C7, 1.2), ...K5 };
{
  const P = vfrom(K5.C7, fill1(K5.C7, K5.O, K5.C1, K5.C8), 1.42);
  F[5].Hx = vlerp(vfrom(F[5].Bb, vsub(P, F[5].Bb), 1.3), P, 0.5);
}
for (const k of [1, 3]) Object.assign(F[k], methyl('k', F[k].C8, F[k].C7, ['Hk1', 'Hk2', 'Hk3']));

const RINGB = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'];
const LPO: Record<string, LpMode> = { ok1: { tet: ['C7', 'Br'], k: 0 } };
const rx: Reaction = {
  id: 'cbs',
  module: 'reduction',
  netCharge: 0,
  equation: '苯乙酮 + BH₃·THF →（(S)-Me-CBS 催化）(R)-1-苯乙醇（图中催化剂骨架为简化模型）',
  view: { target: [-0.6, 1.2, 0.2], dir: [-0.25, 0.85, 0.47], dist: 18 },
  atoms: [
    { id: 'Br', el: 'B' }, { id: 'Nr', el: 'N' }, { id: 'Ca', el: 'C' }, { id: 'Cb', el: 'C' }, { id: 'Or', el: 'O' },
    ...['Hca1', 'Hca2', 'Hcb1', 'Hcb2'].map((id) => ({ id, el: 'H' })),
    { id: 'Cbm', el: 'C' }, { id: 'Cnm', el: 'C' }, ...['Hbm1', 'Hbm2', 'Hbm3', 'Hnm1', 'Hnm2', 'Hnm3'].map((id) => ({ id, el: 'H' })),
    { id: 'Bb', el: 'B' }, { id: 'Hx', el: 'H' }, { id: 'Hy1', el: 'H' }, { id: 'Hy2', el: 'H' },
    { id: 'O', el: 'O' }, { id: 'C7', el: 'C' }, { id: 'C8', el: 'C' }, ...['Hk1', 'Hk2', 'Hk3'].map((id) => ({ id, el: 'H' })),
    ...RINGB.map((id) => ({ id, el: 'C' })), ...['H2', 'H3', 'H4', 'H5', 'H6'].map((id) => ({ id, el: 'H' })),
  ],
  bonds: [
    { a: 'Br', b: 'Nr', o: 1 }, { a: 'Nr', b: 'Ca', o: 1 }, { a: 'Ca', b: 'Cb', o: 1 }, { a: 'Cb', b: 'Or', o: 1 }, { a: 'Or', b: 'Br', o: 1 },
    { a: 'Ca', b: 'Hca1', o: 1 }, { a: 'Ca', b: 'Hca2', o: 1 }, { a: 'Cb', b: 'Hcb1', o: 1 }, { a: 'Cb', b: 'Hcb2', o: 1 },
    { a: 'Br', b: 'Cbm', o: 1 }, { a: 'Nr', b: 'Cnm', o: 1 }, ...['Hbm1', 'Hbm2', 'Hbm3'].map((h) => ({ a: 'Cbm', b: h, o: 1 })), ...['Hnm1', 'Hnm2', 'Hnm3'].map((h) => ({ a: 'Cnm', b: h, o: 1 })),
    { a: 'Bb', b: 'Hx', o: 1 }, { a: 'Bb', b: 'Hy1', o: 1 }, { a: 'Bb', b: 'Hy2', o: 1 },
    { a: 'C7', b: 'O', o: 2, ref: 'C1' }, { a: 'C7', b: 'C8', o: 1 }, { a: 'C7', b: 'C1', o: 1 }, ...['Hk1', 'Hk2', 'Hk3'].map((h) => ({ a: 'C8', b: h, o: 1 })),
    { a: 'C1', b: 'C2', o: 2, ref: '@ring' }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 2, ref: '@ring' }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 2, ref: '@ring' }, { a: 'C6', b: 'C1', o: 1 },
    ...[2, 3, 4, 5, 6].map((k) => ({ a: 'C' + k, b: 'H' + k, o: 1 })),
    { a: 'Nr', b: 'Bb', o: 0 }, { a: 'O', b: 'Br', o: 0 }, { a: 'C7', b: 'Hx', o: 0 },
  ],
  centers: { ring: RINGB },
  lps: [
    { id: 'nL', atom: 'Nr', toward: 'Bb' },
    { id: 'or1', atom: 'Or', tet: ['Cb', 'Br'], k: 0 }, { id: 'or2', atom: 'Or', tet: ['Cb', 'Br'], k: 1 },
    { id: 'ok1', atom: 'O', away: 'C7', ang: 60, az: 180, ref: 'Br' }, { id: 'ok2', atom: 'O', toward: 'Br' },
    { id: 'ok3', atom: 'O', away: 'Br', ang: 70.5, az: 0, ref: 'C7', on: 0 },
  ],
  orbitals: [
    {
      /* six-membered TS: B–H σ (activated, borohydride-like) into the B-coordinated C=O π* */
      id: 'six',
      lobes: [
        { between: ['Bb', 'Hx'], w: 0.42, ph: 1 }, { at: 'C7', toward: 'Hx', len: 0.95, w: 0.55, ph: 1 }, { at: 'C7', away: 'Hx', len: 0.75, w: 0.46, ph: -1 },
        { at: 'O', par: ['C7', 'Hx'], len: 0.6, w: 0.4, ph: -1 }, { at: 'O', par: ['Hx', 'C7'], len: 0.6, w: 0.4, ph: 1 },
      ],
      nodes: [{ between: ['C7', 'O'], f: 0.45, r: 0.42 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'nL' }, to: { bond: ['Nr', 'Bb'] }, side: [1, 0, 0] },
    { id: 'b1', from: { lp: 'ok2' }, to: { bond: ['O', 'Br'] }, side: [1, 0, 0] },
    { id: 'c1', from: { bond: ['Bb', 'Hx'] }, to: { bond: ['C7', 'Hx'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'c2', from: { bond: ['C7', 'O'] }, to: { atom: 'O' }, side: [1, 0, 0], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '(S)-CBS 催化剂 + BH₃ + 苯乙酮', pos: F[0], exceptions: { Br: 'electron-deficient', Bb: 'electron-deficient' }, arrows: ['a1'], ep: 0,
      text: '恶唑硼烷（CBS 催化剂）的 N 是 Lewis 碱，B 是 Lewis 酸。BH₃ 先与环上的 N 配位（图中催化剂骨架为简化模型）。',
    },
    { title: '过渡态 1（TS1‡，BH₃ 与 N 配位）', ts: true, pos: F[1], bonds: { 'Nr-Bb': 0.5 }, lp: { nL: 0.5 }, q: { Nr: 'δ+', Bb: 'δ−' }, arrows: ['a1'], ep: 0.12, text: 'N 的孤对电子进入 BH₃ 的空 p 轨道。' },
    {
      title: 'N–BH₃ 配合物', pos: F[2], bonds: { 'Nr-Bb': 1 }, lp: { nL: 0 }, q: { Nr: '+', Bb: '−' }, exceptions: { Br: 'electron-deficient' }, arrows: ['b1'], ep: 0.24,
      text: '双重活化：配位使 BH₃ 成为更好的负氢供体，同时环上的 B 变得更缺电子、更能结合酮。',
    },
    { title: '过渡态 2（TS2‡，酮与环 B 配位）', ts: true, pos: F[3], bonds: { 'O-Br': 0.5, 'C7-O': 1.75 }, lp: { ok2: 0.5 }, q: { Nr: '+', Bb: '−', O: 'δ+', Br: 'δ−' }, arrows: ['b1'], ep: 0.36, text: '酮用与小取代基（Me）同侧的孤对电子结合 B，大取代基（Ph）远离催化剂。' },
    {
      title: '三元配合物（Ternary complex）', pos: F[4], bonds: { 'O-Br': 1, 'C7-O': 2 }, lp: { ok2: 0 }, q: { Nr: '+', Bb: '−', O: '+', Br: '−' }, arrows: ['c1', 'c2'], orbs: ['six'], ep: 0.5,
      text: 'BH₃ 与酮被固定在催化剂的同一面上，B–H 正对羰基碳的一个面（立体选择性在此确定）。',
      orb: 'B–H σ（因 N 配位而更富电子）进入经 B 配位而降低的 C=O π*（定性示意）；六元椅式过渡态使负氢只能从一个面加入。',
    },
    { title: '过渡态 3（TS3‡，六元环负氢转移，决速）', ts: true, pos: F[5], bonds: { 'Bb-Hx': 0.5, 'C7-Hx': 0.5, 'C7-O': 1.5 }, lp: { ok3: 0.5 }, lpSpec: LPO, q: { Nr: '+', Bb: 'δ−', O: 'δ+', Br: '−' }, arrows: ['c1', 'c2'], orbs: ['six'], ep: 0.68, text: '分子内负氢转移。' },
    {
      title: '(R)-烷氧基硼烷（释放前）', pos: F[6], bonds: { 'Bb-Hx': 0, 'C7-Hx': 1, 'C7-O': 1 }, lp: { ok3: 1 }, lpSpec: { ok1: { tet: ['C7', 'Br'], k: 0 }, ok3: { tet: ['C7', 'Br'], k: 1 } }, q: { Nr: '+', Br: '−' }, exceptions: { Bb: 'electron-deficient' }, ep: 1,
      text: '产物以烷氧基硼烷形式离开、催化剂再与 BH₃ 结合（见循环图）；后处理得 (R)-1-苯乙醇。用 (R)-CBS 则得到 (S)-醇。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.55, type: 'R', label: '催化剂 + BH₃ + 酮' },
      { id: 'TS1', x: 0.12, E: 0.6, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.24, E: 0.42, type: 'I', label: 'N–BH₃' },
      { id: 'TS2', x: 0.36, E: 0.48, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.5, E: 0.38, type: 'I', label: '三元配合物' },
      { id: 'TS3', x: 0.68, E: 0.7, type: 'TS', label: 'TS3‡（负氢转移，决速）' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '烷氧基硼烷' },
    ],
  },
  cycle: {
    title: '催化循环（Catalytic cycle）',
    nodes: [
      { id: 'a', label: 'CBS 催化剂', ox: 'B(III)', ep: 0 },
      { id: 'b', label: 'N–BH₃', ox: 'B(III)', ep: 0.24 },
      { id: 'c', label: '三元配合物', ox: 'B(III)', ep: 0.5 },
      { id: 'd', label: '产物配合物', ox: 'B(III)', ep: 0.85 },
    ],
    steps: ['BH₃ 配位到 N', '酮配位到环 B', '六元环负氢转移', '烷氧基硼烷离去'],
  },
  factors: [
    {
      id: 'cat', label: '催化剂构型（Catalyst）', def: 0,
      options: [
        { label: '(S)-Me-CBS（本例）', text: '苯乙酮 → (R)-1-苯乙醇，ee 通常 > 95%。' },
        { label: '(R)-Me-CBS', text: '对映的催化剂 → (S)-醇。' },
        { label: '无催化剂（只有 BH₃）', dE: { TS3: 0.25 }, text: 'BH₃ 直接还原较慢，且得到外消旋体（示意）。' },
      ],
    },
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '芳基甲基酮（本例）', text: '两个取代基大小差别明显，选择性最好。' },
        { label: '两个取代基大小相近', dE: { TS3: 0.05 }, text: '面选择性下降（示意）。' },
        { label: '对照：Noyori 不对称氢化', text: '另一种常用的酮不对称还原（Ru–BINAP），见金属有机模块。' },
      ],
    },
  ],
  caveats: [
    '催化剂骨架为简化模型：脯氨醇衍生的双环与 CPh₂ 画成 CH₂，N 的另一个取代基画成甲基；因此三维模型本身不带手性，面选择性以 (S)-CBS 的已知结果画出。',
    'BH₃ 以 THF 或 Me₂S 配合物形式加入；产物的释放与催化剂再生只在循环图中表示。',
  ],
};
export default rx;
