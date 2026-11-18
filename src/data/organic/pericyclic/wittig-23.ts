import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill1, fill2, tet3, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
/* tunables */
const E_SHIFT: Vec3 = [1.5, 0, 2.0];
const B_DIR: Vec3 = [-0.3, 0.8, 0.55];
const A_DIR: Vec3 = [-0.5, -0.2, 0.85];
const PH_SIDE = 1;
/*
 * Allyl benzyl ether, same frame as the [1,2]-Wittig (R15): O at the origin, benzylic carbon Cb on +x, the carbanion's
 * p orbital along n. The allyl group O–Ca–Cβ=Cγ curls over so that Cγ lies above Cb: five-membered envelope TS.
 * Product: 1-phenylbut-3-en-1-olate (homoallylic alkoxide). n-BuLi is represented by an ethyl anion; Li⁺ not drawn.
 */
const O: Vec3 = [0, 0, 0];
const dCb = tet3(vmul(Y, -1), X, 0)[0];
const Cb = vfrom(O, dCb, 1.42);
const back = vnorm(vsub(O, Cb));
const n = vnorm(vsub(vnorm([-0.57, 0.82, 0]), vmul(back, vdot(vnorm([-0.57, 0.82, 0]), back))));
const pl = vmul(vnorm(vcross(back, n)), PH_SIDE);
const sp2 = { I: bent(back, pl, 120), H: bent(back, vmul(pl, -1), 120) };
const dHb1 = vnorm(vadd(vmul(back, -1 / 3), vmul(n, -0.943)));
const [f1, f2] = fill2(Cb, O, vfrom(Cb, dHb1, 1));
const sp3R = vdot(f1, pl) > vdot(f2, pl) ? { I: f1, H: f2 } : { I: f2, H: f1 };
const dGP = vnorm(vadd(vmul(back, -1 / 3), vmul(n, 0.943)));
const [g1, g2] = fill2(Cb, O, vfrom(Cb, dGP, 1));
const sp3P = vdot(g1, pl) > vdot(g2, pl) ? { I: g1, H: g2 } : { I: g2, H: g1 };
function phenyl(ipso: Vec3, d: Vec3, hint: Vec3): Pos {
  const v = vnorm(vsub(hint, vmul(d, vdot(hint, d))));
  const Cr = vfrom(ipso, d, 1.39);
  const o: Pos = {};
  for (let k = 0; k < 6; k++) {
    const th = k * 60 * D2R;
    const r = vnorm(vadd(vmul(d, -Math.cos(th)), vmul(v, Math.sin(th))));
    o['P' + (k + 1)] = vfrom(Cr, r, 1.39);
    if (k) o['PH' + (k + 1)] = vfrom(Cr, r, 2.47);
  }
  return o;
}
const benzylic = (s: { I: Vec3; H: Vec3 }): Pos => ({ Cb, Hb2: vfrom(Cb, s.H, 1.09), ...phenyl(vfrom(Cb, s.I, 1.48), s.I, vcross(s.I, n)) });
const mix = (a: { I: Vec3; H: Vec3 }, b: { I: Vec3; H: Vec3 }, t: number) => ({ I: vnorm(vlerp(a.I, b.I, t)), H: vnorm(vlerp(a.H, b.H, t)) });
/* allyl skeleton: reactant (on O) and product (on Cb) */
const AR: Pos = { Ca: vfrom(O, vnorm([-0.2, 0.95, 0.25]), 1.43) };
AR.Cb2 = vfrom(AR.Ca, vnorm([0.5, 0.45, 0.75]), 1.5);
AR.Cg = vfrom(AR.Cb2, vnorm([0.75, 0.35, -0.3]), 1.34);
const AP: Pos = { Cg: vfrom(Cb, dGP, 1.54) };
AP.Cb2 = vfrom(AP.Cg, vnorm(B_DIR), 1.5);
AP.Ca = vfrom(AP.Cb2, vnorm(A_DIR), 1.34);
/* allyl hydrogens (Ca: 2, Cβ: 1, Cγ: 2), matched frame to frame */
const prev: Record<string, Vec3> = {};
function allylH(p: Pos, caSp3: boolean, cgSp3: boolean): Pos {
  const o: Pos = {};
  const ch2sp2 = (C: string, other: string): Vec3[] => {
    const bk = vnorm(vsub(p.Cb2, p[C]));
    const w = vsub(p[other], p.Cb2);
    const perp = vnorm(vsub(w, vmul(bk, vdot(w, bk))));
    return [vnorm(vadd(vmul(bk, -0.5), vmul(perp, 0.866))), vnorm(vadd(vmul(bk, -0.5), vmul(perp, -0.866)))];
  };
  const put = (C: string, ids: [string, string], d: Vec3[]) => {
    let dd = d;
    if (prev[ids[0]] && vdot(d[1], prev[ids[0]]) + vdot(d[0], prev[ids[1]]) > vdot(d[0], prev[ids[0]]) + vdot(d[1], prev[ids[1]])) dd = [d[1], d[0]];
    ids.forEach((id, i) => {
      prev[id] = dd[i];
      o[id] = vfrom(p[C], dd[i], 1.09);
    });
  };
  put('Ca', ['Ha1', 'Ha2'], caSp3 ? fill2(p.Ca, O, p.Cb2) : ch2sp2('Ca', 'Cg'));
  put('Cg', ['Hg1', 'Hg2'], cgSp3 ? fill2(p.Cg, Cb, p.Cb2) : ch2sp2('Cg', 'Ca'));
  o.Hb3 = vfrom(p.Cb2, fill1(p.Cb2, p.Ca, p.Cg), 1.08);
  return o;
}
function ethyl(Ce: Vec3, toward: Vec3, Hpos?: Vec3): Pos {
  const u = vnorm(vsub(Ce, toward));
  const t = tet3(u, Z, 0);
  const Cx = vfrom(Ce, t[0], 1.53);
  const tx = tet3(t[0], Z, 60);
  const o: Pos = { Ce, Cx, He1: vfrom(Ce, t[1], 1.1), He2: vfrom(Ce, t[2], 1.1), Hx1: vfrom(Cx, tx[0], 1.09), Hx2: vfrom(Cx, tx[1], 1.09), Hx3: vfrom(Cx, tx[2], 1.09) };
  if (Hpos) o.Hb1 = Hpos;
  return o;
}
const CeP = vadd(vfrom(Cb, dHb1, 3.3), E_SHIFT);
const HbP = vfrom(CeP, vnorm(vsub(Cb, CeP)), 1.1);
const lerpA = (t: number): Pos => ({ Ca: vlerp(AR.Ca, AP.Ca, t), Cb2: vlerp(AR.Cb2, AP.Cb2, t), Cg: vlerp(AR.Cg, AP.Cg, t) });
const F: Pos[] = [];
const fr = (s: { I: Vec3; H: Vec3 }, A: Pos, caSp3: boolean, cgSp3: boolean, eth: Pos): Pos => {
  const p: Pos = { O, ...benzylic(s), ...A, ...eth };
  return { ...p, ...allylH(p, caSp3, cgSp3) };
};
F.push(fr(sp3R, AR, true, false, ethyl(vfrom(Cb, dHb1, 3.3), Cb, vfrom(Cb, dHb1, 1.1))));
F.push(fr(mix(sp3R, sp2, 0.5), AR, true, false, ethyl(vfrom(Cb, dHb1, 2.75), Cb, vfrom(Cb, dHb1, 1.45))));
F.push(fr(sp2, AR, true, false, ethyl(CeP, Cb, HbP)));
F.push(fr(mix(sp2, sp3P, 0.4), lerpA(0.45), true, true, ethyl(CeP, Cb, HbP)));
F.push(fr(sp3P, AP, false, true, ethyl(CeP, Cb, HbP)));

const rx: Reaction = {
  id: 'wittig-23',
  module: 'pericyclic',
  netCharge: -1,
  equation: 'PhCH₂–O–CH₂CH=CH₂ + n-BuLi（−78 °C）→ PhCH(O⁻)–CH₂CH=CH₂ → (H₃O⁺) 1-苯基-3-丁烯-1-醇',
  view: { target: [0.6, 1.0, 0.3], dir: [0.3, 0.35, 1], dist: 19 },
  atoms: [
    { id: 'O', el: 'O' }, { id: 'Cb', el: 'C' }, { id: 'Hb1', el: 'H' }, { id: 'Hb2', el: 'H' },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ id: 'P' + k, el: 'C' })), ...[2, 3, 4, 5, 6].map((k) => ({ id: 'PH' + k, el: 'H' })),
    { id: 'Ca', el: 'C' }, { id: 'Cb2', el: 'C' }, { id: 'Cg', el: 'C' }, ...['Ha1', 'Ha2', 'Hb3', 'Hg1', 'Hg2'].map((id) => ({ id, el: 'H' })),
    { id: 'Ce', el: 'C' }, { id: 'He1', el: 'H' }, { id: 'He2', el: 'H' }, { id: 'Cx', el: 'C' }, { id: 'Hx1', el: 'H' }, { id: 'Hx2', el: 'H' }, { id: 'Hx3', el: 'H' },
  ],
  bonds: [
    { a: 'O', b: 'Cb', o: 1 }, { a: 'O', b: 'Ca', o: 1 }, { a: 'Cb', b: 'Hb1', o: 1 }, { a: 'Cb', b: 'Hb2', o: 1 }, { a: 'Cb', b: 'P1', o: 1 },
    ...[1, 2, 3, 4, 5, 6].map((k) => ({ a: 'P' + k, b: 'P' + ((k % 6) + 1), o: k % 2 ? 2 : 1, ref: '@P' })),
    ...[2, 3, 4, 5, 6].map((k) => ({ a: 'P' + k, b: 'PH' + k, o: 1 })),
    { a: 'Ca', b: 'Cb2', o: 1 }, { a: 'Cb2', b: 'Cg', o: 2 }, { a: 'Cb', b: 'Cg', o: 0 },
    { a: 'Ca', b: 'Ha1', o: 1 }, { a: 'Ca', b: 'Ha2', o: 1 }, { a: 'Cb2', b: 'Hb3', o: 1 }, { a: 'Cg', b: 'Hg1', o: 1 }, { a: 'Cg', b: 'Hg2', o: 1 },
    { a: 'Ce', b: 'Cx', o: 1 }, { a: 'Ce', b: 'He1', o: 1 }, { a: 'Ce', b: 'He2', o: 1 }, { a: 'Cx', b: 'Hx1', o: 1 }, { a: 'Cx', b: 'Hx2', o: 1 }, { a: 'Cx', b: 'Hx3', o: 1 },
    { a: 'Ce', b: 'Hb1', o: 0 },
  ],
  centers: { P: ['P1', 'P2', 'P3', 'P4', 'P5', 'P6'] },
  lps: [
    { id: 'oa', atom: 'O', tet: ['Cb', 'Ca'], k: 0 }, { id: 'ob', atom: 'O', tet: ['Cb', 'Ca'], k: 1 }, { id: 'oN', atom: 'O', toward: 'Ca', on: 0 },
    { id: 'ceL', atom: 'Ce', toward: 'Hb1' }, { id: 'cbL', atom: 'Cb', toward: 'Hb1', on: 0 },
  ],
  orbitals: [
    {
      id: 'env',
      lobes: [
        { at: 'Cb', toward: 'Cg', len: 0.95, w: 0.56, ph: 1 }, { at: 'Cb', away: 'Cg', len: 0.75, w: 0.46, ph: -1 },
        { at: 'Cg', toward: 'Cb', len: 0.9, w: 0.55, ph: 1 }, { at: 'Cg', away: 'Cb', len: 0.7, w: 0.45, ph: -1 },
        { at: 'Ca', toward: 'O', len: 0.75, w: 0.45, ph: -1 }, { at: 'O', toward: 'Ca', len: 0.65, w: 0.42, ph: -1 },
      ],
    },
  ],
  arrows: [
    { id: 'd1', from: { lp: 'ceL' }, to: { atom: 'Hb1' } },
    { id: 'd2', from: { bond: ['Cb', 'Hb1'] }, to: { atom: 'Cb' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'w1', from: { lp: 'cbL' }, to: { bond: ['Cb', 'Cg'] }, side: [1, 0, 0], bend: 0.4 },
    { id: 'w2', from: { bond: ['Cb2', 'Cg'] }, to: { bond: ['Ca', 'Cb2'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'w3', from: { bond: ['O', 'Ca'] }, to: { atom: 'O' }, side: [-1, 0, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '烯丙基苄基醚 + 烷基锂（Reactants）', pos: F[0], q: { Ce: '−' }, arrows: ['d1', 'd2'], ep: 0,
      text: '低温下强碱夺取苄位 H，生成被苯环和 O 稳定的 α-烷氧基碳负离子。',
    },
    {
      title: '过渡态 1（TS1‡，去质子）', ts: true, pos: F[1], bonds: { 'Cb-Hb1': 0.5, 'Ce-Hb1': 0.5 }, lp: { ceL: 0.5, cbL: 0.5 }, q: { Ce: 'δ−', Cb: 'δ−' }, arrows: ['d1', 'd2'], ep: 0.12,
      text: '去质子。',
    },
    {
      title: 'α-烷氧基碳负离子', pos: F[2], bonds: { 'Cb-Hb1': 0, 'Ce-Hb1': 1 }, lp: { ceL: 0, cbL: 1 }, lpSpec: { cbL: { toward: 'Cg' } }, q: { Cb: '−' }, arrows: ['w1', 'w2', 'w3'], orbs: ['env'], ep: 0.3,
      text: '碳负离子进攻烯丙基的末端碳 Cγ，π 键移到 Ca=Cβ，O–Ca 键断裂：[2,3]-σ 迁移，经五元环信封式过渡态。',
      orb: '碳负离子的孤对电子（HOMO）与烯丙基末端同相重叠，同时 O–Ca σ 键电子流向 O：六电子、五中心的环状过渡态，热允许（同面）。',
    },
    {
      title: '过渡态 2（[2,3]‡，信封式）', ts: true, pos: F[3], bonds: { 'Cb-Cg': 0.5, 'O-Ca': 0.5, 'Ca-Cb2': 1.5, 'Cb2-Cg': 1.5 }, lp: { cbL: 0.5, oN: 0.5 }, lpSpec: { cbL: { toward: 'Cg' } }, q: { Cb: 'δ−', O: 'δ−' }, arrows: ['w1', 'w2', 'w3'], orbs: ['env'], ep: 0.55,
      text: '协同、同面；在低温下即可进行，与 [1,2]-迁移（自由基对，需较高温度）竞争时占优。新 C–C 键形成的同时，烯丙基发生“转位”（与 O 相连的碳变成末端 CH₂）。',
    },
    {
      title: '高烯丙基醇盐（Product）', pos: F[4], bonds: { 'Cb-Cg': 1, 'O-Ca': 0, 'Ca-Cb2': 2, 'Cb2-Cg': 1 }, lp: { cbL: 0, oN: 1 }, lpSpec: { oa: { away: 'Cb', ang: 70.5, az: 0, ref: 'Cg' }, ob: { away: 'Cb', ang: 70.5, az: 120, ref: 'Cg' }, oN: { away: 'Cb', ang: 70.5, az: 240, ref: 'Cg' } }, q: { O: '−' }, ep: 1,
      text: '得到 1-苯基-3-丁烯-1-醇盐，酸化后为高烯丙基醇。底物有取代时，信封式过渡态的取向决定新生立体中心的相对构型。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.55, type: 'R', label: '醚 + 碱' },
      { id: 'TS1', x: 0.12, E: 0.63, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.3, E: 0.45, type: 'I', label: '碳负离子' },
      { id: 'TS2', x: 0.55, E: 0.68, type: 'TS', label: 'TS2‡（[2,3]）' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '醇盐' },
    ],
  },
  factors: [
    {
      id: 'comp', label: '[2,3] 与 [1,2] 竞争（Competition）', def: 0,
      options: [
        { label: '低温（−78 °C，本例）', text: '协同的 [2,3]-迁移能垒低，几乎只得到 [2,3]-产物。' },
        { label: '较高温度 / 非烯丙基醚', dE: { TS2: 0.15 }, text: '没有烯丙基或温度较高时，经自由基对的 [1,2]-迁移成为主要途径（示意）。', jump: 'wittig-12' },
      ],
    },
    {
      id: 'stereo', label: '烯烃构型与立体选择性', def: 0,
      options: [
        { label: '烯丙基末端无取代（本例）', text: '只生成一个立体中心（外消旋）。' },
        { label: '(E)- / (Z)-巴豆基醚', text: '信封式过渡态中取代基的取向不同：(Z)-烯烃多给出 syn-产物、(E)-烯烃多给出 anti-产物（选择性随体系变化，待核实）。' },
      ],
    },
  ],
  caveats: ['n-BuLi 用乙基负离子代表，Li⁺ 与酸性后处理未画出。烯丙基链的构象与过渡态几何为示意。'],
};
export default rx;
