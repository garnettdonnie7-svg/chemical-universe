import type { Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, bent, fill1, fill2, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
/* ---------- cyclohexane chair (xz plane, C1 an "up" atom at +x) ---------- */
const HO_ROLL = 0;
const N_DRIFT: Vec3 = [0, 0.3, -1];
const R6 = 1.446;
const H6 = 0.25;
const ring6: Pos = {};
for (let k = 1; k <= 6; k++) {
  const th = (k - 1) * 60 * D2R;
  ring6['C' + k] = [R6 * Math.cos(th), k % 2 ? H6 : -H6, R6 * Math.sin(th)];
}
const [f1, f2] = fill2(ring6.C1, ring6.C2, ring6.C6);
const AX = f1[1] > f2[1] ? f1 : f2; // axial (up) at C1
const EQ = f1[1] > f2[1] ? f2 : f1; // equatorial at C1
/* ---------- cycloheptanone ring (order C1, Cm, C2 … C6), puckered heptagon centred near the old ring ---------- */
const R7 = 1.53 / (2 * Math.sin(Math.PI / 7));
const order = ['C1', 'Cm', 'C2', 'C3', 'C4', 'C5', 'C6'];
const pucker = [0, 0.32, -0.32, 0.32, -0.32, 0.32, -0.25];
const ring7: Pos = {};
order.forEach((id, i) => {
  const th = (-25.7 + i * 51.43) * D2R;
  ring7[id] = [0.3 + R7 * Math.cos(th), pucker[i], R7 * Math.sin(th)];
});
/* ---------- the diazonium: CH2–N2+ axial on C1 (OH equatorial), N anti-periplanar to the migrating C1–C2 bond ---------- */
const Cm0 = vfrom(ring6.C1, AX, 1.53);
const uC1 = vnorm(vsub(Cm0, ring6.C1));
const anti = vnorm(vsub(vsub(ring6.C1, ring6.C2), vmul(uC1, vdot(vsub(ring6.C1, ring6.C2), uC1))));
const dN = vnorm(vadd(vmul(uC1, 1 / 3), vmul(anti, 0.943)));
/** ring hydrogens (two per CH2) from the current ring connectivity */
function ringH(p: Pos, seq: string[]): Pos {
  const o: Pos = {};
  seq.forEach((id, i) => {
    if (id === 'C1') return;
    const a = p[seq[(i + seq.length - 1) % seq.length]];
    const b = p[seq[(i + 1) % seq.length]];
    const [u, v] = fill2(p[id], a, b);
    const [up, dn] = u[1] > v[1] ? [u, v] : [v, u];
    const tag = id === 'Cm' ? 'Hm' : 'H' + id.slice(1);
    o[tag + 'a'] = vfrom(p[id], up, 1.09);
    o[tag + 'b'] = vfrom(p[id], dn, 1.09);
  });
  return o;
}
const seq6 = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'];
/* start: six-membered ring + exocyclic CH2N2+ ; end: seven-membered ring */
function geom(t: number): Pos {
  const p: Pos = {};
  for (const id of seq6) p[id] = vlerp(ring6[id], ring7[id], t);
  /* Cm: exocyclic on C1 → inserted between C1 and C2 */
  p.Cm = vlerp(Cm0, ring7.Cm, t);
  /* C2 moves from C1 toward Cm; at t = 0.5 it bridges both (three-membered TS) */
  if (t > 0 && t < 1) p.C2 = vadd(vlerp(ring6.C2, ring7.C2, t), vmul(vsub(vlerp(p.C1, p.Cm, 0.5), vlerp(ring6.C2, ring7.C2, t)), 0.25 * Math.sin(Math.PI * t)));
  const H6p = ringH({ ...ring6, Cm: Cm0 }, seq6);
  const Hm6 = (() => {
    const [u, v] = fill2(Cm0, ring6.C1, vfrom(Cm0, dN, 1.5));
    return { Hma: vfrom(Cm0, u, 1.09), Hmb: vfrom(Cm0, v, 1.09) };
  })();
  const H7p = ringH(ring7, order);
  const H: Pos = { ...H6p, ...Hm6 };
  /* pair each start H with the end H on the same carbon that needs the smaller swing */
  for (const c of ['2', '3', '4', '5', '6', 'm']) {
    const [ka, kb] = ['H' + c + 'a', 'H' + c + 'b'];
    const C0 = c === 'm' ? Cm0 : ring6['C' + c];
    const C7 = c === 'm' ? ring7.Cm : ring7['C' + c];
    const d = (x: Vec3, o: Vec3, y: Vec3, o2: Vec3) => vdot(vnorm(vsub(x, o)), vnorm(vsub(y, o2)));
    if (d(H[ka], C0, H7p[kb], C7) + d(H[kb], C0, H7p[ka], C7) > d(H[ka], C0, H7p[ka], C7) + d(H[kb], C0, H7p[kb], C7)) [H7p[ka], H7p[kb]] = [H7p[kb], H7p[ka]];
  }
  for (const k in H) {
    const d0 = vsub(H[k], k.startsWith('Hm') ? Cm0 : ring6['C' + k[1]]);
    const d1 = vsub(H7p[k], k.startsWith('Hm') ? ring7.Cm : ring7['C' + k[1]]);
    const C = k.startsWith('Hm') ? p.Cm : p['C' + k[1]];
    p[k] = vfrom(C, vnorm(vlerp(vnorm(d0), vnorm(d1), t)), 1.09);
  }
  return p;
}
/* hydroxyl O: equatorial on C1 → C=O in the ring plane of the ketone */
const dOk = fill1(ring7.C1, ring7.Cm, ring7.C6);
const Oat = (t: number, d: number) => vfrom(vlerp(ring6.C1, ring7.C1, t), vnorm(vlerp(EQ, dOk, t * t)), d);
const dHo0 = tet3(EQ, Z, HO_ROLL).reduce((a, b) => (a[1] < b[1] ? a : b));
const water = (O: Vec3, toward: Vec3): Pos => {
  const t3 = tet3(vnorm(vsub(O, toward)), Y, 0);
  return { Ow: O, Hw1: vfrom(O, t3[0], 0.97), Hw2: vfrom(O, t3[1], 0.97) };
};
const N2at = (p: Pos, d: number): Pos => ({ N1: vfrom(p.Cm, dN, d), N2: vfrom(p.Cm, dN, d + 1.1) });
/* after the TS the released N2 drifts away from the ring (up and back) */
const N2away = (): Pos => {
  const n = N2at(geom(0.5), 2.4);
  const s = vmul(vnorm(N_DRIFT), 3.4);
  return { N1: vadd(n.N1, s), N2: vadd(n.N2, s) };
};
const F: Pos[] = [];
const g0 = geom(0);
const O0 = Oat(0, 1.42);
const Ho0 = vfrom(O0, dHo0, 0.97);
const g1 = geom(0.5);
const O1 = Oat(0.5, 1.33);
const g2 = geom(1);
const O2 = Oat(1, 1.27);
const dHo2 = vnorm(vsub(vfrom(O2, bent(vnorm(vsub(ring7.C1, O2)), Y, 118), 1), O2));
const Wnear = water(vfrom(O2, dHo2, 2.62), O2);
const Wpark = water(vfrom(O2, dHo2, 4.4), O2);
F.push({ ...g0, ...N2at(g0, 1.5), Oo: O0, Ho: Ho0, ...Wpark });
F.push({ ...g1, ...N2at(g1, 2.4), Oo: O1, Ho: vfrom(O1, vnorm(vlerp(dHo0, dHo2, 0.5)), 0.97), ...Wpark });
F.push({ ...g2, ...N2away(), Oo: O2, Ho: vfrom(O2, dHo2, 0.98), ...Wpark });
F.push({ ...g2, ...N2away(), Oo: O2, Ho: vfrom(O2, dHo2, 0.98), ...Wnear });
F.push({ ...g2, ...N2away(), Oo: vfrom(ring7.C1, dOk, 1.25), Ho: vfrom(O2, dHo2, 1.25), ...water(vfrom(O2, dHo2, 2.45), O2) });
F.push({ ...g2, ...N2away(), Oo: vfrom(ring7.C1, dOk, 1.22), Ho: vfrom(O2, dHo2, 2.6), ...water(vfrom(O2, dHo2, 3.55), O2) });

const ringAtoms = [
  ...['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Cm'].map((id) => ({ id, el: 'C' })),
  ...['H2a', 'H2b', 'H3a', 'H3b', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b', 'Hma', 'Hmb'].map((id) => ({ id, el: 'H' })),
];
const rx: Reaction = {
  id: 'tiffeneau-demjanov',
  module: 'rearrangement',
  netCharge: 1,
  equation: '1-(重氮甲基)环己醇正离子 → 环庚酮 + N₂ + H⁺（由 1-(氨甲基)环己醇 + HNO₂ 生成重氮盐）',
  view: { target: [1, 0.8, -0.4], dir: [0.45, 1, 0.75], dist: 18 },
  atoms: [...ringAtoms, { id: 'N1', el: 'N' }, { id: 'N2', el: 'N' }, { id: 'Oo', el: 'O' }, { id: 'Ho', el: 'H' }, { id: 'Ow', el: 'O' }, { id: 'Hw1', el: 'H' }, { id: 'Hw2', el: 'H' }],
  bonds: [
    { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
    { a: 'C1', b: 'Cm', o: 1 }, { a: 'Cm', b: 'C2', o: 0 }, { a: 'Cm', b: 'N1', o: 1 }, { a: 'N1', b: 'N2', o: 3 },
    ...['2', '3', '4', '5', '6', 'm'].flatMap((k) => [{ a: k === 'm' ? 'Cm' : 'C' + k, b: 'H' + k + 'a', o: 1 }, { a: k === 'm' ? 'Cm' : 'C' + k, b: 'H' + k + 'b', o: 1 }]),
    { a: 'C1', b: 'Oo', o: 1 }, { a: 'Oo', b: 'Ho', o: 1 }, { a: 'Ow', b: 'Hw1', o: 1 }, { a: 'Ow', b: 'Hw2', o: 1 }, { a: 'Ow', b: 'Ho', o: 0 },
  ],
  lps: [
    { id: 'n2L', atom: 'N2', away: 'N1' }, { id: 'n1L', atom: 'N1', away: 'N2', on: 0 },
    { id: 'oo1', atom: 'Oo', tet: ['C1', 'Ho'], k: 0 }, { id: 'oo2', atom: 'Oo', tet: ['C1', 'Ho'], k: 1 }, { id: 'ooH', atom: 'Oo', toward: 'Ho', on: 0 },
    { id: 'owA', atom: 'Ow', toward: 'Ho' }, { id: 'owB', atom: 'Ow', opp: ['Hw1', 'Hw2', 'Ho'] },
  ],
  orbitals: [
    {
      id: 'mig',
      lobes: [{ between: ['C1', 'C2'], w: 0.5, ph: 1 }, { at: 'Cm', away: 'N1', len: 0.85, w: 0.52, ph: 1 }, { at: 'N1', away: 'Cm', len: 0.55, w: 0.4, ph: -1 }],
      nodes: [{ between: ['Cm', 'N1'], f: 0.45, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'm1', from: { lp: 'oo2' }, to: { bond: ['C1', 'Oo'] }, side: [0, 1, 0], bend: 0.4 },
    { id: 'm2', from: { bond: ['C1', 'C2'] }, to: { bond: ['Cm', 'C2'] }, side: [0, 1, 0], bend: 0.5 },
    { id: 'm3', from: { bond: ['Cm', 'N1'] }, to: { atom: 'N1' }, side: [1, 0, 0], bend: 0.4 },
    { id: 'd1', from: { lp: 'owA' }, to: { atom: 'Ho' } },
    { id: 'd2', from: { bond: ['Oo', 'Ho'] }, to: { atom: 'Oo' }, bend: 0.4 },
  ],
  keyframes: [
    {
      title: '重氮盐（Diazonium ion）', pos: F[0], q: { N1: '+' }, arrows: ['m1', 'm2', 'm3'], orbs: ['mig'], ep: 0,
      text: '1-(氨甲基)环己醇与 HNO₂ 反应，伯胺经亚硝化、脱水变成 R–CH₂–N₂⁺（图中从重氮离子开始）。N₂ 是极好的离去基团。与 C–N 键反式共平面的环 C1–C2 键准备迁移。',
      orb: '环上 C1–C2 σ 键与 C–N₂⁺ σ* 反式共平面：N₂ 离去的同时，C2 带着成键电子对迁移到 CH₂ 上。',
    },
    {
      title: '过渡态（迁移与失去 N₂ 协同‡，决速步）', ts: true, pos: F[1], bonds: { 'Cm-N1': 0.5, 'N1-N2': 3, 'C1-C2': 0.5, 'Cm-C2': 0.5, 'C1-Oo': 1.5 }, lp: { n1L: 0.5, oo2: 0.5 }, q: { N1: 'δ+', Oo: 'δ+' }, arrows: ['m1', 'm2', 'm3'], orbs: ['mig'], ep: 0.35,
      text: '环键迁移到 CH₂ 上，环扩大一个碳；O 的孤对电子同时形成 C=O⁺H，稳定 C1 上产生的正电荷（半频哪醇重排）。一般认为不生成游离的伯碳正离子。',
    },
    {
      title: '质子化的环庚酮', pos: F[2], bonds: { 'Cm-N1': 0, 'C1-C2': 0, 'Cm-C2': 1, 'C1-Oo': 2 }, lp: { n1L: 1, oo2: 0 }, lpSpec: { n1L: { away: 'N2' }, oo1: { away: 'C1', ang: 60, az: 0, ref: 'C6' } }, q: { Oo: '+' }, ep: 0.55,
      text: '得到扩环的质子化环庚酮和 N₂。水夺取 O–H 质子。',
    },
    {
      title: '水接近 O–H', pos: F[3], lpSpec: { n1L: { away: 'N2' }, oo1: { away: 'C1', ang: 60, az: 0, ref: 'C6' } }, q: { Oo: '+' }, arrows: ['d1', 'd2'], ep: 0.66,
      text: '质子转移。',
    },
    {
      title: '过渡态 2（TS2‡，去质子）', ts: true, pos: F[4], bonds: { 'Oo-Ho': 0.5, 'Ow-Ho': 0.5 }, lp: { owA: 0.5, ooH: 0.5 }, lpSpec: { n1L: { away: 'N2' }, oo1: { away: 'C1', ang: 60, az: 0, ref: 'C6' } }, q: { Oo: 'δ+', Ow: 'δ+' }, arrows: ['d1', 'd2'], ep: 0.8,
      text: '质子转移给水。',
    },
    {
      title: '环庚酮 + N₂ + H₃O⁺', pos: F[5], bonds: { 'Oo-Ho': 0, 'Ow-Ho': 1 }, lp: { owA: 0, ooH: 1 }, lpSpec: { n1L: { away: 'N2' }, oo1: { away: 'C1', ang: 60, az: 0, ref: 'C6' }, ooH: { away: 'C1', ang: 60, az: 180, ref: 'C6' } }, q: { Ow: '+' }, ep: 1,
      text: '得到环庚酮：六元环扩为七元环。不对称环酮会有两个环键可迁移，产物可能是混合物（迁移能力：取代较多的碳一般优先，待核实）。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.75, type: 'R', label: 'R–CH₂N₂⁺' },
      { id: 'TS1', x: 0.35, E: 0.85, type: 'TS', label: 'TS‡（迁移）' },
      { id: 'I', x: 0.55, E: 0.3, type: 'I', label: 'C=OH⁺' },
      { id: 'TS2', x: 0.8, E: 0.38, type: 'TS', label: '‡' },
      { id: 'P', x: 1, E: 0.1, type: 'P', label: '环庚酮 + N₂' },
    ],
  },
  factors: [
    {
      id: 'lg', label: '离去基团（Leaving group）', def: 0,
      options: [
        { label: 'N₂（本例）', text: '重氮离子极易失去 N₂，反应在 0 °C 左右即可进行。' },
        { label: 'H₂O（频哪醇重排）', dE: { R: -0.35, TS1: -0.05 }, text: '用质子化的 OH 作离去基团需要强酸、加热（示意）。', jump: 'pinacol' },
      ],
    },
    {
      id: 'ring', label: '环大小（Ring size）', def: 0,
      options: [
        { label: '六元 → 七元（本例）', text: '扩环一个碳。' },
        { label: '用 CH₂N₂ 直接对环酮扩环', text: '重氮甲烷加到 C=O 上生成同样的重氮盐中间体，也可扩环（Büchner–Curtius–Schlotterbeck 反应，待核实）。' },
      ],
    },
  ],
  caveats: [
    '七元环产物的构象画成起伏的七边形，键角为示意；扩环过程用线性插值表示。',
    '重氮化步骤（R–NH₂ + HNO₂ → R–N₂⁺）未画出。',
  ],
};
export default rx;
