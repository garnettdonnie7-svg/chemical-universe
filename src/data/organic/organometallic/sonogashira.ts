import type { AtomDef, BondDef, CycleDef, LpDef, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, coneDir, merge, rotZ, tet3, vadd, vcross, vfrom, vlen, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH, lp3, lp3Spec } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Sonogashira coupling: PhI + PhC≡CH + Et3N →（Pd(PPh3)2 / CuI）PhC≡CPh + Et3NH⁺ I⁻.
 * Pd cycle: oxidative addition → transmetalation from copper acetylide → reductive elimination.
 * Cu cycle: CuI + alkyne → π-complex → deprotonation by the amine → CuC≡CPh → (transmetalation) CuI.
 * Drawn with PMe3 for PPh3 and NMe3 for Et3N. Pd square plane = xy; E = Pd→I site, W = Pd→Ph site.
 * The copper chemistry happens at C0 (far along E); its local plane is spanned by Z and W.
 */
const Z: Vec3 = [0, 0, 1];
const E = vnorm([1, -1, 0]);
const W = vnorm([1, 1, 0]);
const P3 = (e: number, z: number, w = 0): Vec3 => vadd(vadd(vmul(E, e), vmul(Z, z)), vmul(W, w));

/* PMe3 on direction u from Pd; roll turns it about the Pd–P axis */
function pme3(tag: string, u: Vec3, roll = 0): Pos {
  const P = vmul(vnorm(u), 2.3);
  const o: Pos = { ['P' + tag]: P };
  tet3(u, Z, roll).forEach((d, k) => {
    const c = `M${tag}${'abc'[k]}`;
    o[c] = vfrom(P, d, 1.82);
    tet3(d, Z, 60).forEach((h, j) => (o[c + (j + 1)] = vfrom(o[c], h, 1.09)));
  });
  return o;
}
/* phenyl ring attached at ipso C (pre 'A': aryl on Pd; 'T': alkyne phenyl), extending along u */
function ph(pre: 'A' | 'T', C: Vec3, u: Vec3, hint: Vec3 = Z): Pos {
  const [U, V] = basis(u, hint);
  const c = vfrom(C, U, 1.39);
  const o: Pos = {};
  for (let k = 1; k <= 6; k++) {
    const a = (k - 1) * 60 * D2R;
    o[pre + k] = vadd(c, vadd(vmul(U, -1.39 * Math.cos(a)), vmul(V, 1.39 * Math.sin(a))));
  }
  [2, 3, 4, 5, 6].forEach((k) => (o['H' + pre + k] = vfrom(o[pre + k], vsub(o[pre + k], c), 1.08)));
  return o;
}
/* PhC≡C– unit from Ca along g; ring plane contains g and g×W (consistent through all frames) */
const yne = (Ca: Vec3, g: Vec3, hint?: Vec3): Pos => {
  const G = vnorm(g);
  const Cb = vfrom(Ca, G, 1.21);
  const T1 = vfrom(Cb, G, 1.43);
  return merge({ Ca, Cb }, ph('T', T1, G, hint ?? vcross(G, W)));
};

/* ---------- copper site: local polar angle φ in the (Z, −W) plane ---------- */
const C0 = P3(7.5, 3.0);
const dl = (phi: number): Vec3 => vadd(vmul(Z, Math.cos(phi * D2R)), vmul(W, -Math.sin(phi * D2R)));
const at0 = (phi: number, r: number) => vfrom(C0, dl(phi), r);
const g2 = dl(60); // alkyne axis in the π-complex
const CaR = vadd(C0, P3(0, 0.8, 1.8));
const CuPi = at0(135, 1.98);
const IbPi = at0(135, 4.38);
const NR = at0(250, 5.2);
const NI2 = at0(250, 3.6);
const lerpV = (a: Vec3, b: Vec3, t: number): Vec3 => vadd(vmul(a, 1 - t), vmul(b, t));
const NI3 = at0(250, 4.03);
const HtI3 = at0(250, 3.0);
const CuI3 = at0(180, 1.88);
/* ---------- transmetalation (E–Z plane through Pd) ---------- */
const CaTM = P3(1.76, 1.32);
const gTM = vnorm(P3(-0.1, 0.995));
const CuTM = P3(3.53, 0.5);
const IaTM = P3(2.24, -1.69);
const CuOut = P3(3.0, -2.6, -2.4);
const IaOut = P3(1.2, -4.2, -3.6);
const ang18 = 18 * D2R;
const ang48 = 48 * D2R;

/* aryl on Pd after oxidative addition */
const aRoll = -20;
const A3 = ph('A', vmul(W, 2.02), W, coneDir(W, Z, 90, aRoll));
const IbI3 = vadd(C0, P3(0, -4.8, -2.6));
const fixedAmm = (): Pos => ({ N: NI3, Ht: HtI3, Ib: IbI3 });

/* ligand sets */
const D0: [Vec3, Vec3] = [[0, 1, 0], [0, -1, 0]];
const Dts: [Vec3, Vec3] = [[-Math.sin(25 * D2R), Math.cos(25 * D2R), 0], [-Math.sin(25 * D2R), -Math.cos(25 * D2R), 0]];
const Dcis: [Vec3, Vec3] = [rotZ([-1, 0, 0], -58), rotZ([-1, 0, 0], 42)];
const Dre: [Vec3, Vec3] = [rotZ([-1, 0, 0], -60), rotZ([-1, 0, 0], 60)];

/* copper / alkyne / amine part of each frame */
const cuR: Pos = merge({ Cu: CuPi, Ib: IbPi, N: NR, Ht: vfrom(CaR, g2, -1.06) }, yne(CaR, g2));
const CaT2 = lerpV(CaR, C0, 0.5);
const cuT2: Pos = merge({ Cu: CuPi, Ib: IbPi, N: lerpV(NR, NI2, 0.5), Ht: vfrom(CaT2, g2, -1.06) }, yne(CaT2, g2));
const cuI2: Pos = merge({ Cu: CuPi, Ib: IbPi, N: NI2, Ht: at0(250, 1.06) }, yne(C0, g2));
const cuT3: Pos = merge({ Cu: at0(158, 1.95), Ib: vfrom(at0(158, 1.95), dl(158), 2.6), N: at0(250, 2.74), Ht: at0(250, 1.42) }, yne(C0, dl(30)));
const cuI3: Pos = merge({ Cu: CuI3, Ib: IbI3, N: NI3, Ht: HtI3 }, yne(C0, dl(0)));
const pdI1: Pos = merge(A3, { Ia: vmul(E, 2.65) });

/* non-ligand atoms of every keyframe, with the ligand set used in that frame */
const bodies: [Pos, [Vec3, Vec3]][] = [
  [merge(ph('A', [5.0, 1.6, 0.5], [0, 1, 0]), { Ia: vfrom([5.0, 1.6, 0.5], [0, -1, 0], 2.1) }, cuR), D0],
  [merge(ph('A', [3.4, 0.95, 0], vnorm([0.5, 1, 0])), { Ia: vfrom([3.4, 0.95, 0], vnorm([-0.05, -1, 0.25]), 2.1) }, cuR), D0],
  [merge(ph('A', [1.95, 1.0, 0], vnorm([0.45, 0.9, 0])), { Ia: [2.1, -1.45, 0] }, cuR), Dts],
  [merge(pdI1, cuR), Dcis],
  [merge(pdI1, cuT2), Dcis],
  [merge(pdI1, cuI2), Dcis],
  [merge(pdI1, cuT3), Dcis],
  [merge(pdI1, cuI3), Dcis],
  [merge(A3, fixedAmm(), { Ia: IaTM, Cu: CuTM }, yne(CaTM, gTM)), Dcis],
  [merge(A3, fixedAmm(), { Ia: lerpV(IaTM, IaOut, 0.5), Cu: lerpV(CuTM, CuOut, 0.5) }, yne(vmul(P3(Math.cos(ang18), Math.sin(ang18)), 2.05), P3(Math.cos(ang48), Math.sin(ang48)))), Dcis],
  [merge(A3, fixedAmm(), { Ia: IaOut, Cu: CuOut }, yne(vmul(E, 2.0), E)), Dcis],
  [merge(ph('A', vmul(rotZ([1, 0, 0], 25), 2.12), rotZ([1, 0, 0], 25)), fixedAmm(), { Ia: IaOut, Cu: CuOut }, yne(vmul(rotZ([1, 0, 0], -25), 2.05), E)), Dre],
  [merge(ph('A', [4.2, 2.5, 0], [0, 1, 0]), fixedAmm(), { Ia: IaOut, Cu: CuOut }, yne([4.2, 1.07, 0], [0, -1, 0])), D0],
];

/* PMe3 rolls per ligand set: keep methyls clear of each other and of every atom in the frames using that set */
function ligandsFor(D: [Vec3, Vec3]): Pos {
  const frames = bodies.filter(([, d]) => d === D).map(([b]) => Object.entries(b));
  const isH = (k: string) => k[0] === 'H' || /^M\d[abc]\d$/.test(k);
  const pen = (ka: string, p: Vec3, kb: string, q: Vec3) => {
    const lim = isH(ka) && isH(kb) ? 2.0 : isH(ka) || isH(kb) ? 2.3 : 2.8;
    const d = vlen(vsub(p, q));
    return d < lim ? (lim - d) ** 2 : 0;
  };
  let best = Infinity;
  let pick: Pos = {};
  for (let r1 = 0; r1 < 120; r1 += 5)
    for (let r2 = 0; r2 < 120; r2 += 5) {
      const L1 = pme3('1', D[0], r1);
      const L2 = pme3('2', D[1], r2);
      const a1 = Object.entries(L1).filter(([k]) => k[0] !== 'P');
      const a2 = Object.entries(L2).filter(([k]) => k[0] !== 'P');
      let s = 0;
      for (const [ka, p] of a1) for (const [kb, q] of a2) s += pen(ka, p, kb, q);
      for (const f of frames) for (const [kb, q] of f) for (const [ka, p] of [...a1, ...a2]) s += pen(ka, p, kb, q);
      if (s < best) {
        best = s;
        pick = merge(L1, L2);
      }
    }
  return pick;
}
const LIG = new Map<[Vec3, Vec3], Pos>([D0, Dcis, Dts, Dre].map((D) => [D, ligandsFor(D)]));
/* NMe3 methyls point away from the N lone pair (towards Ht) */
const memo: Record<string, Vec3> = {};
const P = bodies.map(([b, D]) => {
  const o: Pos = merge(LIG.get(D)!, b, { Pd: [0, 0, 0] });
  const a = vnorm(vsub(o.Ht, o.N));
  tet3(vmul(a, -1), W, 0).forEach((d, k) => (o['Cn' + (k + 1)] = vfrom(o.N, d, 1.48)));
  return addH(o, [['N', 'Cn1'], ['N', 'Cn2'], ['N', 'Cn3']], { Cn1: ['Hn1', 'Hn2', 'Hn3'], Cn2: ['Hn4', 'Hn5', 'Hn6'], Cn3: ['Hn7', 'Hn8', 'Hn9'] }, memo);
});

/* ---------- atoms & bonds ---------- */
const atoms: AtomDef[] = [{ id: 'Pd', el: 'Pd' }, { id: 'Cu', el: 'Cu' }];
const bonds: BondDef[] = [];
['1', '2'].forEach((t) => {
  atoms.push({ id: 'P' + t, el: 'P' });
  bonds.push({ a: 'Pd', b: 'P' + t, o: 1, dative: 'P' + t });
  ['a', 'b', 'c'].forEach((c) => {
    const C = `M${t}${c}`;
    atoms.push({ id: C, el: 'C' });
    bonds.push({ a: 'P' + t, b: C, o: 1 });
    [1, 2, 3].forEach((j) => {
      atoms.push({ id: C + j, el: 'H' });
      bonds.push({ a: C, b: C + j, o: 1 });
    });
  });
});
(['A', 'T'] as const).forEach((pre) => {
  for (let k = 1; k <= 6; k++) atoms.push({ id: pre + k, el: 'C' });
  [2, 1, 2, 1, 2, 1].forEach((o, i) => bonds.push({ a: pre + (i + 1), b: pre + (((i + 1) % 6) + 1), o, ref: '@' + pre }));
  [2, 3, 4, 5, 6].forEach((k) => {
    atoms.push({ id: 'H' + pre + k, el: 'H' });
    bonds.push({ a: pre + k, b: 'H' + pre + k, o: 1 });
  });
});
atoms.push({ id: 'Ca', el: 'C' }, { id: 'Cb', el: 'C' }, { id: 'Ht', el: 'H' }, { id: 'Ia', el: 'I' }, { id: 'Ib', el: 'I' }, { id: 'N', el: 'N' });
['1', '2', '3'].forEach((k) => atoms.push({ id: 'Cn' + k, el: 'C' }));
for (let k = 1; k <= 9; k++) atoms.push({ id: 'Hn' + k, el: 'H' });
bonds.push(
  { a: 'Ca', b: 'Cb', o: 3 }, { a: 'Cb', b: 'T1', o: 1 }, { a: 'Ca', b: 'Ht', o: 1 },
  { a: 'A1', b: 'Ia', o: 1 }, { a: 'Cu', b: 'Ib', o: 1 },
  { a: 'N', b: 'Cn1', o: 1 }, { a: 'N', b: 'Cn2', o: 1 }, { a: 'N', b: 'Cn3', o: 1 },
  ...['Hn1', 'Hn2', 'Hn3'].map((h) => ({ a: 'Cn1', b: h, o: 1 })), ...['Hn4', 'Hn5', 'Hn6'].map((h) => ({ a: 'Cn2', b: h, o: 1 })), ...['Hn7', 'Hn8', 'Hn9'].map((h) => ({ a: 'Cn3', b: h, o: 1 })),
  { a: 'Pd', b: 'A1', o: 0 }, { a: 'Pd', b: 'Ia', o: 0 }, { a: 'Cu', b: 'Ca', o: 0 }, { a: 'Cu', b: 'Cb', o: 0 }, { a: 'N', b: 'Ht', o: 0 },
  { a: 'Pd', b: 'Ca', o: 0 }, { a: 'Cu', b: 'Ia', o: 0 }, { a: 'A1', b: 'Ca', o: 0 },
);

const lps: LpDef[] = [
  ...lp3('Ia', 'A1'),
  ...lp3('Ib', 'Cu'),
  { id: 'IbL4', atom: 'Ib', toward: 'Cu', on: 0 },
  { id: 'nLP', atom: 'N', toward: 'Ht' },
  { id: 'pdLP', atom: 'Pd', dir: [1, 0, 0] },
];

const nt = (pd: string, cu: string): NoteDef[] => [
  { id: 'pd', at: 'Pd', off: [-0.9, 0, 1.6], text: pd },
  { id: 'cu', at: 'Cu', off: [0, 0, 1.5], text: cu },
];
const amm = { N: '+', Ib: '−' };

const pdCycle: CycleDef = {
  title: '钯循环（Pd cycle）',
  nodes: [
    { id: 'pd0', label: 'Pd(0)L₂', ox: 'Pd(0)', e: 14, ep: 0 },
    { id: 'oa', label: 'PhPd(I)L₂', ox: 'Pd(II)', e: 16, ep: 0.2 },
    { id: 'tm', label: 'PhPd(C≡CPh)L₂', ox: 'Pd(II)', e: 16, ep: 0.8 },
  ],
  steps: ['氧化加成', '转金属化（接收铜炔）', '还原消除'],
};
const cuCycle: CycleDef = {
  title: '铜循环（Cu cycle）',
  nodes: [
    { id: 'cui', label: 'CuI', ox: 'Cu(I)', e: 12, ep: 0 },
    { id: 'pi', label: 'π-炔–CuI', ox: 'Cu(I)', e: 14, ep: 0.36 },
    { id: 'ac', label: 'CuC≡CPh', ox: 'Cu(I)', e: 12, ep: 0.56 },
  ],
  steps: ['π 配位', '去质子化（R₃N）', '转金属化（交给 Pd）'],
};

const rx: Reaction = {
  id: 'sonogashira',
  module: 'organometallic',
  netCharge: 0,
  equation: 'PhI + PhC≡CH + R₃N →（Pd(PR₃)₂ / CuI 催化）PhC≡CPh + R₃NH⁺ I⁻（PMe₃、NMe₃ 示意）',
  view: { target: [3.0, -2.0, 1.5], dir: [0.55, 0.35, 0.75], dist: 30 },
  atoms,
  bonds,
  centers: { A: ['A1', 'A2', 'A3', 'A4', 'A5', 'A6'], T: ['T1', 'T2', 'T3', 'T4', 'T5', 'T6'], yne: ['Ca', 'Cb'] },
  lps,
  orbitals: [
    {
      id: 'oa',
      lobes: [
        { at: 'Pd', toward: 'A1', len: 1.0, w: 0.62, ph: 1 }, { at: 'Pd', toward: 'Ia', len: 1.0, w: 0.62, ph: -1 },
        { at: 'A1', toward: 'Ia', len: 0.55, w: 0.38, ph: 1 }, { at: 'Ia', toward: 'A1', len: 0.7, w: 0.46, ph: -1 },
      ],
      nodes: [{ between: ['A1', 'Ia'], f: 0.45, r: 0.6 }],
    },
    {
      id: 'pi',
      lobes: [
        { at: 'Ca', toward: 'Cu', len: 0.7, w: 0.42, ph: 1 }, { at: 'Ca', away: 'Cu', len: 0.7, w: 0.42, ph: -1 },
        { at: 'Cb', toward: 'Cu', len: 0.7, w: 0.42, ph: 1 }, { at: 'Cb', away: 'Cu', len: 0.7, w: 0.42, ph: -1 },
        { at: 'Cu', toward: 'Ca', len: 0.8, w: 0.55, ph: 1 },
      ],
    },
    { id: 'tm', lobes: [{ between: ['Cu', 'Ca'], w: 0.48, ph: 1 }, { at: 'Pd', toward: 'Ca', len: 1.0, w: 0.6, ph: 1 }] },
    { id: 're', lobes: [{ between: ['Pd', 'A1'], w: 0.5, ph: 1 }, { between: ['Pd', 'Ca'], w: 0.5, ph: 1 }] },
  ],
  arrows: [
    { id: 'a1', from: { lp: 'pdLP' }, to: { bond: ['Pd', 'A1'] }, side: [0, 1, 0], bend: 0.45 },
    { id: 'a2', from: { bond: ['A1', 'Ia'] }, to: { bond: ['Pd', 'Ia'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'b1', from: { bond: ['Ca', 'Cb'] }, to: { atom: 'Cu' }, bend: 0.4 },
    { id: 'c1', from: { lp: 'nLP' }, to: { bond: ['N', 'Ht'] }, bend: 0.4 },
    { id: 'c2', from: { bond: ['Ca', 'Ht'] }, to: { bond: ['Cu', 'Ca'] }, bend: 0.45 },
    { id: 'c3', from: { bond: ['Cu', 'Ib'] }, to: { atom: 'Ib' }, bend: 0.45 },
    { id: 'd1', from: { bond: ['Cu', 'Ca'] }, to: { bond: ['Pd', 'Ca'] }, bend: 0.45 },
    { id: 'd2', from: { bond: ['Pd', 'Ia'] }, to: { bond: ['Cu', 'Ia'] }, bend: 0.45 },
    { id: 'e1', from: { bond: ['Pd', 'Ca'] }, to: { bond: ['A1', 'Ca'] }, side: [1, 0, 0], bend: 0.45 },
    { id: 'e2', from: { bond: ['Pd', 'A1'] }, to: { atom: 'Pd' }, side: [-1, 0, 1], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '反应物：Pd(0)L₂、CuI、碘苯、苯乙炔与胺', pos: P[0], notes: nt('Pd(0) · 14 e⁻', 'Cu(I) · 12 e⁻'), ep: 0,
      text: '预催化剂 PdCl₂(PPh₃)₂ 先被还原为 Pd(0)L₂（d¹⁰，14 电子）。CuI 是共催化剂，胺（Et₃N，此处画成 NMe₃）作碱和溶剂。',
    },
    {
      title: '氧化加成（Oxidative addition）', pos: P[1], arrows: ['a1', 'a2'], orbs: ['oa'], notes: nt('Pd(0) · 14 e⁻', 'Cu(I) · 12 e⁻'), ep: 0.05,
      text: 'Pd(0) 插入 C–I 键：Pd 的 d 电子形成 Pd–C 键，C–I 键的电子对转到 Pd–I 键。',
      orb: 'Pd(0) 的满 d 轨道（示意）向 C–I σ* 反馈，C–I σ 键向 Pd 的空轨道供电子，三中心过渡态中 C–I 断裂。',
    },
    {
      title: '氧化加成过渡态（TS1‡）', ts: true, pos: P[2], bonds: { 'A1-Ia': 0.5, 'Pd-A1': 0.5, 'Pd-Ia': 0.5 }, lp: { pdLP: 0.4 }, arrows: ['a1', 'a2'], orbs: ['oa'], notes: nt('Pd(0)→Pd(II)', 'Cu(I) · 12 e⁻'), ep: 0.1,
      text: 'C–I 键最弱，碘代芳烃的氧化加成很快，常在室温进行。',
    },
    {
      title: '顺式 PhPd(II)(I)L₂；铜开始配位炔烃', pos: P[3], bonds: { 'A1-Ia': 0, 'Pd-A1': 1, 'Pd-Ia': 1 }, lp: { pdLP: 0 }, lpSpec: lp3Spec('Ia', 'Pd'), arrows: ['b1'], notes: nt('Pd(II) · 16 e⁻', 'Cu(I) · 12 e⁻'), ep: 0.2,
      text: 'Pd 被氧化为 Pd(II)（d⁸，平面四边形，16 电子）。与此同时在铜循环中，炔烃的 π 电子向 Cu(I) 配位。',
    },
    {
      title: '过渡态 TS2‡（π 配位）', ts: true, pos: P[4], bonds: { 'Cu-Ca': 0.25, 'Cu-Cb': 0.25 }, arrows: ['b1'], notes: nt('Pd(II) · 16 e⁻', 'Cu(I)'), ep: 0.28,
      text: 'Cu(I) 从侧面靠近 C≡C。',
    },
    {
      title: 'π-炔–CuI 络合物', pos: P[5], bonds: { 'Cu-Ca': 0.5, 'Cu-Cb': 0.5, 'Ca-Cb': 2.5 }, arrows: ['c1', 'c2', 'c3'], orbs: ['pi'], notes: nt('Pd(II) · 16 e⁻', 'Cu(I) · 14 e⁻'), ep: 0.36,
      text: 'π 配位把炔烃的电子拉向 Cu，末端 C–H 的酸性显著增强，弱碱（胺）就能夺取质子。C≡C–H 稍微弯曲。',
      orb: '炔烃的 π 轨道（HOMO，定性示意）与 Cu 的空轨道同相重叠（σ 给电子）；Cu 的 d 电子也向 π* 反馈（未画出）。',
    },
    {
      title: '过渡态 TS3‡（胺夺取质子）', ts: true, pos: P[6], bonds: { 'Cu-Cb': 0.25, 'Cu-Ca': 0.75, 'Ca-Cb': 2.75, 'Ca-Ht': 0.5, 'N-Ht': 0.5, 'Cu-Ib': 0.5 }, lp: { nLP: 0.5, IbL4: 0.5 }, q: { N: 'δ+', Ib: 'δ−' }, arrows: ['c1', 'c2', 'c3'], notes: nt('Pd(II) · 16 e⁻', 'Cu(I)'), ep: 0.46,
      text: '胺的孤对电子夺取末端氢，C–H 键的电子对变成 Cu–C σ 键，碘离子离开铜。',
    },
    {
      title: '铜炔化物 CuC≡CPh + R₃NH⁺ I⁻', pos: P[7], bonds: { 'Cu-Cb': 0, 'Cu-Ca': 1, 'Ca-Cb': 3, 'Ca-Ht': 0, 'N-Ht': 1, 'Cu-Ib': 0 }, lp: { nLP: 0, IbL4: 1 }, q: amm, arrows: ['d1', 'd2'], orbs: ['tm'], notes: nt('Pd(II) · 16 e⁻', 'Cu(I) · 12 e⁻'), ep: 0.56,
      text: '生成铜炔化物（Cu–C≡C 直线形）和铵盐。铜炔化物把炔基转交给钯（转金属化）。',
      orb: 'Cu–C σ 键（碳端系数大）向 Pd(II) 的空轨道转移电子（示意）。',
    },
    {
      title: '转金属化（TS4‡）', ts: true, pos: P[8], bonds: { 'Cu-Ca': 0.5, 'Pd-Ca': 0.5, 'Pd-Ia': 0.5, 'Cu-Ia': 0.5 }, q: amm, arrows: ['d1', 'd2'], orbs: ['tm'], notes: nt('Pd(II) · 18 e⁻（五配位）', 'Cu(I)'), ep: 0.66,
      text: '四中心过渡态 Pd–C–Cu–I：炔基碳桥连 Pd 与 Cu，碘从 Pd 转到 Cu。CuI 由此再生，铜循环闭合。',
    },
    {
      title: '炔基转入 Pd 平面', pos: P[9], bonds: { 'Cu-Ca': 0, 'Pd-Ca': 1, 'Pd-Ia': 0, 'Cu-Ia': 1 }, lpSpec: lp3Spec('Ia', 'Cu'), q: amm, notes: nt('Pd(II) · 16 e⁻', 'Cu(I) · 12 e⁻'), ep: 0.72,
      text: '转金属化完成：炔基转到平面四边形的配位位置上，CuI 离开。',
    },
    {
      title: '顺式 PhPd(II)(C≡CPh)L₂', pos: P[10], q: amm, arrows: ['e1', 'e2'], orbs: ['re'], notes: nt('Pd(II) · 16 e⁻', 'Cu(I) · 12 e⁻'), ep: 0.8,
      text: 'Pd–C≡C 为直线。苯基与炔基互为顺式，才能发生还原消除（实际可能先经顺反异构，见说明）。',
      orb: '两个顺式 Pd–C σ 键的电子直接组合成新的 C(sp²)–C(sp) σ 键，Pd 收回一对电子。',
    },
    {
      title: '还原消除（TS5‡）', ts: true, pos: P[11], bonds: { 'Pd-A1': 0.5, 'Pd-Ca': 0.5, 'A1-Ca': 0.5 }, lp: { pdLP: 0.4 }, q: amm, arrows: ['e1', 'e2'], orbs: ['re'], notes: nt('Pd(II)→Pd(0)', 'Cu(I) · 12 e⁻'), ep: 0.9,
      text: 'C–C 键形成，两个 Pd–C 键断裂。',
    },
    {
      title: '二苯乙炔 + 再生的 Pd(0)、CuI', pos: P[12], bonds: { 'Pd-A1': 0, 'Pd-Ca': 0, 'A1-Ca': 1 }, lp: { pdLP: 1 }, q: amm, notes: nt('Pd(0) · 14 e⁻', 'Cu(I) · 12 e⁻'), ep: 1,
      text: '得到二苯乙炔（PhC≡CPh），Pd(0)L₂ 与 CuI 都回到初始状态；净反应消耗一当量胺，生成 R₃NH⁺ I⁻。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.5, type: 'R', label: '起始' },
      { id: 'TS1', x: 0.1, E: 0.72, type: 'TS', label: 'OA‡' },
      { id: 'I1', x: 0.2, E: 0.3, type: 'I', label: 'Pd–I' },
      { id: 'TS2', x: 0.28, E: 0.36, type: 'TS', label: '‡' },
      { id: 'I2', x: 0.36, E: 0.26, type: 'I', label: 'π-Cu' },
      { id: 'TS3', x: 0.46, E: 0.5, type: 'TS', label: '‡' },
      { id: 'I3', x: 0.56, E: 0.2, type: 'I', label: 'Cu 炔' },
      { id: 'TS4', x: 0.66, E: 0.62, type: 'TS', label: 'TM‡' },
      { id: 'I4', x: 0.8, E: 0.16, type: 'I', label: 'Pd(Ar)(炔)' },
      { id: 'TS5', x: 0.9, E: 0.4, type: 'TS', label: 'RE‡' },
      { id: 'P', x: 1, E: 0, type: 'P', label: '产物' },
    ],
  },
  cycle: pdCycle,
  caveats: [
    '存在争议：铜循环的细节（炔烃 π 络合、去质子化的方式、铜炔化物的聚集状态与胺配位）尚无定论；图中按教材的简化写法。',
    '转金属化常被认为是 ArI 体系的决速步（待核实）；对 ArBr、ArCl，氧化加成更慢，可能成为决速步。',
    '为减少原子数，用 PMe₃ 代替 PPh₃，用 NMe₃ 代替 Et₃N；预催化剂 PdCl₂(PPh₃)₂ 还原为 Pd(0) 的过程未画出。实际氧化加成多得到反式配合物，还原消除前需异构为顺式，图中省略。',
    'Pd、Cu 的价电子数按离子法计数；Lewis 形式电荷不用于金属，R₃NH⁺ 与 I⁻ 的电荷只用于记账。图中能量只表示定性高低。',
  ],
  factors: [
    {
      id: 'cyc', label: '显示的催化循环', def: 0,
      options: [
        { label: '钯循环', variant: '', text: '钯循环：氧化加成 → 转金属化 → 还原消除。' },
        { label: '铜循环', variant: 'cu', text: '铜循环：π 配位 → 去质子化 → 转金属化（把炔基交给 Pd，取回 I）。两个循环在转金属化一步相交。' },
      ],
    },
    {
      id: 'halide', label: '卤代芳烃（Aryl halide）', def: 0,
      options: [
        { label: 'ArI（本例）', text: '氧化加成快，室温即可反应。' },
        { label: 'ArBr', dE: { TS1: 0.2 }, text: '氧化加成较慢，通常需要加热；ArI 与 ArBr 共存时可选择性地只偶联 C–I。' },
        { label: 'ArCl', dE: { TS1: 0.35 }, text: 'C–Cl 强，需要富电子、大位阻的膦配体。' },
      ],
    },
    {
      id: 'cu', label: '铜与氧气（Cu / O₂）', def: 0,
      options: [
        { label: 'CuI，除氧（本例）', text: 'CuI 生成铜炔化物，使转金属化在温和条件下进行。' },
        { label: '无铜（Copper-free）', dE: { TS3: 0.15, TS4: 0.15 }, text: '不加 CuI 也能偶联，但通常需要更强的碱或更高温度；此时炔烃先配位到 Pd 上再去质子化（具体路径存在争议）。好处是避免下面的 Glaser 副反应。' },
        { label: 'CuI，有空气（O₂）', text: '副反应：铜炔化物被 O₂ 氧化偶联，生成 1,3-二炔 PhC≡C–C≡CPh（Glaser 偶联），消耗炔烃。因此通常需要除氧。' },
      ],
    },
  ],
  variantFactor: 'cyc',
  variants: { cu: { cycle: cuCycle } },
};
export default rx;
