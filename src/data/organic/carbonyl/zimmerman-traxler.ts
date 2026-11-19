import type { AtomDef, BondDef, Keyframe, LpDef, LpMode, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, fill1, fill2, vadd, vcross, vdot, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, addH, lerpPos, relax } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Boron enolate of 3-pentanone (Bu2B drawn as Me2B) + benzaldehyde through the Zimmerman–Traxler chair:
 * ring B–Oe–Ce1=Ce2···Ca=Oa(→B). Ph sits equatorial on Ca. Z-enolate (α-Me cis to O–B) → syn aldol;
 * E-enolate (variant) → anti aldol. The relative configuration of the product is computed from the 3D geometry
 * (see synAnti below) and was checked when the file was written: Z gives syn, E gives anti.
 */
const RING = ['B', 'Oe', 'Ce1', 'Ce2', 'Ca', 'Oa'];
const dih = (a: Vec3, b: Vec3, c: Vec3, d: Vec3) => {
  const b1 = vsub(b, a), b2 = vsub(c, b), b3 = vsub(d, c);
  const n1 = vcross(b1, b2), n2 = vcross(b2, b3);
  return (Math.atan2(vdot(vcross(n1, n2), vnorm(b2)), vdot(n1, n2)) * 180) / Math.PI;
};
const det = (c: Vec3, a: Vec3, b: Vec3, x: Vec3) => vdot(vcross(vsub(a, c), vsub(b, c)), vsub(x, c));
/* syn ⇔ the substituents (Me on Ce2, O on Ca) lie on the same side of the zig-zag chain Ce1–Ce2–Ca–Cp1 */
export const synAnti = (p: Pos) => (Math.sign(det(p.Ce2, p.Ce1, p.Ca, p.Cm)) !== Math.sign(det(p.Ca, p.Ce2, p.Cp1, p.Oa)) ? 'syn' : 'anti');

function build(Z: boolean): Pos[] {
  const s: Pos = {};
  RING.forEach((k, i) => {
    const a = i * 60 * D2R;
    s[k] = [1.5 * Math.cos(a), 1.5 * Math.sin(a), i % 2 ? -0.28 : 0.28];
  });
  const pick = (c: string, n1: string, n2: string, wantUp: boolean): [Vec3, Vec3] => {
    const [d1, d2] = fill2(s[c], s[n1], s[n2]);
    return (d1[2] > d2[2]) === wantUp ? [d1, d2] : [d2, d1];
  };
  /* B (up atom): axial methyl Mb1 (+z), equatorial Mb2 */
  const [bAx, bEq] = pick('B', 'Oa', 'Oe', true);
  s.Mb1 = vfrom(s.B, bAx, 1.6);
  s.Mb2 = vfrom(s.B, bEq, 1.6);
  s.Cq1 = vfrom(s.Ce1, fill1(s.Ce1, s.Oe, s.Ce2), 1.51);
  s.Cq2 = vfrom(s.Cq1, vadd(vnorm(vsub(s.Cq1, s.Ce1)), [0, 0, -0.6]), 1.53);
  /* Ce2 (down atom): the in-plane position cis to Oe takes Me in the Z-enolate */
  const [c1, c2] = pick('Ce2', 'Ce1', 'Ca', false);
  const cisFirst = Math.abs(dih(s.Oe, s.Ce1, s.Ce2, vadd(s.Ce2, c1))) < Math.abs(dih(s.Oe, s.Ce1, s.Ce2, vadd(s.Ce2, c2)));
  const cis = cisFirst ? c1 : c2;
  const trans = cisFirst ? c2 : c1;
  s.Cm = vfrom(s.Ce2, Z ? cis : trans, 1.51);
  /* Ca (up atom): Ph equatorial */
  const [, aEq] = pick('Ca', 'Ce2', 'Oa', true);
  s.Cp1 = vfrom(s.Ca, aEq, 1.5);
  const common: DistC[] = [['B', 'Mb1', 1.6], ['B', 'Mb2', 1.6], ['Ce1', 'Cq1', 1.51], ['Cq1', 'Cq2', 1.53], ['Ce2', 'Cm', 1.51], ['Ca', 'Cp1', 1.5]];
  const bTS: DistC[] = [...common, ['B', 'Oe', 1.52], ['B', 'Oa', 1.58], ['Oe', 'Ce1', 1.31], ['Ce1', 'Ce2', 1.4], ['Ce2', 'Ca', 2.2], ['Ca', 'Oa', 1.3]];
  const TS = relax(s, bTS, { ang: { Ce1: 120, Oe: 118, Oa: 118, Ce2: 112, Ca: 112 } });
  const bI: DistC[] = [...common, ['B', 'Oe', 1.47], ['B', 'Oa', 1.65], ['Oe', 'Ce1', 1.36], ['Ce1', 'Ce2', 1.34], ['Ca', 'Oa', 1.23]];
  const I1 = relax(TS, bI, { extra: [['Ce2', 'Ca', 3.05]], ang: { Ce1: 120, Ce2: 120, Ca: 120, Oe: 118, Oa: 125 } });
  const bP: DistC[] = [...common, ['B', 'Oa', 1.4], ['Oe', 'Ce1', 1.22], ['Ce1', 'Ce2', 1.52], ['Ce2', 'Ca', 1.54], ['Ca', 'Oa', 1.42]];
  const P = relax(TS, bP, { extra: [['B', 'Oe', 2.75]], ang: { Ce1: 120, B: 120, Oa: 118 } });
  /* reactants: aldehyde pulled away from B, B trigonal */
  const ALD = ['Ca', 'Oa', 'Cp1'];
  const away = vmul(vnorm(vsub(I1.Oa, I1.B)), 2.3);
  const R0: Pos = { ...I1 };
  ALD.forEach((k) => (R0[k] = vadd(I1[k], away)));
  const bR: DistC[] = [...common, ['B', 'Oe', 1.38], ['Oe', 'Ce1', 1.37], ['Ce1', 'Ce2', 1.34], ['Ca', 'Oa', 1.22]];
  const R = relax(R0, bR, { fixed: ALD, ang: { Ce1: 120, Ce2: 120, Ca: 120, B: 120, Oe: 120 } });
  const T1 = lerpPos(R, I1, 0.55);
  const F = [R, T1, I1, TS, P];
  /* hydrogens */
  const memo: Record<string, Vec3> = {};
  const heavy = (k: number): [string, string][] => {
    const b: [string, string][] = [['B', 'Mb1'], ['B', 'Mb2'], ['Ce1', 'Cq1'], ['Cq1', 'Cq2'], ['Ce2', 'Cm'], ['Ca', 'Cp1'], ['Oe', 'Ce1'], ['Ce1', 'Ce2'], ['Ca', 'Oa']];
    if (k >= 3) b.push(['Ce2', 'Ca']);
    return b;
  };
  const HS = { Mb1: ['Hb1', 'Hb2', 'Hb3'], Mb2: ['Hb4', 'Hb5', 'Hb6'], Cq1: ['Hq1', 'Hq2'], Cq2: ['Hq3', 'Hq4', 'Hq5'], Cm: ['Hm1', 'Hm2', 'Hm3'], Ce2: ['H2'], Ca: ['Ha'] };
  return F.map((p, k) => {
    const o = addH(p, heavy(k), HS, memo);
    const u = vnorm(vsub(o.Cp1, o.Ca));
    const h = vsub(o.Ha, o.Ca);
    const v0 = vnorm(vsub(h, vmul(u, vdot(h, u))));
    /* ring plane rotated about the Ca–Cp1 axis away from the α-methyl */
    const th = 30 * D2R;
    const v = vadd(vmul(v0, Math.cos(th)), vmul(vcross(u, v0), Math.sin(th)));
    const c = vfrom(o.Cp1, u, 1.39);
    for (let j = 1; j <= 6; j++) {
      const a = (j - 1) * 60 * D2R;
      o['Cp' + j] = vadd(c, vadd(vmul(u, -1.39 * Math.cos(a)), vmul(v, 1.39 * Math.sin(a))));
      if (j > 1) o['Hp' + j] = vfrom(o['Cp' + j], vsub(o['Cp' + j], c), 1.08);
    }
    /* ring mean plane horizontal, axial bonds vertical: (x, y, z) -> (x, z, -y) */
    return Object.fromEntries(Object.entries(o).map(([k, q]) => [k, [q[0], q[2], -q[1]] as Vec3]));
  });
}

const ATOMS: AtomDef[] = [
  ...['B', 'Oe', 'Ce1', 'Ce2', 'Ca', 'Oa', 'Mb1', 'Mb2', 'Cq1', 'Cq2', 'Cm'].map((id) => ({ id, el: id === 'B' ? 'B' : id[0] === 'O' ? 'O' : 'C' })),
  ...[1, 2, 3, 4, 5, 6].map((j) => ({ id: 'Cp' + j, el: 'C' })),
  ...['Hb1', 'Hb2', 'Hb3', 'Hb4', 'Hb5', 'Hb6', 'Hq1', 'Hq2', 'Hq3', 'Hq4', 'Hq5', 'Hm1', 'Hm2', 'Hm3', 'H2', 'Ha', 'Hp2', 'Hp3', 'Hp4', 'Hp5', 'Hp6'].map((id) => ({ id, el: 'H' })),
];
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const BONDS: BondDef[] = [
  { a: 'B', b: 'Oe', o: 1 }, { a: 'Oe', b: 'Ce1', o: 1 }, { a: 'Ce1', b: 'Ce2', o: 2 }, { a: 'Ce2', b: 'Ca', o: 0 }, { a: 'Ca', b: 'Oa', o: 2 }, { a: 'B', b: 'Oa', o: 0 },
  { a: 'B', b: 'Mb1', o: 1 }, { a: 'B', b: 'Mb2', o: 1 }, { a: 'Ce1', b: 'Cq1', o: 1 }, { a: 'Cq1', b: 'Cq2', o: 1 }, { a: 'Ce2', b: 'Cm', o: 1 }, { a: 'Ca', b: 'Cp1', o: 1 },
  ...hb('Mb1', ['Hb1', 'Hb2', 'Hb3']), ...hb('Mb2', ['Hb4', 'Hb5', 'Hb6']), ...hb('Cq1', ['Hq1', 'Hq2']), ...hb('Cq2', ['Hq3', 'Hq4', 'Hq5']), ...hb('Cm', ['Hm1', 'Hm2', 'Hm3']),
  { a: 'Ce2', b: 'H2', o: 1 }, { a: 'Ca', b: 'Ha', o: 1 },
  { a: 'Cp1', b: 'Cp2', o: 2, ref: '@ring' }, { a: 'Cp2', b: 'Cp3', o: 1 }, { a: 'Cp3', b: 'Cp4', o: 2, ref: '@ring' }, { a: 'Cp4', b: 'Cp5', o: 1 }, { a: 'Cp5', b: 'Cp6', o: 2, ref: '@ring' }, { a: 'Cp6', b: 'Cp1', o: 1 },
  ...[2, 3, 4, 5, 6].map((j) => ({ a: 'Cp' + j, b: 'Hp' + j, o: 1 })),
];
const LPS: LpDef[] = [
  { id: 'oe1', atom: 'Oe', tet: ['B', 'Ce1'] as [string, string], k: 0 }, { id: 'oe2', atom: 'Oe', tet: ['B', 'Ce1'] as [string, string], k: 1 },
  { id: 'oa1', atom: 'Oa', away: 'Ca', ang: 60, az: 180, ref: 'Ha' }, { id: 'oa2', atom: 'Oa', toward: 'B' },
  { id: 'oa3', atom: 'Oa', away: 'Ca', ang: 60, az: 0, ref: 'Ha', on: 0 },
];
const LP_P: Record<string, LpMode> = {
  oe1: { away: 'Ce1', ang: 60, az: 0, ref: 'Ce2' }, oe2: { away: 'Ce1', ang: 60, az: 180, ref: 'Ce2' },
  oa1: { tet: ['Ca', 'B'], k: 0 }, oa3: { tet: ['Ca', 'B'], k: 1 },
};

function body(Z: boolean): Partial<ReactionBody> {
  const F = build(Z);
  const sa = synAnti(F[4]);
  const rel = sa === 'syn' ? '顺式（syn）' : '反式（anti）';
  const enol = Z ? '(Z)-烯醇硼' : '(E)-烯醇硼';
  return {
    keyframes: [
      {
        title: `${enol} + PhCHO`, pos: F[0], exceptions: { B: 'electron-deficient' }, arrows: ['c1'], ep: 0,
        text: Z
          ? '3-戊酮用 Bu₂BOTf / i-Pr₂NEt 处理，得到 (Z)-烯醇硼（α-甲基与 O–B 处于双键同侧）。B 是 Lewis 酸，空 p 轨道接受醛的氧。'
          : '3-戊酮用 (c-Hex)₂BCl / Et₃N 处理，得到 (E)-烯醇硼（α-甲基与 O–B 处于双键异侧）。',
      },
      { title: '过渡态 TS1‡（醛氧配位到 B）', ts: true, pos: F[1], bonds: { 'B-Oa': 0.5 }, lp: { oa2: 0.5 }, q: { B: 'δ−', Oa: 'δ+' }, arrows: ['c1'], ep: 0.2, text: '醛的羰基氧以孤对电子配位到 B 的空 p 轨道上（Lewis 酸活化）。' },
      {
        title: '配合物（四配位硼）', pos: F[2], bonds: { 'B-Oa': 1 }, lp: { oa2: 0 }, q: { B: '−', Oa: '+' }, arrows: ['a1', 'a2', 'a3', 'a4'], orbs: ['zt'], ep: 0.4,
        text: '醛被活化，烯醇与醛被 B 拴在一起，只能通过一个六元环过渡态反应。',
        orb: '烯醇的 HOMO（Ce2 上系数大）与配位后的 C=O π*（定性示意）同相重叠，进攻方向近似垂直于烯醇平面。',
      },
      {
        title: '椅式过渡态（Zimmerman–Traxler，TS2‡）', ts: true, pos: F[3], bonds: { 'Ce2-Ca': 0.5, 'Ce1-Ce2': 1.5, 'Oe-Ce1': 1.5, 'Ca-Oa': 1.5, 'B-Oe': 0.5 }, q: { Oe: 'δ−', Oa: 'δ−' }, arrows: ['a1', 'a2', 'a3', 'a4'], orbs: ['zt'], ep: 0.62,
        text: `六元环取椅式构象，醛的苯基取平伏位置（直立时与 B 上的直立配体发生 1,3-双直立相互作用）。${Z ? '(Z)-烯醇的 α-甲基' : '(E)-烯醇的 α-甲基'}的位置由烯醇几何固定，于是两个新手性中心的相对构型被确定：${rel}。`,
      },
      {
        title: `硼羟醛产物（${rel}）`, pos: F[4], bonds: { 'Ce2-Ca': 1, 'Ce1-Ce2': 1, 'Oe-Ce1': 2, 'Ca-Oa': 1, 'B-Oe': 0 }, lp: { oa3: 1 }, lpSpec: LP_P, q: {}, exceptions: { B: 'electron-deficient' }, ep: 1,
        text: `得到${rel}羟醛的硼盐；用 H₂O₂ / 缓冲液氧化处理后得到${rel}-1-羟基-2-甲基-1-苯基戊-3-酮（外消旋）。B–O 键短（约 1.4–1.5 Å），椅式过渡态紧凑，所以硼烯醇的选择性远高于锂烯醇。`,
      },
    ] as Keyframe[],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.5, type: 'R', label: `${enol} + PhCHO` },
        { id: 'TS1', x: 0.2, E: 0.56, type: 'TS', label: 'TS1‡' },
        { id: 'I1', x: 0.4, E: 0.44, type: 'I', label: '硼配合物' },
        { id: 'TS2', x: 0.62, E: Z ? 0.76 : 0.79, type: 'TS', label: '椅式 TS2‡' },
        { id: 'P', x: 1, E: 0.18, type: 'P', label: `${sa} 硼羟醛` },
      ],
    },
  };
}

const ZB = body(true);
const rx: Reaction = {
  id: 'zimmerman-traxler',
  module: 'carbonyl',
  ...(ZB as ReactionBody),
  equation: '3-戊酮 + Bu₂BOTf / i-Pr₂NEt → 烯醇硼；+ PhCHO → 硼羟醛 →（H₂O₂）羟醛（图中 Bu₂B 画成 Me₂B）',
  netCharge: 0,
  atoms: ATOMS,
  bonds: BONDS,
  lps: LPS,
  centers: { ring: ['Cp1', 'Cp2', 'Cp3', 'Cp4', 'Cp5', 'Cp6'] },
  view: { target: [0, 0, 0], dir: [0.15, 0.3, -0.94], dist: 18 },
  orbitals: [
    {
      id: 'zt',
      lobes: [
        { at: 'Ce2', toward: 'Ca', len: 0.9, w: 0.52, ph: 1 }, { at: 'Ce2', away: 'Ca', len: 0.7, w: 0.46, ph: -1 },
        { at: 'Ca', toward: 'Ce2', len: 0.85, w: 0.5, ph: 1 }, { at: 'Ca', away: 'Ce2', len: 0.7, w: 0.44, ph: -1 },
        { at: 'Oa', perp: ['Ca', 'B'], len: 0.55, w: 0.38, ph: -1 }, { at: 'Oa', perp: ['B', 'Ca'], len: 0.55, w: 0.38, ph: 1 },
      ],
      nodes: [{ between: ['Ca', 'Oa'], f: 0.45, r: 0.42 }],
    },
  ],
  arrows: [
    { id: 'c1', from: { lp: 'oa2' }, to: { atom: 'B' } },
    { id: 'a1', from: { lp: 'oe1' }, to: { bond: ['Oe', 'Ce1'] } },
    { id: 'a2', from: { bond: ['Ce1', 'Ce2'] }, to: { bond: ['Ce2', 'Ca'] }, bend: 0.45 },
    { id: 'a3', from: { bond: ['Ca', 'Oa'] }, to: { atom: 'Oa' }, bend: 0.45 },
    { id: 'a4', from: { bond: ['B', 'Oe'] }, to: { atom: 'Oe' }, bend: 0.45 },
  ],
  caveats: ['B 上的两个丁基画成甲基；三氟甲磺酸根、胺和溶剂未画出；烯醇化一步只在说明中描述。', '产物为外消旋体，图中只画一种对映体。'],
  factors: [
    {
      id: 'geo', label: '烯醇几何（Enolate geometry）', def: 0,
      options: [
        { label: '(Z)-烯醇（Bu₂BOTf / i-Pr₂NEt）→ syn', variant: '', text: '(Z)-烯醇经椅式过渡态（苯基平伏）得到 syn 羟醛，选择性通常很高。' },
        { label: '(E)-烯醇（(c-Hex)₂BCl / Et₃N）→ anti', variant: 'e', text: '(E)-烯醇经同样的椅式过渡态得到 anti 羟醛。规律：Z → syn，E → anti。' },
      ],
    },
    {
      id: 'ph', label: '醛取代基的位置', def: 0,
      options: [
        { label: '平伏（equatorial）', text: '苯基平伏：主要过渡态。' },
        { label: '直立（axial）', dE: { TS2: 0.16 }, text: '苯基直立时与 B 上的直立配体以及 α-位取代基发生 1,3-双直立相互作用，能量明显升高，生成另一种非对映体的路径受到抑制。' },
      ],
    },
    {
      id: 'metal', label: '金属（Metal）', def: 0,
      options: [
        { label: '硼（B–O 约 1.4–1.5 Å）', text: 'B–O 键短，过渡态紧凑，1,3-相互作用被放大，非对映选择性高。' },
        { label: '锂（Li–O 约 1.9–2.0 Å）', dE: { TS2: -0.06 }, text: '锂烯醇的过渡态较松散，反应更快但选择性较低；且锂烯醇的 E/Z 比例较难控制。' },
      ],
    },
  ],
  variantFactor: 'geo',
  variants: { e: body(false) },
};
export default rx;
