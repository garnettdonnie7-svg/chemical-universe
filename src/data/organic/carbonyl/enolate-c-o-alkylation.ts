import type { AtomDef, BondDef, Keyframe, LpMode, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, basis, vadd, vcross, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { type DistC, addH, lerpPos, relax } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Cyclohexanone sodium enolate (Na+ not drawn) + electrophile, built with the ring in the xy plane (z up) and
 * rotated at the end so that y is up: (x, y, z) -> (x, z, -y).
 * C-alkylation: MeI attacks C2 perpendicular to the enolate plane (π lobe), SN2 at CH3 with inversion of the methyl
 * umbrella; the new C2–Me bond ends axial (stereoelectronic, chair-like TS).
 * O-silylation: Me3SiCl is attacked by an in-plane O lone pair, backside to Cl (pentacoordinate Si at the TS).
 */
const rot = (v: Vec3): Vec3 => [v[0], v[2], -v[1]];
const RING = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'];
const seed: Pos = {};
RING.forEach((k, i) => {
  const a = i * 60 * D2R;
  seed[k] = [1.45 * Math.cos(a), 1.45 * Math.sin(a), i % 2 ? -0.25 : 0.25];
});
seed.O = vfrom(seed.C1, [1, 0, 0], 1.22);
const CC: DistC[] = [['C3', 'C4', 1.53], ['C4', 'C5', 1.53], ['C5', 'C6', 1.53]];
const bE: DistC[] = [...CC, ['C1', 'C2', 1.36], ['C2', 'C3', 1.51], ['C6', 'C1', 1.51], ['C1', 'O', 1.29]];
const bK: DistC[] = [...CC, ['C1', 'C2', 1.51], ['C2', 'C3', 1.53], ['C6', 'C1', 1.51], ['C1', 'O', 1.22]];
const E0 = relax(seed, bE, { ang: { C1: 120, C2: 120 } });
const pairs = (b: DistC[]) => b.map(([a, c]) => [a, c] as [string, string]);
const HS: Record<string, string[]> = { C3: ['H3a', 'H3b'], C4: ['H4a', 'H4b'], C5: ['H5a', 'H5b'], C6: ['H6a', 'H6b'] };
/* enolate-plane normal at C2, on the −z face */
let nC2 = vnorm(vcross(vsub(E0.C1, E0.C2), vsub(E0.C3, E0.C2)));
if (nC2[2] > 0) nC2 = vmul(nC2, -1);
/* umbrella of three substituents at angle th from the axis u = X→leaving group (109.5 reactant, 70.5 product) */
const umb = (X: Vec3, u: Vec3, th: number, d: number, roll: number, ids: string[]): Pos => {
  const [, e1, e2] = basis(u, [1, 0, 0]);
  const o: Pos = {};
  ids.forEach((id, k) => {
    const ph = (roll + 120 * k) * D2R;
    const s = Math.sin(th * D2R);
    o[id] = vfrom(X, vadd(vmul(u, Math.cos(th * D2R)), vadd(vmul(e1, s * Math.cos(ph)), vmul(e2, s * Math.sin(ph)))), d);
  });
  return o;
};

function buildC(): Pos[] {
  const memo: Record<string, Vec3> = {};
  /* product ketone with axial Me at C2 */
  const Kseed = { ...E0, Cme: vfrom(E0.C2, nC2, 1.53) };
  const K = relax(Kseed, [...bK, ['C2', 'Cme', 1.53]]);
  const k = addH(K, pairs([...bK, ['C2', 'Cme', 1.53]]), { ...HS, C2: ['H2'] }, memo);
  const e = addH(E0, pairs(bE), { ...HS, C2: ['H2'] }, memo);
  const F: Pos[] = [];
  const frame = (ring: Pos, dC: number, dI: number, th: number, n: Vec3): Pos => {
    const Cme = vfrom(ring.C2, n, dC);
    const I = vfrom(Cme, n, dI);
    return { ...ring, Cme, I, ...umb(Cme, n, th, 1.09, 90, ['Hm1', 'Hm2', 'Hm3']) };
  };
  const nK = vnorm(vsub(k.Cme, k.C2));
  F[0] = frame(e, 3.5, 2.14, 109.5, nC2);
  F[1] = frame(lerpPos(e, k, 0.35), 2.25, 2.62, 92, vnorm(vadd(nC2, nK)));
  F[2] = frame(k, 1.53, 3.6, 70.5, nK);
  F[3] = frame(k, 1.53, 5.6, 70.5, nK);
  return F;
}

const ANG = 128;
const ROLL = 100;
function buildO(): Pos[] {
  const memo: Record<string, Vec3> = {};
  const e = addH(E0, pairs(bE), { ...HS, C2: ['H2'] }, memo);
  /* in-plane O lone pair on the C2 side (H2 is smaller than the C6 CH2): 128° from O→C1 */
  const uOC = vnorm(vsub(e.C1, e.O));
  const inPl = vnorm(vsub(e.C2, e.C6));
  const w = vnorm(vadd(vmul(uOC, Math.cos(ANG * D2R)), vmul(vnorm(vsub(inPl, vmul(uOC, (inPl[0] * uOC[0] + inPl[1] * uOC[1] + inPl[2] * uOC[2])))), Math.sin(ANG * D2R))));
  const frame = (dSi: number, dCl: number, th: number): Pos => {
    const Si = vfrom(e.O, w, dSi);
    const Cl = vfrom(Si, w, dCl);
    const me = umb(Si, w, th, 1.87, ROLL, ['Cs1', 'Cs2', 'Cs3']);
    const o: Pos = { ...e, Si, Cl, ...me };
    const H = addH(o, [['Si', 'Cs1'], ['Si', 'Cs2'], ['Si', 'Cs3']], { Cs1: ['Hs1', 'Hs2', 'Hs3'], Cs2: ['Hs4', 'Hs5', 'Hs6'], Cs3: ['Hs7', 'Hs8', 'Hs9'] }, memo);
    return H;
  };
  return [frame(3.9, 2.07, 109.5), frame(2.05, 2.55, 91), frame(1.66, 3.9, 72), frame(1.66, 5.9, 72)];
}

const RING_ATOMS: AtomDef[] = [...RING.map((id) => ({ id, el: 'C' })), { id: 'O', el: 'O' }, ...['H2', 'H3a', 'H3b', 'H4a', 'H4b', 'H5a', 'H5b', 'H6a', 'H6b'].map((id) => ({ id, el: 'H' }))];
const RING_BONDS: BondDef[] = [
  { a: 'C1', b: 'C2', o: 2 }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 1 }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 1 }, { a: 'C6', b: 'C1', o: 1 },
  { a: 'C1', b: 'O', o: 1 }, { a: 'C2', b: 'H2', o: 1 },
  ...Object.entries(HS).flatMap(([c, hs]) => hs.map((h) => ({ a: c, b: h, o: 1 }))),
];
/* enolate O: three lone pairs; in the ketone two remain in the plane */
const LP_O = [
  { id: 'o1', atom: 'O', away: 'C1', ang: 70.5, az: 0, ref: 'C2' },
  { id: 'o2', atom: 'O', away: 'C1', ang: 70.5, az: 120, ref: 'C2' },
  { id: 'o3', atom: 'O', away: 'C1', ang: 70.5, az: 240, ref: 'C2' },
];
const LP_KET: Record<string, LpMode> = { o1: { away: 'C1', ang: 60, az: 0, ref: 'C2' }, o2: { away: 'C1', ang: 60, az: 180, ref: 'C2' }, o3: { away: 'C1', ang: 0 } };
const rotAll = (F: Pos[]) => F.map((f) => Object.fromEntries(Object.entries(f).map(([k, v]) => [k, rot(v)])) as Pos);

function bodyC(): Partial<ReactionBody> {
  const F = rotAll(buildC());
  return {
    equation: '环己酮烯醇钠 + CH₃I → 2-甲基环己酮 + NaI（C-烷基化，THF；Na⁺ 未画出）',
    atoms: [...RING_ATOMS, { id: 'Cme', el: 'C' }, { id: 'I', el: 'I' }, { id: 'Hm1', el: 'H' }, { id: 'Hm2', el: 'H' }, { id: 'Hm3', el: 'H' }],
    bonds: [...RING_BONDS, { a: 'C2', b: 'Cme', o: 0 }, { a: 'Cme', b: 'I', o: 1 }, { a: 'Cme', b: 'Hm1', o: 1 }, { a: 'Cme', b: 'Hm2', o: 1 }, { a: 'Cme', b: 'Hm3', o: 1 }],
    lps: [
      ...LP_O,
      { id: 'i1', atom: 'I', away: 'Cme', ang: 70.5, az: 0, hint: [1, 0, 0] }, { id: 'i2', atom: 'I', away: 'Cme', ang: 70.5, az: 120, hint: [1, 0, 0] }, { id: 'i3', atom: 'I', away: 'Cme', ang: 70.5, az: 240, hint: [1, 0, 0] },
      { id: 'i4', atom: 'I', toward: 'Cme', on: 0 },
    ],
    orbitals: [
      {
        /* enolate HOMO (allyl-anion ψ2-like: node near C1, large coefficient on C2) and σ*(C–I) */
        id: 'homo',
        lobes: [
          { at: 'C2', perp: ['C1', 'C3'], len: 1.0, w: 0.56, ph: 1 }, { at: 'C2', perp: ['C3', 'C1'], len: 0.8, w: 0.5, ph: -1 },
          { at: 'O', perp: ['C1', 'C2'], len: 0.55, w: 0.38, ph: -1 }, { at: 'O', perp: ['C2', 'C1'], len: 0.55, w: 0.38, ph: 1 },
          { at: 'Cme', toward: 'C2', len: 0.95, w: 0.55, ph: 1 }, { at: 'Cme', toward: 'I', len: 0.45, w: 0.32, ph: -1 }, { at: 'I', toward: 'Cme', len: 0.6, w: 0.45, ph: -1 }, { at: 'I', away: 'Cme', len: 0.85, w: 0.55, ph: 1 },
        ],
        nodes: [{ between: ['Cme', 'I'], f: 0.42, r: 0.6 }],
      },
    ],
    arrows: [
      { id: 'a1', from: { lp: 'o3' }, to: { bond: ['C1', 'O'] }, side: [0, 1, 0] },
      { id: 'a2', from: { bond: ['C1', 'C2'] }, to: { bond: ['C2', 'Cme'] }, side: [1, 0, 0], bend: 0.4 },
      { id: 'a3', from: { bond: ['Cme', 'I'] }, to: { atom: 'I' }, side: [1, 0, 0], bend: 0.5 },
    ],
    keyframes: [
      {
        title: '烯醇负离子 + CH₃I', pos: F[0], q: { O: '−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['homo'], ep: 0,
        text: '烯醇负离子是两可亲核试剂（ambident nucleophile）：负电荷分布在 O 和 C2 上。软的亲电试剂 CH₃I 与 C2 反应（C-烷基化）。',
        orb: '烯醇负离子 HOMO 在 C2 上系数最大（定性示意），从垂直于烯醇平面的方向与 C–I 的 σ*（碳上背面一叶）同相重叠，因此 CH₃I 沿 π 轨道方向进攻 C2。',
      },
      {
        title: '过渡态（SN2，TS‡）', ts: true, pos: F[1], bonds: { 'C2-Cme': 0.5, 'Cme-I': 0.5, 'C1-C2': 1.5, 'C1-O': 1.5 }, lp: { o3: 0.5, i4: 0.4 }, lpSpec: LP_KET, q: { O: 'δ−', I: 'δ−' }, arrows: ['a1', 'a2', 'a3'], orbs: ['homo'], ep: 0.45,
        text: '甲基碳为三角双锥（背面进攻，伞形翻转）；进攻方向垂直于烯醇平面，经椅式过渡态时新 C–C 键处于直立位置（立体电子效应）。',
      },
      {
        title: '2-甲基环己酮 + I⁻', pos: F[2], bonds: { 'C2-Cme': 1, 'Cme-I': 0, 'C1-C2': 1, 'C1-O': 2 }, lp: { o3: 0, i4: 1 }, lpSpec: LP_KET, q: { I: '−' }, ep: 0.85,
        text: 'C–C 键生成，O 重新形成 C=O。甲基先处于直立键，环翻转后变为平伏键。',
      },
      {
        title: '产物', pos: F[3], bonds: { 'C2-Cme': 1, 'Cme-I': 0, 'C1-C2': 1, 'C1-O': 2 }, lp: { o3: 0, i4: 1 }, lpSpec: LP_KET, q: { I: '−' }, ep: 1,
        text: 'C-烷基化产物：新 C–C 键更强，反应不可逆；副反应是多烷基化与 O-烷基化。',
      },
    ] as Keyframe[],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.5, type: 'R', label: '烯醇负离子 + CH₃I' },
        { id: 'TS1', x: 0.45, E: 0.84, type: 'TS', label: 'TS‡（C-进攻）' },
        { id: 'P', x: 1, E: 0.12, type: 'P', label: '2-甲基环己酮' },
      ],
    },
  };
}

function bodyO(): Partial<ReactionBody> {
  const F = rotAll(buildO());
  const SB = (i: number): BondDef[] => [1, 2, 3].map((j) => ({ a: 'Cs' + i, b: 'Hs' + (3 * (i - 1) + j), o: 1 }));
  return {
    equation: '环己酮烯醇钠 + Me₃SiCl → 1-三甲基硅氧基环己烯 + NaCl（O-硅基化；Na⁺ 未画出）',
    atoms: [
      ...RING_ATOMS, { id: 'Si', el: 'Si' }, { id: 'Cl', el: 'Cl' }, { id: 'Cs1', el: 'C' }, { id: 'Cs2', el: 'C' }, { id: 'Cs3', el: 'C' },
      ...Array.from({ length: 9 }, (_, i) => ({ id: 'Hs' + (i + 1), el: 'H' })),
    ],
    bonds: [...RING_BONDS, { a: 'O', b: 'Si', o: 0 }, { a: 'Si', b: 'Cl', o: 1 }, { a: 'Si', b: 'Cs1', o: 1 }, { a: 'Si', b: 'Cs2', o: 1 }, { a: 'Si', b: 'Cs3', o: 1 }, ...SB(1), ...SB(2), ...SB(3)],
    lps: [
      ...LP_O,
      { id: 'c1', atom: 'Cl', away: 'Si', ang: 70.5, az: 0, hint: [1, 0, 0] }, { id: 'c2', atom: 'Cl', away: 'Si', ang: 70.5, az: 120, hint: [1, 0, 0] }, { id: 'c3', atom: 'Cl', away: 'Si', ang: 70.5, az: 240, hint: [1, 0, 0] },
      { id: 'c4', atom: 'Cl', toward: 'Si', on: 0 },
    ],
    orbitals: [
      {
        /* in-plane O lone pair (σ-type) and σ*(Si–Cl) */
        id: 'homo',
        lobes: [
          { at: 'O', toward: 'Si', len: 0.9, w: 0.5, ph: 1 },
          { at: 'Si', toward: 'O', len: 1.0, w: 0.58, ph: 1 }, { at: 'Si', toward: 'Cl', len: 0.5, w: 0.36, ph: -1 }, { at: 'Cl', toward: 'Si', len: 0.6, w: 0.42, ph: -1 }, { at: 'Cl', away: 'Si', len: 0.8, w: 0.5, ph: 1 },
        ],
        nodes: [{ between: ['Si', 'Cl'], f: 0.42, r: 0.62 }],
      },
    ],
    arrows: [
      { id: 'a1', from: { lp: 'o1' }, to: { bond: ['O', 'Si'] }, side: [0, 1, 0] },
      { id: 'a2', from: { bond: ['Si', 'Cl'] }, to: { atom: 'Cl' }, side: [0, 1, 0], bend: 0.5 },
    ],
    keyframes: [
      {
        title: '烯醇负离子 + Me₃SiCl', pos: F[0], q: { O: '−' }, arrows: ['a1', 'a2'], orbs: ['homo'], ep: 0,
        text: '硬的、亲氧的 Si 与负电荷密度最高的 O 反应（电荷控制）；Si–O 键（约 110 kcal/mol 量级，示意）远强于 Si–C 键，所以只得到 O-硅基化产物。',
        orb: 'O 的面内孤对电子（定性示意）进攻 Si，与 Si–Cl 的 σ*（Si 背面较大的一叶）同相重叠。',
      },
      {
        title: '五配位硅过渡态（TS‡）', ts: true, pos: F[1], bonds: { 'O-Si': 0.5, 'Si-Cl': 0.5 }, lp: { o1: 0.5, c4: 0.4 }, q: { O: 'δ−', Cl: 'δ−' }, arrows: ['a1', 'a2'], orbs: ['homo'], ep: 0.4,
        text: 'Si 为三角双锥（三个甲基在赤道面），O 与 Cl 在轴向。Si 原子半径大，五配位结构比碳上的更稳定，在一些体系中是中间体而不是过渡态（待核实）。',
      },
      {
        title: '硅基烯醇醚 + Cl⁻', pos: F[2], bonds: { 'O-Si': 1, 'Si-Cl': 0 }, lp: { o1: 0, c4: 1 }, q: { Cl: '−' }, ep: 0.85,
        text: 'C=C 保留在原位置，得到硅基烯醇醚（silyl enol ether），烯醇式的位置被“固定”下来，可以分离。',
      },
      {
        title: '产物', pos: F[3], bonds: { 'O-Si': 1, 'Si-Cl': 0 }, lp: { o1: 0, c4: 1 }, q: { Cl: '−' }, ep: 1,
        text: '硅基烯醇醚可再用 MeLi 再生指定位置的烯醇锂，或在 Lewis 酸下作为 Mukaiyama 羟醛反应的亲核试剂。',
      },
    ] as Keyframe[],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.5, type: 'R', label: '烯醇负离子 + Me₃SiCl' },
        { id: 'TS1', x: 0.4, E: 0.7, type: 'TS', label: 'TS‡（O-进攻）' },
        { id: 'P', x: 1, E: 0.14, type: 'P', label: '硅基烯醇醚' },
      ],
    },
  };
}

const C = bodyC();
const rx: Reaction = {
  id: 'enolate-c-o-alkylation',
  module: 'carbonyl',
  ...(C as ReactionBody),
  netCharge: -1,
  view: { target: [0.8, -1.2, 0.3], dir: [0.4, 0.55, 0.73], dist: 17 },
  caveats: ['Na⁺ 与溶剂未画出；实际的烯醇金属盐在 THF 中以聚集体存在。', 'C/O 选择性的溶剂与反离子效应是定性规律，不同体系差别很大（存在争议）。'],
  factors: [
    {
      id: 'el', label: '亲电试剂（Electrophile）', def: 0,
      options: [
        { label: 'CH₃I（软）→ C-烷基化', variant: '', text: '软亲电试剂 CH₃I：轨道控制，与 HOMO 系数大的 C2 反应，得到 C-烷基化产物。' },
        { label: 'Me₃SiCl（硬，亲氧）→ O-硅基化', variant: 'osi', text: '硬的 Si 中心：电荷控制，加上 Si–O 键很强，只发生 O-硅基化。' },
      ],
    },
    {
      id: 'solv', label: '溶剂 / 反离子（Solvent / counterion）', def: 0,
      options: [
        { label: 'THF，Na⁺ / Li⁺（离子对，本例）', text: '金属离子与 O 结合（Li⁺ 最紧密），屏蔽了 O，有利于 C-烷基化。' },
        { label: 'HMPA / DMPU 或 K⁺ + 18-冠-6（“裸”烯醇负离子）', dE: { TS1: -0.12 }, text: '强配位溶剂或大阳离子使烯醇负离子更“裸露”，反应更快；对硬的烷基化试剂（如 Me₂SO₄、MeOTf）O-烷基化比例上升（定性规律，存在争议）。' },
      ],
    },
    {
      id: 'lg', label: '烷基化试剂的离去基团', def: 0,
      options: [
        { label: 'I（软）', text: 'R–I：软，C-烷基化为主。' },
        { label: 'OTs / OSO₂Me（硬）', dE: { TS1: 0.04 }, text: '硬的离去基团使过渡态更“电荷控制”，O-烷基化比例增加（生成烯醇醚）。' },
      ],
    },
  ],
  variantFactor: 'el',
  variants: { osi: bodyO() },
};
export default rx;
