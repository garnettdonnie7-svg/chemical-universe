import type { Keyframe, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, fill1, fill2, lerp, tet3, vadd, vcross, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';

type Pos = Record<string, Vec3>;
const X: Vec3 = [1, 0, 0];
const Z: Vec3 = [0, 0, 1];
const O0: Vec3 = [0, 0, 0];
/* carbonyl C1 at the origin, C=O along +y, the α-carbon C2 lower left, R (H or CH3) lower right; the nucleophile adds from +z */
const sO: Vec3 = [0, 1, 0];
const sM = vnorm([-0.866, -0.5, 0]);
const sE = vnorm([0.866, -0.5, 0]);
const tA = (s: Vec3, m: number) => vnorm(vlerp(s, vsub(vmul(s, 0.943), vmul(Z, 1 / 3)), m));
/* Bürgi–Dunitz approach (about 107° from C=O) */
const dNu = vnorm([0, -0.29, 0.96]);
const methyl = (C: Vec3, d: Vec3, pre: string, roll = 60): Pos => {
  const o: Pos = {};
  tet3(d, Z, roll).forEach((h, k) => (o[pre + (k + 1)] = vfrom(C, h, 1.09)));
  return o;
};
/** phenyl on atom A along d, ring plane spanned by d and (X ⟂ d) */
function phenyl(A: Vec3, d: Vec3): Pos {
  const v = vnorm(vsub(X, vmul(d, vdot(X, d))));
  const Ci = vfrom(A, d, 1.51);
  const Cr = vfrom(Ci, d, 1.39);
  const o: Pos = {};
  for (let k = 0; k < 6; k++) {
    const th = k * 60 * D2R;
    const r = vnorm(vadd(vmul(d, -Math.cos(th)), vmul(v, Math.sin(th))));
    o['Cp' + (k + 1)] = vfrom(Cr, r, 1.39);
    if (k) o['Hp' + (k + 1)] = vfrom(Cr, r, 2.47);
  }
  return o;
}
const PH_ATOMS = [...[1, 2, 3, 4, 5, 6].map((k) => ({ id: 'Cp' + k, el: 'C' })), ...[2, 3, 4, 5, 6].map((k) => ({ id: 'Hp' + k, el: 'H' }))];
const phBonds = (at: string) => [
  { a: at, b: 'Cp1', o: 1 }, ...[1, 2, 3, 4, 5, 6].map((k) => ({ a: 'Cp' + k, b: 'Cp' + ((k % 6) + 1), o: k % 2 ? 2 : 1, ref: '@ring' })),
  ...[2, 3, 4, 5, 6].map((k) => ({ a: 'Cp' + k, b: 'Hp' + k, o: 1 })),
];

/* ================= Felkin–Anh: (S)-2-phenylpropanal + MeMgBr ================= */
/**
 * swap = false: Felkin–Anh TS (L = Ph perpendicular, anti to Nu; Nu passes the small group H; CH3 "inside" near C=O)
 * swap = true : the other Felkin–Anh conformer (Nu passes CH3) → minor (anti-Felkin) diastereomer
 */
function faFrame(m: number, dO: number, dNuC: number, mgT: number, swap: boolean): Pos {
  const C2 = vfrom(O0, tA(sM, m), 1.52);
  const u = vnorm(C2);
  const t = tet3(u, vmul(Z, -1), 0); // t[0]: perpendicular, on the face opposite the nucleophile
  const [tin, tout] = vdot(t[1], sO) > vdot(t[2], sO) ? [t[1], t[2]] : [t[2], t[1]];
  const dMe = swap ? tout : tin;
  const dH = swap ? tin : tout;
  const Oc = vfrom(O0, tA(sO, m), dO);
  const CM = vfrom(C2, dMe, 1.53);
  const Cme = vfrom(O0, tA(dNu, 0), dNuC);
  /* Mg bound to the carbonyl O, holding the methyl it delivers (four-centre arrangement) and Br */
  const Mg = vlerp(vadd(Oc, [0, 0.62, 1.95]), vadd(Oc, [0.2, 1.3, 1.5]), mgT);
  const Br = vfrom(Mg, vnorm(vsub(vsub(Mg, Oc), vmul(vnorm(vsub(Cme, Mg)), 0.6))), 2.45);
  return {
    C1: O0, Oc, H1: vfrom(O0, tA(sE, m), 1.1), C2, H2: vfrom(C2, dH, 1.09), CM, ...methyl(CM, dMe, 'HM'), ...phenyl(C2, t[0]),
    Mg, Br, Cme, ...methyl(Cme, vnorm(vsub(Cme, O0)), 'Hn', 0),
  };
}
const FA_ATOMS = [
  { id: 'C1', el: 'C' }, { id: 'Oc', el: 'O' }, { id: 'H1', el: 'H' }, { id: 'C2', el: 'C' }, { id: 'H2', el: 'H' },
  { id: 'CM', el: 'C' }, { id: 'HM1', el: 'H' }, { id: 'HM2', el: 'H' }, { id: 'HM3', el: 'H' }, ...PH_ATOMS,
  { id: 'Mg', el: 'Mg' }, { id: 'Br', el: 'Br' }, { id: 'Cme', el: 'C' }, { id: 'Hn1', el: 'H' }, { id: 'Hn2', el: 'H' }, { id: 'Hn3', el: 'H' },
];
const FA_BONDS = [
  { a: 'C1', b: 'Oc', o: 2 }, { a: 'C1', b: 'H1', o: 1 }, { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C2', b: 'CM', o: 1 },
  { a: 'CM', b: 'HM1', o: 1 }, { a: 'CM', b: 'HM2', o: 1 }, { a: 'CM', b: 'HM3', o: 1 }, ...phBonds('C2'),
  { a: 'Oc', b: 'Mg', o: 1, dative: 'Oc' }, { a: 'Mg', b: 'Br', o: 1 }, { a: 'Mg', b: 'Cme', o: 1 }, { a: 'C1', b: 'Cme', o: 0 },
  { a: 'Cme', b: 'Hn1', o: 1 }, { a: 'Cme', b: 'Hn2', o: 1 }, { a: 'Cme', b: 'Hn3', o: 1 },
];
const faFrames = (swap: boolean): Keyframe[] => [
  {
    title: swap ? '另一 Felkin–Anh 构象（Nu 经过 CH₃）' : 'Felkin–Anh 构象（Nu 经过 H）', pos: faFrame(0, 1.22, 3.1, 0, swap), arrows: ['a1', 'a2'], orbs: ['fa'], ep: 0,
    text: swap
      ? '大基团 Ph 仍垂直于羰基平面、与进攻方向反式，但 CH₃ 与 H 交换了位置：亲核试剂沿 Bürgi–Dunitz 角进攻时要擦过 CH₃，位阻更大。'
      : '最大的基团 Ph 垂直于羰基平面，位于亲核试剂进攻方向的反面；中等基团 CH₃ 靠近羰基氧一侧，最小的 H 位于进攻轨迹旁。MeMgBr 的 Mg 与羰基氧配位（Lewis 酸活化）。',
    orb: 'C2–Ph 的 σ* 与羰基 π* 处于反式共平面，二者混合使 LUMO 降低（Anh 的解释）；亲核试剂的 HOMO（C–Mg σ 键，碳端）沿约 107° 与 π* 在碳上的大叶重叠，因而进攻方向必然偏向 C2 的一侧。',
  },
  {
    title: '过渡态（TS‡）', ts: true, pos: faFrame(0.45, 1.28, 2.25, 0.5, swap), bonds: { 'C1-Cme': 0.5, 'Mg-Cme': 0.5, 'C1-Oc': 1.5 }, lp: { oc3: 0.5 }, q: { Oc: 'δ−', Cme: 'δ−' }, arrows: ['a1', 'a2'], orbs: ['fa'], ep: 0.45,
    text: swap ? '甲基擦过 C2 上的 CH₃，过渡态较高：生成的是次要非对映异构体。' : '甲基擦过 C2 上的 H，过渡态较低：生成主要非对映异构体（Felkin 产物）。',
  },
  {
    title: swap ? '次要产物（anti-Felkin）' : '主要产物（Felkin 产物）', pos: faFrame(1, 1.4, 1.53, 1, swap), bonds: { 'C1-Cme': 1, 'Mg-Cme': 0, 'C1-Oc': 1 }, lp: { oc3: 1 }, q: { Oc: '−', Mg: '+' }, ep: 1,
    text: swap
      ? '得到 3-苯基-2-丁醇的另一个非对映异构体（次要）。两种产物的比例由两个过渡态的能量差决定。'
      : '烷氧基镁水解后得到 3-苯基-2-丁醇的主要非对映异构体：新 OH 与 C2 上 Ph 的相对构型由“Nu 从 Ph 的反面、擦过 H 进攻”决定。',
  },
];
const FA: Partial<ReactionBody> = {
  netCharge: 0,
  equation: '(S)-PhCH(CH₃)CHO + CH₃MgBr → PhCH(CH₃)CH(OMgBr)CH₃（Felkin 产物为主）',
  view: { target: [-0.6, 0.6, 0.4], dir: [0.8, 0.45, 0.45], dist: 18 },
  atoms: FA_ATOMS,
  bonds: FA_BONDS,
  centers: { ring: ['Cp1', 'Cp2', 'Cp3', 'Cp4', 'Cp5', 'Cp6'] },
  lps: [
    { id: 'oc1', atom: 'Oc', away: 'C1', ang: 60, az: 180, ref: 'H1' }, { id: 'oc3', atom: 'Oc', away: 'C1', ang: 70, az: 0, ref: 'H1', on: 0 },
    { id: 'br1', atom: 'Br', away: 'Mg', ang: 70.5, az: 0 }, { id: 'br2', atom: 'Br', away: 'Mg', ang: 70.5, az: 120 }, { id: 'br3', atom: 'Br', away: 'Mg', ang: 70.5, az: 240 },
  ],
  orbitals: [
    {
      id: 'fa',
      lobes: [
        { at: 'C1', dir: [0, 0, 1], len: 1.15, w: 0.7, ph: 1 }, { at: 'C1', dir: [0, 0, -1], len: 1.15, w: 0.7, ph: -1 },
        { at: 'Oc', dir: [0, 0, 1], len: 0.55, w: 0.42, ph: -1 }, { at: 'Oc', dir: [0, 0, -1], len: 0.55, w: 0.42, ph: 1 },
        { at: 'C2', away: 'Cp1', len: 0.75, w: 0.45, ph: 1 }, { at: 'Cme', toward: 'C1', len: 0.9, w: 0.55, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'Oc'], f: 0.55, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { bond: ['Mg', 'Cme'] }, to: { bond: ['C1', 'Cme'] }, side: [1, 0, 0], bend: 0.5 },
    { id: 'a2', from: { bond: ['C1', 'Oc'] }, to: { atom: 'Oc' }, side: [1, 0, 0], bend: 0.4 },
  ],
  keyframes: faFrames(false),
  profile: { points: [{ id: 'R', x: 0, E: 0.5, type: 'R', label: '反应物' }, { id: 'TS', x: 0.45, E: 0.75, type: 'TS', label: 'TS‡（Felkin）' }, { id: 'P', x: 1, E: 0.15, type: 'P', label: '主要产物' }] },
};
const AFA: Partial<ReactionBody> = {
  keyframes: faFrames(true),
  profile: { points: [{ id: 'R', x: 0, E: 0.5, type: 'R', label: '反应物' }, { id: 'TS', x: 0.45, E: 0.85, type: 'TS', label: 'TS‡（anti-Felkin）' }, { id: 'P', x: 1, E: 0.17, type: 'P', label: '次要产物' }] },
};

/* ================= chelation control: 3-methoxy-2-butanone + MeMgBr (MgBr2 chelate) ================= */
function chFrame(m: number, dO: number, dNuC: number, k: number): Pos {
  const C2 = vfrom(O0, tA(sM, m), 1.52);
  const Oc = vfrom(O0, tA(sO, m), dO);
  /* OMe syn-periplanar to C=O, so that Mg can bridge both oxygens (five-membered chelate) */
  const u = vnorm(vsub(O0, C2));
  const inPl = vnorm(vsub(vmul(vnorm([-0.76, 0.65, 0]), 1), vmul(Z, m * 0.12)));
  const Om = vfrom(C2, inPl, 1.42);
  const [fa, fb] = fill2(C2, O0, Om);
  const dH = fa[2] > fb[2] ? fa : fb; // H on the face of attack (+z), CH3 underneath
  const dMe = fa[2] > fb[2] ? fb : fa;
  const CM = vfrom(C2, dMe, 1.53);
  const Mg: Vec3 = [-1.75, 2.15, -0.1 * m];
  const Cmo = vfrom(Om, fill1(Om, C2, Mg), 1.42);
  const Cme = vfrom(O0, dNu, dNuC);
  const Mg2 = vadd(vfrom(Cme, vnorm([0.35, 0.45, 0.82]), lerp(2.15, 3.6, k)), [0, 0, 0]);
  void u;
  return {
    C1: O0, Oc, CR: vfrom(O0, tA(sE, m), 1.5), ...methyl(vfrom(O0, tA(sE, m), 1.5), tA(sE, m), 'HR', 90),
    C2, H2: vfrom(C2, dH, 1.09), CM, ...methyl(CM, dMe, 'HM', 0), Om, Cmo, ...methyl(Cmo, vnorm(vsub(Cmo, Om)), 'HO'),
    Mg, Brx: vadd(Mg, vmul(vnorm([-0.45, 0.55, 0.7]), 2.45)), Bry: vadd(Mg, vmul(vnorm([-0.45, 0.55, -0.7]), 2.45)),
    Cme, ...methyl(Cme, vnorm(vsub(Cme, O0)), 'Hn', 0), Mg2, Brz: vfrom(Mg2, vnorm(vsub(Mg2, Cme)), 2.45),
  };
}
void vcross;
const CH: Partial<ReactionBody> = {
  netCharge: 0,
  equation: 'CH₃COCH(OCH₃)CH₃ + CH₃MgBr（Mg 螯合）→ 螯合控制产物（anti-Felkin）',
  view: { target: [-0.9, 0.6, 0.6], dir: [0.2, 0.4, 1], dist: 18 },
  atoms: [
    { id: 'C1', el: 'C' }, { id: 'Oc', el: 'O' }, { id: 'CR', el: 'C' }, { id: 'HR1', el: 'H' }, { id: 'HR2', el: 'H' }, { id: 'HR3', el: 'H' },
    { id: 'C2', el: 'C' }, { id: 'H2', el: 'H' }, { id: 'CM', el: 'C' }, { id: 'HM1', el: 'H' }, { id: 'HM2', el: 'H' }, { id: 'HM3', el: 'H' },
    { id: 'Om', el: 'O' }, { id: 'Cmo', el: 'C' }, { id: 'HO1', el: 'H' }, { id: 'HO2', el: 'H' }, { id: 'HO3', el: 'H' },
    { id: 'Mg', el: 'Mg' }, { id: 'Brx', el: 'Br' }, { id: 'Bry', el: 'Br' },
    { id: 'Cme', el: 'C' }, { id: 'Hn1', el: 'H' }, { id: 'Hn2', el: 'H' }, { id: 'Hn3', el: 'H' }, { id: 'Mg2', el: 'Mg' }, { id: 'Brz', el: 'Br' },
  ],
  bonds: [
    { a: 'C1', b: 'Oc', o: 2 }, { a: 'C1', b: 'CR', o: 1 }, { a: 'C1', b: 'C2', o: 1 }, { a: 'C2', b: 'H2', o: 1 }, { a: 'C2', b: 'CM', o: 1 }, { a: 'C2', b: 'Om', o: 1 }, { a: 'Om', b: 'Cmo', o: 1 },
    ...['1', '2', '3'].flatMap((x) => [{ a: 'CR', b: 'HR' + x, o: 1 }, { a: 'CM', b: 'HM' + x, o: 1 }, { a: 'Cmo', b: 'HO' + x, o: 1 }, { a: 'Cme', b: 'Hn' + x, o: 1 }]),
    { a: 'Oc', b: 'Mg', o: 1, dative: 'Oc' }, { a: 'Om', b: 'Mg', o: 1, dative: 'Om' }, { a: 'Mg', b: 'Brx', o: 1 }, { a: 'Mg', b: 'Bry', o: 1 },
    { a: 'Mg2', b: 'Cme', o: 1 }, { a: 'Mg2', b: 'Brz', o: 1 }, { a: 'C1', b: 'Cme', o: 0 },
  ],
  centers: {},
  lps: [
    { id: 'oc1', atom: 'Oc', away: 'C1', ang: 60, az: 180, ref: 'CR' }, { id: 'oc3', atom: 'Oc', away: 'C1', ang: 70, az: 0, ref: 'CR', on: 0 },
    { id: 'om1', atom: 'Om', opp: ['C2', 'Cmo', 'Mg'] },
    ...(['Brx', 'Bry', 'Brz'] as const).flatMap((B) => [0, 120, 240].map((az, i) => ({ id: B + 'L' + i, atom: B, away: B === 'Brz' ? 'Mg2' : 'Mg', ang: 70.5, az }))),
  ],
  orbitals: [
    {
      id: 'chel',
      lobes: [
        { at: 'C1', dir: [0, 0, 1], len: 1.15, w: 0.7, ph: 1 }, { at: 'C1', dir: [0, 0, -1], len: 1.15, w: 0.7, ph: -1 },
        { at: 'Oc', dir: [0, 0, 1], len: 0.55, w: 0.42, ph: -1 }, { at: 'Oc', dir: [0, 0, -1], len: 0.55, w: 0.42, ph: 1 },
        { at: 'Cme', toward: 'C1', len: 0.9, w: 0.55, ph: 1 },
      ],
      nodes: [{ between: ['C1', 'Oc'], f: 0.55, r: 0.6 }],
    },
  ],
  arrows: [
    { id: 'a1', from: { bond: ['Mg2', 'Cme'] }, to: { bond: ['C1', 'Cme'] }, side: [1, 0, 0], bend: 0.5 },
    { id: 'a2', from: { bond: ['C1', 'Oc'] }, to: { atom: 'Oc' }, side: [1, 0, 0], bend: 0.4 },
  ],
  keyframes: [
    {
      title: '镁螯合物（Chelate）', pos: chFrame(0, 1.23, 3.2, 0), arrows: ['a1', 'a2'], orbs: ['chel'], ep: 0,
      text: 'Mg 同时与羰基氧和 α-甲氧基的氧配位，形成刚性的五元螯合环：OMe 被固定在与 C=O 同侧的平面内，C2 上剩下的 H 与 CH₃ 分处羰基平面两侧。',
      orb: '螯合使 C=O 的 π*（LUMO）能量进一步降低；亲核试剂只能从位阻小的 H 一侧接近 π* 在碳上的大叶。',
    },
    {
      title: '过渡态（TS‡）', ts: true, pos: chFrame(0.45, 1.29, 2.25, 0.4), bonds: { 'C1-Cme': 0.5, 'Mg2-Cme': 0.5, 'C1-Oc': 1.5 }, lp: { oc3: 0.5 }, q: { Oc: 'δ−', Cme: 'δ−' }, arrows: ['a1', 'a2'], orbs: ['chel'], ep: 0.45,
      text: '甲基从 H 一侧（CH₃ 的反面）进攻。',
    },
    {
      title: '螯合控制产物（anti-Felkin）', pos: chFrame(1, 1.4, 1.53, 1), bonds: { 'C1-Cme': 1, 'Mg2-Cme': 0, 'C1-Oc': 1 }, lp: { oc3: 1 }, q: { Oc: '−', Mg2: '+' }, ep: 1,
      text: '得到与 Felkin–Anh 模型预测相反的非对映异构体（Cram 螯合模型）。若把 OMe 换成不能螯合的大基团（如 OTBDPS），或用不螯合的金属，产物又回到 Felkin–Anh 选择性。',
    },
  ],
  profile: { points: [{ id: 'R', x: 0, E: 0.45, type: 'R', label: '螯合物' }, { id: 'TS', x: 0.45, E: 0.7, type: 'TS', label: 'TS‡（螯合）' }, { id: 'P', x: 1, E: 0.12, type: 'P', label: '螯合产物' }] },
};

const rx: Reaction = {
  id: 'felkin-anh',
  module: 'addition',
  ...(FA as ReactionBody),
  caveats: [
    'Felkin–Anh、Cram（开链）与 Cram 螯合模型的适用范围存在争议：极性 α-取代基（如卤素、烷氧基）在不螯合时还可用极性 Felkin–Anh 或 Cornforth 模型解释；图中只画最常用的两种情形。',
    '格氏试剂在溶液中以 Schlenk 平衡的多种形式（RMgX、R₂Mg、二聚体）存在，图中简化为一个 CH₃MgBr；Mg 的溶剂配位未画出。',
    '非对映选择性的具体比例随底物、试剂、溶剂和温度变化（待核实）；能量差只作定性示意。',
  ],
  factors: [
    {
      id: 'path', label: '模型 / 路径（Model）', def: 0,
      options: [
        { label: 'Felkin–Anh：Nu 经过 H（主）', variant: 'fa', text: 'L 垂直且与 Nu 反式，Nu 擦过最小的基团进攻：主要非对映异构体。' },
        { label: 'Felkin–Anh：Nu 经过 CH₃（次）', variant: 'afa', text: '同样 L 反式，但 Nu 要擦过中等基团，过渡态较高：次要异构体。' },
        { label: 'α-烷氧基酮 + 螯合（Cram 螯合）', variant: 'chel', text: 'Mg 把两个氧固定在同一平面，Nu 从 H 一侧进攻，得到 anti-Felkin 产物。' },
      ],
    },
    {
      id: 'nu', label: '亲核试剂体积（Nucleophile size）', def: 0,
      options: [
        { label: 'CH₃MgBr（本例）', text: '选择性中等。' },
        { label: '体积更大的试剂（如 i-PrMgBr、L-Selectride）', dE: { TS: 0.03 }, text: '对 M/S 的大小差异更敏感，Felkin 选择性一般提高（示意）。' },
      ],
    },
  ],
  variantFactor: 'path',
  variants: { fa: FA, afa: AFA, chel: CH },
};
export default rx;
