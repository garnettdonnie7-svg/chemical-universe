import type { Reaction, Vec3, LpDef } from '../../../engine/types.ts';
import { merge, vfrom, vmul, vnorm, vadd } from '../../../engine/geom.ts';
import { AR, BISULF, RING, pz } from '../helpers.ts';

const { dUp, dDn } = RING;
const Y: Vec3 = [0, 1, 0];
const Z: Vec3 = [0, 0, 1];
const C1 = AR.C1;
const a = vmul(dDn, -1);
const ring = AR.ring([2, 3, 4, 5, 6]);
/* nitro / nitronium: u = C1->N direction; beta = angle of each O from u (90 = linear NO2+) */
const nitro = (N: Vec3, u: Vec3, beta: number, d: number) => {
  const c = Math.cos((beta * Math.PI) / 180);
  const s = Math.sin((beta * Math.PI) / 180);
  return { N, O1: vfrom(N, vadd(vmul(u, c), vmul(Z, s)), d), O2: vfrom(N, vadd(vmul(u, c), vmul(Z, -s)), d) };
};
const [H1a, H1t, H1c] = AR.H1;
const d2 = vnorm([0.42, 0.91, 0]);
const d5 = vnorm([0.8, 0.6, 0]);
const Ob6 = vfrom(C1, dDn, 4.7);
const B = BISULF.at;
const P = [
  merge(ring, { H1: H1a }, nitro([1.9, 4.9, 0], Y, 90, 1.15), B(vfrom(H1a, dDn, 4.6))),
  merge(ring, { H1: H1a }, nitro(vfrom(C1, [0.12, 1, 0], 3.0), Y, 90, 1.15), B(vfrom(H1a, dDn, 4.2))),
  merge(ring, { H1: H1t }, nitro(vfrom(C1, d2, 1.95), d2, 74, 1.19), B(vfrom(H1t, dDn, 3.4))),
  merge(ring, { H1: H1c }, nitro(vfrom(C1, dUp, 1.5), dUp, 62.5, 1.22), B(vfrom(H1c, dDn, 3.0))),
  merge(ring, { H1: H1c }, nitro(vfrom(C1, dUp, 1.5), dUp, 62.5, 1.22), B(vfrom(H1c, dDn, 2.25))),
  merge(ring, { H1: vfrom(C1, dDn, 1.4) }, nitro(vfrom(C1, d5, 1.48), d5, 62.5, 1.22), B(vfrom(C1, dDn, 2.65))),
  merge(ring, { H1: vfrom(Ob6, a, 0.97) }, nitro(vfrom(C1, [1, 0, 0], 1.47), [1, 0, 0], 62.5, 1.22), B(Ob6)),
];
const HOMO = [2, 1, -1, -2, -1, 1];
const lpO = (O: string): LpDef[] => [
  { id: O + 'a', atom: O, away: 'N', ang: 60, az: 0, ref: 'C1' },
  { id: O + 'b', atom: O, away: 'N', ang: 60, az: 180, ref: 'C1' },
];
const qW = { ...AR.qW, N: '+', O1: '−', Ob: '−' };

const rx: Reaction = {
  id: 'nitration',
  module: 'substitution',
  netCharge: 0,
  equation: 'C₆H₆ + NO₂⁺ + HSO₄⁻ → C₆H₅NO₂ + H₂SO₄（NO₂⁺ 由 HNO₃ / 浓 H₂SO₄ 生成）',
  view: { target: [1.6, -0.1, 0], dir: [0.2, 0.4, 1], dist: 20 },
  atoms: AR.atoms([1, 2, 3, 4, 5, 6]).concat([{ id: 'N', el: 'N' }, { id: 'O1', el: 'O' }, { id: 'O2', el: 'O' }], BISULF.atoms),
  bonds: AR.bonds([1, 2, 3, 4, 5, 6]).concat([{ a: 'C1', b: 'N', o: 0 }, { a: 'N', b: 'O1', o: 2 }, { a: 'N', b: 'O2', o: 2 }], BISULF.bonds),
  centers: AR.centers,
  lps: [...lpO('O1'), { id: 'O1c', atom: 'O1', away: 'N', ang: 90, az: 90, ref: 'C1', on: 0 }, ...lpO('O2'), ...BISULF.lps],
  orbitals: [
    {
      id: 'homo',
      lobes: HOMO.flatMap((c, i) => pz('C' + (i + 1), Math.sign(c) as 1 | -1, 0.5 + 0.32 * Math.abs(c), 0.42 + 0.12 * Math.abs(c))),
      nodes: [{ at: '@ring', normal: [1, 0, 0], r: 1.9 }],
    },
    { id: 'lumo', lobes: [...pz('N', -1, 1.15, 0.7), ...pz('O1', 1, 0.68, 0.46), ...pz('O2', 1, 0.68, 0.46)] },
    AR.orb.wh(),
    AR.orb.ch('H1'),
    AR.orb.aro(),
  ],
  arrows: [
    { id: 'n1', from: { bond: ['C1', 'C2'], off: [0, 0.38, 0] }, to: { atom: 'N' }, side: [0.3, 0, 1] },
    { id: 'n2', from: { bond: ['N', 'O1'] }, to: { atom: 'O1' }, side: [0, 1, 0], bend: 0.5 },
    { id: 'n3', from: { lp: 'obN' }, to: { atom: 'H1' }, side: [1, 0, 0] },
    { id: 'n4', from: { bond: ['C1', 'H1'] }, to: { bond: ['C1', 'C2'], off: [0, -0.25, 0] }, side: [0.4, -0.5, 0.8], bend: 0.45 },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], q: { N: '+', Ob: '−' }, ep: 0,
      text: '亲电试剂硝酰正离子（nitronium ion, NO₂⁺）由预平衡生成：HNO₃ + 2 H₂SO₄ ⇌ NO₂⁺ + H₃O⁺ + 2 HSO₄⁻（未在 3D 中显示）。HSO₄⁻ 随后充当碱。',
    },
    {
      title: 'π 电子进攻（π attack）', pos: P[1], q: { N: '+', Ob: '−' }, arrows: ['n1', 'n2'], orbs: ['homo', 'lumo'], ep: 0.13,
      text: '苯环 C1=C2 的 π 电子对进攻 NO₂⁺ 的 N；同时一个 N=O 的 π 电子对移到 O 上，避免 N 超过八隅体。进攻前可能先形成 π 络合物（图中省略）。',
      orb: '芳环 π 体系的 HOMO（简并 e₁g 轨道之一，C1、C4 系数最大，灰色圆盘为垂直于环的节面）与 NO₂⁺ 的 LUMO（π*，主要分布在 N 上）同相重叠。NO₂⁺ 的 LUMO 能量低，与芳环 HOMO 能差小，所以相互作用强。',
    },
    {
      title: '过渡态 1（TS1‡，决速步）', ts: true, pos: P[2], bonds: { 'C1-N': 0.5, 'C1-C2': 1.5, 'N-O1': 1.5 }, lp: { O1c: 0.5 }, q: { N: '+', O1: 'δ−', '@ring': 'δ+', Ob: '−' }, arrows: ['n1', 'n2'], orbs: ['homo', 'lumo'], ep: 0.27,
      text: 'C1–N 键部分形成，芳香性开始丧失。这是全反应能垒最高的一步，即决速步（rate-determining step）。',
    },
    {
      title: 'σ 络合物（Wheland 中间体, arenium ion）', pos: P[3], bonds: { 'C1-N': 1, 'N-O1': 1, ...AR.wh }, lp: { O1c: 1 }, q: qW, orbs: ['wh'], ep: 0.5,
      text: 'C1 变为 sp³，同时连有 H 和 NO₂；正电荷离域在 C2、C4、C6（相对 C1 的邻、对位）。图中键级 1.5 的虚线表示离域，不是固定的单双键。',
      orb: AR.whText,
    },
    {
      title: '碱接近（Base approaches）', pos: P[4], q: qW, arrows: ['n3', 'n4'], orbs: ['ch'], ep: 0.57,
      text: 'HSO₄⁻ 的氧孤对电子进攻 C1 上的 H；C1–H 键的电子对流回环中，重新形成 C1=C2 π 键。',
      orb: AR.chText,
    },
    {
      title: '过渡态 2（TS2‡）', ts: true, pos: P[5], bonds: { 'C1-H1': 0.5, 'Ob-H1': 0.5, 'C1-C2': 1.5 }, lp: { obN: 0.4 }, q: { N: '+', O1: '−', '@pd': 'δ+', Ob: 'δ−' }, arrows: ['n3', 'n4'], orbs: ['ch'], ep: 0.7,
      text: 'C–H 断裂与 O–H 形成同步进行。此步能垒低，通常观察不到明显的一级动力学同位素效应（kH/kD ≈ 1），说明 C–H 断裂不在决速步。',
    },
    {
      title: '产物（Products）', pos: P[6], bonds: { 'C1-H1': 0, 'Ob-H1': 1, ...AR.kek }, lp: { obN: 0 }, q: { N: '+', O1: '−' }, orbs: ['aro'], ep: 1,
      text: '恢复芳香性，得到硝基苯（nitrobenzene）与 H₂SO₄。净结果是 NO₂ 取代 H：恢复芳香性的驱动力使反应走取代而不是加成。',
      orb: AR.aroText,
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.3, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.27, E: 0.86, type: 'TS', label: 'TS1‡' },
      { id: 'I', x: 0.5, E: 0.55, type: 'I', label: 'σ 络合物' },
      { id: 'TS2', x: 0.7, E: 0.63, type: 'TS', label: 'TS2‡' },
      { id: 'P', x: 1, E: 0.08, type: 'P', label: '产物' },
    ],
  },
  factors: [
    { id: 'sub', label: '环上已有取代基（Substituent）', def: 0, options: [{ label: 'H（苯）' }, { label: 'CH₃（甲苯）' }, { label: 'OCH₃（苯甲醚）' }, { label: 'Cl（氯苯）' }, { label: 'NO₂（硝基苯）' }] },
    { id: 'pos', label: '进攻位置（Position of attack）', def: 2, options: [{ label: '邻位（ortho）' }, { label: '间位（meta）' }, { label: '对位（para）' }] },
    { id: 'iso', label: '被取代的氢（Isotope）', def: 0, options: [{ label: 'C–H' }, { label: 'C–D' }] },
  ],
  evalFactors(sel) {
    const S = [
      { d: { o: 0, m: 0, p: 0 }, t: '苯：无取代基，作为比较基准。', p: null as null | Record<string, string> },
      {
        d: { o: -0.1, m: -0.03, p: -0.11 }, t: '甲基通过超共轭和诱导效应给电子，活化芳环（activating），邻对位定位。',
        p: { o: '邻位进攻：σ 络合物有一个共振式把正电荷放在连 CH₃ 的碳上（叔碳正离子式），更稳定。', m: '间位进攻：正电荷不落在连 CH₃ 的碳上，稳定作用小，间位产物很少。', p: '对位进攻：同样有叔碳正离子共振式，且没有邻位的空阻。' },
      },
      {
        d: { o: -0.22, m: 0.02, p: -0.25 }, t: '甲氧基氧上的孤对电子通过共振强烈给电子（共振给电子强于吸电子诱导），强活化（strongly activating），邻对位定位。',
        p: { o: '邻位进攻：多一个氧鎓离子共振式（各原子都满足八隅体），σ 络合物显著稳定。', m: '间位进攻：O 的孤对电子不能与正电荷共轭，只剩吸电子诱导效应，略不利。', p: '对位进攻：同样有氧鎓离子共振式且空阻小，通常为主产物。' },
      },
      {
        d: { o: 0.07, m: 0.1, p: 0.06 }, t: 'Cl 的吸电子诱导效应强于给电子共振效应，总体钝化（deactivating），但为邻对位定位。',
        p: { o: '邻位进攻：Cl 的孤对电子可通过共振稳定正电荷（氯鎓式），比间位有利。', m: '间位进攻：得不到 Cl 孤对电子的共振稳定，只受诱导钝化，最不利。', p: '对位进攻：与邻位相同的共振稳定，且空阻小。' },
      },
      {
        d: { o: 0.3, m: 0.19, p: 0.31 }, t: '硝基通过诱导和共振强烈吸电子，强钝化（strongly deactivating），间位定位。',
        p: { o: '邻位进攻：有一个共振式把正电荷放在与 N⁺ 直接相连的碳上（两个正电荷相邻），σ 络合物极不稳定。', m: '间位进攻：正电荷从不落在连 NO₂ 的碳上，三种位置中最不坏，所以间位定位（meta-directing）。', p: '对位进攻：与邻位一样有正电荷相邻的不利共振式。' },
      },
    ][sel.sub];
    const pos = (['o', 'm', 'p'] as const)[sel.pos];
    const d = S.d[pos];
    const dE: Record<string, number> = { TS1: d, I: d * 0.95, TS2: d * 0.6 };
    const lines = [{ f: '取代基', t: S.t }, { f: '进攻位置', t: S.p ? S.p[pos] : '苯的六个位置等价，没有定位选择问题。' }];
    if (sel.iso === 1) {
      dE.TS2 += 0.05;
      lines.push({ f: '同位素', t: 'C–D 键零点能更低，TS2 略升高；但 TS2 仍远低于 TS1，总速率几乎不变（kH/kD ≈ 1）。' });
    } else lines.push({ f: '同位素', t: 'C–H：C–H 断裂发生在 TS2，不在决速步。' });
    return { dE, lines, jumps: [] };
  },
  caveats: [
    '在 NO₂⁺ 形成 σ 键之前，体系可能先形成 π 络合物（或电荷转移络合物）。有研究提出经单电子转移生成自由基离子对的路径；它是否为独立中间体、在多大程度上参与，目前仍有讨论（存在争议）。本动画按主流教材的两步极性机理表示。',
    '对于高度活化的底物（如苯甲醚），硝化可能快到接近扩散控制，此时进攻位置的选择性可能不再完全由 σ 络合物稳定性决定（待核实）。',
    '能量剖面只画出 NO₂⁺ 进攻以后的部分；NO₂⁺ 的生成是快速预平衡。',
  ],
};
export default rx;
