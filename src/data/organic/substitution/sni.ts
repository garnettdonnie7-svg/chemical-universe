import type { LpMode, NoteDef, Reaction, Vec3 } from '../../../engine/types.ts';
import { merge, tet3, vadd, vdot, vfrom, vlerp, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { SUBST } from '../helpers.ts';

type Pos = Record<string, Vec3>;
type Kind = 'H' | 'Me' | 'Et' | 'Pr';

/* (R)-2-butanol: H, methyl, ethyl around C; O on +x */
const G: { id: string; k: Kind; phi: number }[] = [
  { id: 'Hc', k: 'H', phi: 90 },
  { id: 'M', k: 'Me', phi: 210 },
  { id: 'E', k: 'Et', phi: 330 },
];
const core = (th: number): Pos => {
  const p: Pos = { C: [0, 0, 0] };
  G.forEach((g) => SUBST.grow(p, g.id, [0, 0, 0], SUBST.sd(th, g.phi), g.k));
  return p;
};
const Oa0: Vec3 = [1.43, 0, 0];
const hd = vnorm([0.326, -0.945, 0]);
const u = vnorm([0.335, 0.47, 0.816]); // direction of the O lone pair along which S approaches
const T = tet3(u, [0, 1, 0], 0).slice().sort((a, b) => b[2] - a[2]);
const tOs = T[0];
const tCl = [T[1], T[2]].sort((a, b) => b[0] - a[0])[0];
const flip = (t: Vec3) => vnorm(vsub(t, vmul(u, 2 * vdot(t, u))));
const flat = (t: Vec3) => vnorm(vsub(t, vmul(u, vdot(t, u))));
const ROH = (th: number): Pos => merge(core(th), { Oa: Oa0, Ho: vfrom(Oa0, hd, 0.97) });
const S0 = vfrom(Oa0, u, 3.2);
const S1 = vfrom(Oa0, u, 2.15);
const S2 = vfrom(Oa0, u, 1.65);
const S4 = vfrom(Oa0, u, 1.62);
const HCl: Pos = { Ho: vadd(vfrom(Oa0, hd, 4.6), [0, 0, -1.2]), Cl2: vadd(vfrom(Oa0, hd, 5.87), [0, 0, -1.2]) };
const an4: Pos = { Oa: Oa0, S: S4, Os: vfrom(S4, tOs, 1.43), Cl1: vfrom(S4, tCl, 2.07) };
const an6: Pos = { Oa: [2.6, 1.3, 0], S: [3.72, 0.3, 0], Cl1: [2.6, -1.5, 0] };
an6.Os = vfrom(an6.S, [0.45, 0.15, 0.88], 1.43);
const an5: Pos = {};
for (const k in an4) an5[k] = vlerp(an4[k], an6[k], 0.4);
an5.Oa = [2.05, 0.45, 0.1];
const S7: Vec3 = [4.2, 0.9, 0.1];
const an7: Pos = { S: S7, Oa: vfrom(S7, [-0.6, 0.75, 0], 1.47), Os: vfrom(S7, [0.4, 0.1, 0.9], 1.43), Cl1: [2.3, -0.45, 0] };
const S8: Vec3 = [4.9, 1.9, 0.4];
const so2: Pos = { S: S8, Oa: vfrom(S8, [-0.86, 0.5, 0], 1.43), Os: vfrom(S8, [0.86, 0.5, 0], 1.43) };
const P: Pos[] = [
  merge(ROH(109.47), { S: S0, Os: vfrom(S0, flip(tOs), 1.43), Cl1: vfrom(S0, flip(tCl), 2.07), Cl2: vfrom(S0, u, 2.07) }),
  merge(ROH(109.47), { S: S1, Os: vfrom(S1, flat(tOs), 1.43), Cl1: vfrom(S1, flat(tCl), 2.07), Cl2: vfrom(S1, u, 2.45) }),
  merge(ROH(109.47), { S: S2, Os: vfrom(S2, tOs, 1.43), Cl1: vfrom(S2, tCl, 2.07), Cl2: [3.0, -2.6, 3.4] }),
  merge(core(109.47), an4, { Ho: vfrom(Oa0, hd, 1.25), Cl2: vfrom(Oa0, hd, 2.8) }),
  merge(core(109.47), an4, HCl),
  merge(core(100), an5, HCl),
  merge(core(90), an6, HCl),
  merge(core(100), an7, HCl),
  merge(core(109.47), so2, { Cl1: [1.79, 0, 0] }, HCl),
];
const cfg = (t: string): NoteDef[] => [{ id: 'cfg', at: 'C', off: [0, -2.1, 0.9], text: t }];
const away = (L: string, from: string, hint: Vec3): Record<string, LpMode> => {
  const o: Record<string, LpMode> = {};
  [0, 120, 240].forEach((az, i) => (o[L + (i + 1)] = { away: from, ang: 70.5, az, hint }));
  return o;
};
const CAT = { C: 'carbocation' as const };

const rx: Reaction = {
  id: 'sni',
  module: 'substitution',
  netCharge: 0,
  equation: '(R)-CH₃CH₂CH(OH)CH₃ + SOCl₂ → (R)-CH₃CH₂CHClCH₃ + SO₂ + HCl（无碱，构型保持）',
  view: { target: [1.6, 0, 0.8], dir: [-0.25, 0.6, 1], dist: 18 },
  atoms: [
    { id: 'C', el: 'C' },
    ...G.flatMap((g) => SUBST.atoms(g.id, g.k)),
    { id: 'Oa', el: 'O' }, { id: 'Ho', el: 'H' }, { id: 'S', el: 'S' }, { id: 'Os', el: 'O' }, { id: 'Cl1', el: 'Cl' }, { id: 'Cl2', el: 'Cl' },
  ],
  bonds: [
    ...G.flatMap((g) => SUBST.bonds('C', g.id, g.k)),
    { a: 'C', b: 'Oa', o: 1 }, { a: 'Oa', b: 'Ho', o: 1 }, { a: 'Oa', b: 'S', o: 0 }, { a: 'S', b: 'Os', o: 2 }, { a: 'S', b: 'Cl1', o: 1 },
    { a: 'S', b: 'Cl2', o: 1 }, { a: 'Cl2', b: 'Ho', o: 0 }, { a: 'C', b: 'Cl1', o: 0 },
  ],
  lps: [
    { id: 'oa1', atom: 'Oa', toward: 'S' },
    { id: 'oa2', atom: 'Oa', opp: ['C', 'Ho', 'S'] },
    { id: 'oa3', atom: 'Oa', toward: 'Ho', on: 0 },
    { id: 'oa4', atom: 'Oa', toward: 'C', on: 0 },
    { id: 'Osa', atom: 'Os', away: 'S', ang: 60, az: 0, hint: [0, 0, 1] },
    { id: 'Osb', atom: 'Os', away: 'S', ang: 60, az: 180, hint: [0, 0, 1] },
    { id: 'sL', atom: 'S', opp: ['Os', 'Cl1', 'Cl2'] },
    ...[1, 2, 3].map((i) => ({ id: 'c1' + i, atom: 'Cl1', away: 'S', ang: 70.5, az: (i - 1) * 120, hint: [0, 0, 1] as Vec3 })),
    ...[1, 2, 3].map((i) => ({ id: 'c2' + i, atom: 'Cl2', away: 'S', ang: 70.5, az: (i - 1) * 120, hint: [0, 0, 1] as Vec3 })),
    { id: 'c24', atom: 'Cl2', toward: 'S', on: 0 },
  ],
  orbitals: [
    {
      id: 'nuS',
      lobes: [
        { at: 'Oa', toward: 'S', len: 1.0, w: 0.55, ph: -1 }, { at: 'S', away: 'Cl2', len: 1.15, w: 0.65, ph: -1 }, { at: 'S', toward: 'Cl2', len: 0.55, w: 0.38, ph: 1 },
        { at: 'Cl2', toward: 'S', len: 0.7, w: 0.48, ph: -1 }, { at: 'Cl2', away: 'S', len: 0.95, w: 0.6, ph: 1 },
      ],
      nodes: [{ between: ['S', 'Cl2'], f: 0.42, r: 0.75 }],
    },
    {
      id: 'cp',
      lobes: [{ at: 'C', dir: [1, 0, 0], len: 1.3, w: 0.78, ph: 1 }, { at: 'C', dir: [-1, 0, 0], len: 1.3, w: 0.78, ph: -1 }, { at: 'Cl1', toward: 'C', len: 0.85, w: 0.55, ph: 1 }],
      nodes: [{ at: 'C', normal: [1, 0, 0], r: 1.0 }],
    },
  ],
  arrows: [
    { id: 'f1', from: { lp: 'oa1' }, to: { atom: 'S' } },
    { id: 'f2', from: { bond: ['S', 'Cl2'] }, to: { atom: 'Cl2' }, bend: 0.5 },
    { id: 'f3', from: { lp: 'c24' }, to: { atom: 'Ho' } },
    { id: 'f4', from: { bond: ['Oa', 'Ho'] }, to: { atom: 'Oa' }, bend: 0.4 },
    { id: 'f5', from: { bond: ['C', 'Oa'] }, to: { atom: 'Oa' }, side: [0, 0, 1], bend: 0.5 },
    { id: 'f6', from: { lp: 'oa4' }, to: { bond: ['Oa', 'S'] }, bend: 0.45 },
    { id: 'f7', from: { bond: ['S', 'Cl1'] }, to: { atom: 'C' }, side: [0, 0, -1] },
  ],
  keyframes: [
    {
      title: '反应物（Reactants）', pos: P[0], arrows: ['f1', 'f2'], orbs: ['nuS'], notes: cfg('(R)'), ep: 0,
      text: '(R)-2-丁醇与亚硫酰氯（thionyl chloride, SOCl₂）。第一阶段：醇氧进攻硫，生成氯亚硫酸酯（alkyl chlorosulfite）。',
      orb: '醇氧的孤对电子（HOMO）与 S–Cl 的 σ* 重叠（S 与 Cl 之间有节面），进攻方向与离去的 Cl 相对。',
    },
    {
      title: 'O 进攻 S（TS1‡）', ts: true, pos: P[1], bonds: { 'Oa-S': 0.5, 'S-Cl2': 0.5 }, lp: { oa1: 0.4, c24: 0.4 }, lpSpec: { sL: { opp: ['Os', 'Cl1'] } }, q: { Oa: 'δ+', Cl2: 'δ−' }, arrows: ['f1', 'f2'], orbs: ['nuS'], notes: cfg('(R)'), ep: 0.12,
      text: 'O–S 键形成、S–Cl 键断裂，硫为三角双锥过渡态（图中画成一步）。',
    },
    {
      title: '质子化的氯亚硫酸酯（I₁）', pos: P[2], bonds: { 'Oa-S': 1, 'S-Cl2': 0 }, lp: { oa1: 0, c24: 1 },
      lpSpec: merge<Record<string, LpMode>>({ sL: { opp: ['Oa', 'Os', 'Cl1'] }, c24: { toward: 'Ho' } }, away('c2', 'Ho', [0, 0, 1])), q: { Oa: '+', Cl2: '−' }, arrows: ['f3', 'f4'], notes: cfg('(R)'), ep: 0.24,
      text: 'O 带正电荷，Cl⁻ 离开硫。随后 Cl⁻ 夺取 O 上的质子。',
    },
    {
      title: '去质子（TS2‡）', ts: true, pos: P[3], bonds: { 'Oa-Ho': 0.5, 'Cl2-Ho': 0.5 }, lp: { c24: 0.4, oa3: 0.4 }, q: { Oa: 'δ+', Cl2: 'δ−' }, arrows: ['f3', 'f4'], notes: cfg('(R)'), ep: 0.34,
      text: 'H⁺ 从氧转移到 Cl⁻，生成 HCl。',
    },
    {
      title: '氯亚硫酸酯（Alkyl chlorosulfite）', pos: P[4], bonds: { 'Oa-Ho': 0, 'Cl2-Ho': 1 }, lp: { c24: 0, oa3: 1 }, lpSpec: { oa2: { tet: ['C', 'S'], k: 0 }, oa3: { tet: ['C', 'S'], k: 1 } }, arrows: ['f5'], notes: cfg('(R)'), ep: 0.46,
      text: 'ROS(O)Cl 是可以分离的中间体。到这里碳上的键都没有变化，构型仍为 (R)。第二阶段：C–O 键异裂。',
    },
    {
      title: 'C–O 异裂（TS3‡，决速步）', ts: true, pos: P[5], bonds: { 'C-Oa': 0.5 }, lp: { oa4: 0.4 }, q: { C: 'δ+', Oa: 'δ−' }, arrows: ['f5'], orbs: ['cp'], ep: 0.62,
      text: 'C–O 键断裂，电子对留在氧上，生成碳正离子与氯亚硫酸根（⁻OS(O)Cl）。这是第二阶段的决速步。',
    },
    {
      title: '紧密离子对（Intimate ion pair）', pos: P[6], bonds: { 'C-Oa': 0 }, lp: { oa4: 1 }, q: { C: '+', Oa: '−' }, arrows: ['f6', 'f7'], orbs: ['cp'], notes: cfg('离子对'), exceptions: CAT, ep: 0.75,
      text: '阴离子来不及离开，仍贴在碳正离子原来连氧的那一面；阴离子中的 Cl 就近位于这一面。',
      orb: '碳正离子的空 p 轨道两叶等价（灰色圆盘为节面），但离子对中只有正面一叶旁边有 Cl，因此 Cl 从正面与空 p 轨道成键，碳构型保持。',
    },
    {
      title: 'Cl 从正面转移（TS4‡）', ts: true, pos: P[7], bonds: { 'C-Cl1': 0.5, 'S-Cl1': 0.5, 'Oa-S': 1.5 }, lp: { oa4: 0.5 }, q: { C: 'δ+', Cl1: 'δ−', Oa: 'δ−' }, arrows: ['f6', 'f7'], orbs: ['cp'], ep: 0.85,
      text: 'O⁻ 的孤对电子形成 S=O 双键，S–Cl 键的电子对随 Cl 转到碳上，同时放出 SO₂。',
    },
    {
      title: '产物（Products）', pos: P[8], bonds: { 'C-Cl1': 1, 'S-Cl1': 0, 'Oa-S': 2 }, lp: { oa4: 0 },
      lpSpec: merge<Record<string, LpMode>>(
        { oa2: { away: 'S', ang: 60, az: 0, ref: 'Os' }, oa3: { away: 'S', ang: 60, az: 180, ref: 'Os' }, sL: { opp: ['Oa', 'Os'] } },
        away('c1', 'C', [0, 1, 0]),
      ),
      notes: cfg('(R)：构型保持'), ep: 1,
      text: '得到 (R)-2-氯丁烷、SO₂ 和 HCl。Cl 占据原来 OH 的位置，净结果构型保持（retention）；气体 SO₂ 逸出使反应不可逆。',
    },
  ],
  profile: {
    points: [
      { id: 'R', x: 0, E: 0.38, type: 'R', label: '反应物' },
      { id: 'TS1', x: 0.12, E: 0.62, type: 'TS', label: 'TS1‡' },
      { id: 'I1', x: 0.24, E: 0.45, type: 'I', label: 'I₁' },
      { id: 'TS2', x: 0.34, E: 0.5, type: 'TS', label: 'TS2‡' },
      { id: 'I2', x: 0.46, E: 0.22, type: 'I', label: 'ROS(O)Cl' },
      { id: 'TS3', x: 0.62, E: 0.8, type: 'TS', label: 'TS3‡' },
      { id: 'I3', x: 0.75, E: 0.62, type: 'I', label: '离子对' },
      { id: 'TS4', x: 0.85, E: 0.66, type: 'TS', label: 'TS4‡' },
      { id: 'P', x: 1, E: 0.02, type: 'P', label: '产物' },
    ],
  },
  factors: [
    {
      id: 'add', label: '添加剂（Additive）', def: 0,
      options: [
        { label: '无（本例）', text: '无碱时，氯亚硫酸酯分解经紧密离子对，Cl 从原 C–O 键所在的同一面进入，构型保持。' },
        { label: '吡啶（pyridine）', dE: { TS1: -0.06, TS2: -0.08 }, text: '吡啶中和 HCl，加快氯亚硫酸酯的生成；同时溶液中有游离 Cl⁻（吡啶盐酸盐），Cl⁻ 从背面以 SN2 方式进攻氯亚硫酸酯（或其吡啶盐），结果是构型翻转。', jump: 'sn2' },
      ],
    },
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '仲烷基（本例）', text: '仲碳正离子可以形成紧密离子对，SNi 可行。' },
        { label: '仲苄基（如 1-苯乙醇）', dE: { TS3: -0.12, I3: -0.14, TS4: -0.1 }, text: '苄基碳正离子被共振稳定，离解更容易；SNi 构型保持的经典例子多属于这类底物。' },
        { label: '伯烷基', dE: { TS3: 0.3, I3: 0.35, TS4: 0.3 }, text: '伯碳正离子极不稳定，离子对路径很难；伯醇与 SOCl₂ 主要经 Cl⁻ 的 SN2 进攻。', jump: 'sn2' },
      ],
    },
  ],
  caveats: [
    '存在争议：经典 SNi 写法把 Cl 的转移描述为紧密离子对中的“正面递送”。也有观点认为，在醚类溶剂（如二氧六环）中观察到的构型保持来自溶剂参与造成的两次翻转。不同底物和溶剂下机理可能不同，本动画按主流教材的离子对 SNi 写法表示。',
    '第一阶段（醇进攻 S、Cl⁻ 离去）在硫上可能经加成–消除，也可能一步完成，教材写法不一；图中画成一步。',
    '加热或底物能生成很稳定的碳正离子时，离子对可能解离，部分走 SN1，产物发生外消旋。',
  ],
};
export default rx;
