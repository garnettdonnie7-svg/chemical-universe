import type { AtomDef, BondDef, Keyframe, LpDef, NoteDef, Reaction, ReactionBody, Vec3 } from '../../../engine/types.ts';
import { D2R, fill2, vadd, vcross, vdot, vfrom, vmul, vnorm, vsub } from '../../../engine/geom.ts';
import { addH } from '../helpers.ts';

type Pos = Record<string, Vec3>;
/*
 * Grignard reagent, two stages (variants):
 *  '' addition: PhMgBr(OMe2) + acetone → acetone O coordinates to Mg → four-centre TS (Ph migrates from Mg to the
 *     carbonyl C, O–Mg becomes the alkoxide bond) → PhC(CH3)2OMgBr(OMe2); H3O+ workup gives 2-phenylpropan-2-ol.
 *  'form' formation on the Mg surface (drawn as 4 Mg atoms; mechanism disputed): Br-atom transfer to surface Mg
 *     (Ph• + •MgBr) → recombination Ph–Mg → PhMgBr. Ether solvation is omitted in this stage.
 * Diethyl ether is drawn as dimethyl ether.
 */
const Z: Vec3 = [0, 0, 1];
const phenyl = (o: Pos, at: string, u: Vec3, inPlane: Vec3) => {
  const v = vnorm(vsub(inPlane, vmul(u, vdot(inPlane, u))));
  const c = vfrom(o.C1, u, 1.39);
  for (let j = 1; j <= 6; j++) {
    const a = (j - 1) * 60 * D2R;
    o['C' + j] = vadd(c, vadd(vmul(u, -1.39 * Math.cos(a)), vmul(v, 1.39 * Math.sin(a))));
    if (j > 1) o['H' + j] = vfrom(o['C' + j], vsub(o['C' + j], c), 1.08);
  }
  void at;
};
const PH_ATOMS: AtomDef[] = [...[1, 2, 3, 4, 5, 6].map((j) => ({ id: 'C' + j, el: 'C' })), ...[2, 3, 4, 5, 6].map((j) => ({ id: 'H' + j, el: 'H' }))];
const PH_BONDS: BondDef[] = [
  { a: 'C1', b: 'C2', o: 2, ref: '@ring' }, { a: 'C2', b: 'C3', o: 1 }, { a: 'C3', b: 'C4', o: 2, ref: '@ring' }, { a: 'C4', b: 'C5', o: 1 }, { a: 'C5', b: 'C6', o: 2, ref: '@ring' }, { a: 'C6', b: 'C1', o: 1 },
  ...[2, 3, 4, 5, 6].map((j) => ({ a: 'C' + j, b: 'H' + j, o: 1 })),
];
const hb = (c: string, hs: string[]): BondDef[] => hs.map((h) => ({ a: c, b: h, o: 1 }));
const B2 = (a: string, b: string) => [a, b] as [string, string];
const mgNote = (t: string): NoteDef[] => [{ id: 'mg', at: 'Mg', off: [-1.2, -1.2, 0.8], text: t }];

/* ---------------- addition ---------------- */
function addition(): Partial<ReactionBody> {
  const memo: Record<string, Vec3> = {};
  /* per frame: Mg–C1, C1···Cc, Mg–Oc, Cc=Oc, sp3 blend at Cc (0 → 1) */
  const T = [
    { mc: 2.12, cc: 3.6, mo: 3.6, co: 1.22, p: 0 },
    { mc: 2.13, cc: 3.3, mo: 2.6, co: 1.22, p: 0 },
    { mc: 2.15, cc: 3.0, mo: 2.08, co: 1.24, p: 0 },
    { mc: 2.4, cc: 2.15, mo: 1.98, co: 1.3, p: 0.5 },
    { mc: 3.3, cc: 1.53, mo: 1.93, co: 1.4, p: 1 },
  ];
  return build();
  function build(): Partial<ReactionBody> {
    const F: Pos[] = T.map((t, s) => {
      const p: Pos = { Mg: [0, 0, 0] };
      /* four-centre plane = xy: Oc above Mg, Cc above C1 */
      p.Oc = vfrom(p.Mg, vnorm([0.25, 1, 0]), t.mo);
      /* Cc from Oc toward +x (carbonyl roughly parallel to Mg–C1) */
      p.Cc = vfrom(p.Oc, [1, -0.12, 0], t.co);
      /* C1: at mc from Mg and cc from Cc, in the xy plane below Cc */
      const d = Math.hypot(...p.Cc);
      const x = (t.mc * t.mc - t.cc * t.cc + d * d) / (2 * d);
      const h = Math.sqrt(Math.max(t.mc * t.mc - x * x, 0));
      const ex = vnorm(p.Cc);
      const ey = vnorm(vcross(Z, ex));
      p.C1 = vadd(vmul(ex, x), vmul(ey, -h));
      /* acetone methyls: trigonal (C=O plane ⟂ xy) → tetrahedral (away from C1) */
      const uO = vnorm(vsub(p.Oc, p.Cc));
      const tri = [vnorm(vadd(vmul(uO, -0.5), vmul(Z, 0.866))), vnorm(vadd(vmul(uO, -0.5), vmul(Z, -0.866)))];
      let tet = fill2(p.Cc, p.Oc, p.C1);
      if (vdot(tet[0], Z) < vdot(tet[1], Z)) tet = [tet[1], tet[0]];
      p.Ma = vfrom(p.Cc, vnorm(vadd(vmul(tri[0], 1 - t.p), vmul(tet[0], t.p))), 1.52);
      p.Mb = vfrom(p.Cc, vnorm(vadd(vmul(tri[1], 1 - t.p), vmul(tet[1], t.p))), 1.52);
      /* before coordination the ketone sits further out */
      if (s === 0) for (const k of ['Oc', 'Cc', 'Ma', 'Mb']) p[k] = vadd(p[k], [0.3, 1.3, 0]);
      /* Br and OMe2 on Mg, out of the four-centre plane */
      p.Br = vfrom(p.Mg, vnorm([-0.55, -0.35, 0.75]), 2.5);
      p.Oe = vfrom(p.Mg, vnorm([-0.55, -0.35, -0.75]), 2.05);
      const ue = vnorm(vsub(p.Oe, p.Mg));
      const pe = vnorm(vcross(ue, Z));
      p.Ce1 = vfrom(p.Oe, vnorm(vadd(vmul(ue, 0.55), vmul(pe, 0.83))), 1.42);
      p.Ce2 = vfrom(p.Oe, vnorm(vadd(vmul(ue, 0.55), vmul(pe, -0.83))), 1.42);
      /* phenyl: ring axis from Mg (or from Cc once bonded) through C1 */
      const u = vnorm(vadd(vmul(vnorm(vsub(p.C1, p.Mg)), 1 - t.p), vmul(vnorm(vsub(p.C1, p.Cc)), t.p)));
      phenyl(p, 'C1', u, [0, 1, 0]);
      return addH(p, [['Cc', 'Ma'], ['Cc', 'Mb'], ['Oe', 'Ce1'], ['Oe', 'Ce2']], { Ma: ['Ha1', 'Ha2', 'Ha3'], Mb: ['Hb1', 'Hb2', 'Hb3'], Ce1: ['He1', 'He2', 'He3'], Ce2: ['He4', 'He5', 'He6'] }, memo);
    });
    const atoms: AtomDef[] = [
      { id: 'Mg', el: 'Mg' }, { id: 'Br', el: 'Br' }, { id: 'Oc', el: 'O' }, { id: 'Oe', el: 'O' }, ...['Cc', 'Ma', 'Mb', 'Ce1', 'Ce2'].map((id) => ({ id, el: 'C' })),
      ...PH_ATOMS, ...['Ha1', 'Ha2', 'Ha3', 'Hb1', 'Hb2', 'Hb3', 'He1', 'He2', 'He3', 'He4', 'He5', 'He6'].map((id) => ({ id, el: 'H' })),
    ];
    const bonds: BondDef[] = [
      { a: 'Mg', b: 'C1', o: 1 }, { a: 'Mg', b: 'Br', o: 1 }, { a: 'Mg', b: 'Oe', o: 1, dative: 'Oe' }, { a: 'Mg', b: 'Oc', o: 0, dative: 'Oc' },
      { a: 'Cc', b: 'Oc', o: 2 }, { a: 'Cc', b: 'Ma', o: 1 }, { a: 'Cc', b: 'Mb', o: 1 }, { a: 'Cc', b: 'C1', o: 0 },
      { a: 'Oe', b: 'Ce1', o: 1 }, { a: 'Oe', b: 'Ce2', o: 1 },
      ...hb('Ma', ['Ha1', 'Ha2', 'Ha3']), ...hb('Mb', ['Hb1', 'Hb2', 'Hb3']), ...hb('Ce1', ['He1', 'He2', 'He3']), ...hb('Ce2', ['He4', 'He5', 'He6']), ...PH_BONDS,
    ];
    const lps: LpDef[] = [
      { id: 'o1', atom: 'Oc', away: 'Cc', ang: 60, az: 0, ref: 'Mg' }, { id: 'o2', atom: 'Oc', away: 'Cc', ang: 60, az: 180, ref: 'Mg' }, { id: 'o3', atom: 'Oc', toward: 'Mg', on: 0 },
      { id: 'e1', atom: 'Oe', away: 'Mg', ang: 60, az: 90, ref: 'Ce1' },
      { id: 'b1', atom: 'Br', away: 'Mg', ang: 70.5, az: 0, hint: [1, 0, 0] }, { id: 'b2', atom: 'Br', away: 'Mg', ang: 70.5, az: 120, hint: [1, 0, 0] }, { id: 'b3', atom: 'Br', away: 'Mg', ang: 70.5, az: 240, hint: [1, 0, 0] },
    ];
    const keyframes: Keyframe[] = [
      {
        title: 'PhMgBr(OMe₂) + 丙酮', pos: F[0], arrows: ['k1'], notes: mgNote('Mg(II)'), ep: 0,
        text: 'C–Mg 键高度极化（碳带部分负电荷），格氏试剂是强亲核试剂、强碱。Mg 由醚配位（图中乙醚画成二甲醚，只画一个）。在溶液中还存在 Schlenk 平衡（2 RMgX ⇌ R₂Mg + MgX₂）。',
      },
      { title: '过渡态 TS1‡（羰基氧配位到 Mg）', ts: true, pos: F[1], bonds: { 'Mg-Oc': 0.5 }, lp: { o1: 0.5 }, arrows: ['k1'], notes: mgNote('Mg(II)'), ep: 0.25, text: 'Mg 作为 Lewis 酸接受羰基氧的孤对电子。' },
      {
        title: '羰基–Mg 配合物', pos: F[2], bonds: { 'Mg-Oc': 1 }, lp: { o1: 0 }, arrows: ['a1', 'a2'], orbs: ['add'], notes: mgNote('Mg(II)'), ep: 0.5,
        text: '配位使羰基碳更亲电，同时把苯基和羰基碳拉近。',
        orb: 'C–Mg σ 键（碳端系数大，定性示意）与配位后 C=O 的 π*（碳端）同相重叠。',
      },
      {
        title: '四中心过渡态（TS2‡）', ts: true, pos: F[3], bonds: { 'Mg-C1': 0.5, 'Cc-C1': 0.5, 'Cc-Oc': 1.5 }, lp: { o3: 0.5 }, q: { Oc: 'δ−', Mg: 'δ+' }, arrows: ['a1', 'a2'], orbs: ['add'], notes: mgNote('Mg(II)'), ep: 0.75,
        text: 'C–Mg 键的电子对转向羰基碳，C=O 的 π 电子移到氧上，O–Mg 键加强（极性的四中心机理）。',
      },
      {
        title: '镁醇盐 PhC(CH₃)₂OMgBr', pos: F[4], bonds: { 'Mg-C1': 0, 'Cc-C1': 1, 'Cc-Oc': 1, 'Mg-Oc': 1 }, lp: { o3: 1 }, q: { Oc: '−', Mg: '+' }, notes: mgNote('Mg(II)'), ep: 1,
        text: 'O–Mg 键以离子性为主（图中 O⁻ / Mg⁺ 只用于记账）。酸化（NH₄Cl / H₃O⁺）后得到 2-苯基丙-2-醇。另一种观点（存在争议）：位阻大的酮或易被还原的芳酮可能经单电子转移（SET）机理加成。',
      },
    ];
    /* Oc's lone pair o1 becomes the dative bond to Mg in I1; it is the same pair → no extra lone pair later */
    return {
      equation: 'PhMgBr + (CH₃)₂C=O →（Et₂O）PhC(CH₃)₂OMgBr →（H₃O⁺）PhC(CH₃)₂OH（图中乙醚画成二甲醚）',
      netCharge: 0, atoms, bonds, lps, keyframes,
      centers: { ring: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'] },
      orbitals: [
        {
          id: 'add',
          lobes: [
            { between: ['Mg', 'C1'], w: 0.42, ph: 1 }, { at: 'C1', toward: 'Cc', len: 0.8, w: 0.48, ph: 1 },
            { at: 'Cc', toward: 'C1', len: 0.85, w: 0.5, ph: 1 }, { at: 'Cc', away: 'C1', len: 0.6, w: 0.42, ph: -1 },
            { at: 'Oc', par: ['Cc', 'C1'], len: 0.5, w: 0.36, ph: -1 }, { at: 'Oc', par: ['C1', 'Cc'], len: 0.5, w: 0.36, ph: 1 },
          ],
          nodes: [{ between: ['Cc', 'Oc'], f: 0.45, r: 0.42 }],
        },
      ],
      arrows: [
        { id: 'k1', from: { lp: 'o1' }, to: { atom: 'Mg' } },
        { id: 'a1', from: { bond: B2('Mg', 'C1') }, to: { bond: B2('Cc', 'C1') }, bend: 0.45 },
        { id: 'a2', from: { bond: B2('Cc', 'Oc') }, to: { atom: 'Oc' }, bend: 0.45 },
      ],
      profile: {
        points: [
          { id: 'R', x: 0, E: 0.6, type: 'R', label: 'RMgX + 酮' },
          { id: 'TS1', x: 0.25, E: 0.62, type: 'TS', label: 'TS1‡' },
          { id: 'I1', x: 0.5, E: 0.5, type: 'I', label: '配合物' },
          { id: 'TS2', x: 0.75, E: 0.72, type: 'TS', label: 'TS2‡（四中心）' },
          { id: 'P', x: 1, E: 0.1, type: 'P', label: '镁醇盐' },
        ],
      },
      view: { target: [0.8, 1.2, 0], dir: [0.25, 0.3, 0.92], dist: 18 },
    };
  }
}

/* ---------------- formation on the Mg surface ---------------- */
function formation(): Partial<ReactionBody> {
  const MGS: Vec3[] = [[-6.2, 0, 0], [-3.1, 0, 0], [0, 0, 0], [3.1, 0, 0]];
  /* per frame: Br position, C1 position (ring axis = C1 away from Br/Mg) */
  const F: Pos[] = [];
  const mk = (Br: Vec3, C1: Vec3, axis: Vec3): Pos => {
    const p: Pos = { Br, C1 };
    MGS.forEach((q, i) => (p['Mg' + (i + 1)] = q));
    phenyl(p, 'C1', axis, Z);
    return p;
  };
  const up: Vec3 = [0, 1, 0];
  F.push(mk([0, 3.0, 0], [0, 4.9, 0], up));
  F.push(mk([0, 2.7, 0], [0.3, 4.95, 0], vnorm([0.15, 1, 0])));
  /* Br on Mg3; Ph• turns its σ radical toward Mg3 */
  const dPh = vnorm([0.75, 0.66, 0]);
  F.push(mk([-1.4, 2.1, 0], vfrom([0, 0, 0], dPh, 3.6), dPh));
  F.push(mk([-1.4, 2.1, 0], vfrom([0, 0, 0], dPh, 2.75), dPh));
  F.push(mk([-1.4, 2.1, 0], vfrom([0, 0, 0], dPh, 2.15), dPh));
  const atoms: AtomDef[] = [...[1, 2, 3, 4].map((i) => ({ id: 'Mg' + i, el: 'Mg' })), { id: 'Br', el: 'Br' }, ...PH_ATOMS];
  const bonds: BondDef[] = [
    { a: 'Mg1', b: 'Mg2', o: 1 }, { a: 'Mg2', b: 'Mg3', o: 1 }, { a: 'Mg3', b: 'Mg4', o: 1 },
    { a: 'C1', b: 'Br', o: 1 }, { a: 'Mg3', b: 'Br', o: 0 }, { a: 'Mg3', b: 'C1', o: 0 }, ...PH_BONDS,
  ];
  const lps: LpDef[] = [
    { id: 'b1', atom: 'Br', away: 'C1', ang: 70.5, az: 0, hint: [1, 0, 0] }, { id: 'b2', atom: 'Br', away: 'C1', ang: 70.5, az: 120, hint: [1, 0, 0] }, { id: 'b3', atom: 'Br', away: 'C1', ang: 70.5, az: 240, hint: [1, 0, 0] },
    { id: 'mg', atom: 'Mg3', toward: 'Br', e: 2 },
    { id: 'm1', atom: 'Mg3', toward: 'C1', e: 1, on: 0 },
    { id: 'cr', atom: 'C1', e: 1, toward: 'Mg3', on: 0 },
  ];
  const exc = { Mg1: 'metal', Mg2: 'metal', Mg3: 'metal', Mg4: 'metal' } as const;
  const sn = (t: string): NoteDef[] => [{ id: 'mg', at: 'Mg3', off: [0.6, -1.0, 1.0], text: t }];
  const keyframes: Keyframe[] = [
    {
      title: '溴苯 + 镁表面', pos: F[0], exceptions: exc, notes: sn('Mg(0)'), arrows: ['f1', 'f2', 'f3'], ep: 0,
      text: '格氏试剂在镁的表面上生成（镁需要活化：碘、1,2-二溴乙烷或研磨，去掉氧化层）。图中表面画成 4 个 Mg 原子。表面上的机理细节存在争议，一般认为经过单电子转移与自由基中间体。',
    },
    { title: '过渡态 TS1‡（电子 / Br 原子转移到表面）', ts: true, pos: F[1], bonds: { 'C1-Br': 0.5, 'Mg3-Br': 0.5 }, lp: { mg: 0.5, m1: 0.5, cr: 0.5 }, notes: sn('Mg(0)→Mg(I)'), arrows: ['f1', 'f2', 'f3'], ep: 0.25, text: '镁把一个电子交给 C–Br 的 σ*（或先形成芳基卤自由基负离子），C–Br 键断裂。' },
    {
      title: '苯基自由基 + 表面 •MgBr', pos: F[2], bonds: { 'C1-Br': 0, 'Mg3-Br': 1 }, lp: { mg: 0, m1: 1, cr: 1 }, lpSpec: { b1: { away: 'Mg3', ang: 70.5, az: 0, hint: [0, 0, 1] }, b2: { away: 'Mg3', ang: 70.5, az: 120, hint: [0, 0, 1] }, b3: { away: 'Mg3', ang: 70.5, az: 240, hint: [0, 0, 1] } },
      radicals: ['C1', 'Mg3'], exceptions: { ...exc, C1: 'radical' }, notes: sn('Mg(I)'), arrows: ['c1', 'c2'], orbs: ['somo'], ep: 0.5,
      orb: '苯基自由基是 σ 自由基：单电子在 C1 的 sp² 杂化轨道上（环平面内，定性示意），与 Mg 上的单电子轨道重叠成 C–Mg 键。',
      text: '苯基 σ 自由基（单电子在环平面内）与表面上的 •MgBr。自由基大多在表面附近迅速结合；少量会扩散进溶液，生成联苯等副产物（存在争议）。',
    },
    { title: '过渡态 TS2‡（自由基结合）', ts: true, pos: F[3], bonds: { 'Mg3-C1': 0.5 }, lp: { m1: 0.5, cr: 0.5 }, radicals: [], notes: sn('Mg(I)→Mg(II)'), arrows: ['c1', 'c2'], ep: 0.75, text: '两个单电子配对形成 C–Mg 键。' },
    {
      title: 'PhMgBr（表面上）', pos: F[4], bonds: { 'Mg3-C1': 1 }, lp: { m1: 0, cr: 0 }, exceptions: exc, notes: sn('Mg(II)'), ep: 1,
      text: '生成的 PhMgBr 被乙醚溶剂化，从表面进入溶液（切换“阶段”查看它对丙酮的加成）。',
    },
  ];
  return {
    equation: 'PhBr + Mg（Et₂O）→ PhMgBr（表面过程，机理存在争议）',
    netCharge: 0, atoms, bonds, lps, keyframes,
    centers: { ring: ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'] },
    orbitals: [{ id: 'somo', lobes: [{ at: 'C1', toward: 'Mg3', len: 0.9, w: 0.52, ph: 1 }, { at: 'C1', away: 'Mg3', len: 0.35, w: 0.28, ph: -1 }, { at: 'Mg3', toward: 'C1', len: 0.9, w: 0.55, ph: 1 }] }],
    arrows: [
      { id: 'f1', half: true, from: { lp: 'mg' }, to: { bond: B2('Mg3', 'Br') }, bend: 0.4 },
      { id: 'f2', half: true, from: { bond: B2('C1', 'Br') }, to: { bond: B2('Mg3', 'Br') }, bend: 0.5 },
      { id: 'f3', half: true, from: { bond: B2('C1', 'Br') }, to: { atom: 'C1' }, bend: 0.6 },
      { id: 'c1', half: true, from: { lp: 'cr' }, to: { bond: B2('Mg3', 'C1') }, bend: 0.4 },
      { id: 'c2', half: true, from: { lp: 'm1' }, to: { bond: B2('Mg3', 'C1') }, bend: -0.4 },
    ],
    profile: {
      points: [
        { id: 'R', x: 0, E: 0.62, type: 'R', label: 'PhBr + Mg' },
        { id: 'TS1', x: 0.25, E: 0.76, type: 'TS', label: 'TS1‡（SET）' },
        { id: 'I1', x: 0.5, E: 0.5, type: 'I', label: 'Ph• + •MgBr' },
        { id: 'TS2', x: 0.75, E: 0.52, type: 'TS', label: 'TS2‡' },
        { id: 'P', x: 1, E: 0.18, type: 'P', label: 'PhMgBr' },
      ],
    },
    view: { target: [-1.2, 2.4, 0], dir: [0.2, 0.25, 0.95], dist: 18 },
  };
}

const A = addition();
const rx: Reaction = {
  id: 'grignard',
  module: 'organometallic',
  ...(A as ReactionBody),
  caveats: ['乙醚画成二甲醚（加成阶段只画一个配体）；Schlenk 平衡与聚集体未画出。', '生成阶段：镁表面画成 4 个 Mg 原子，表面上的单电子转移细节存在争议。'],
  factors: [
    {
      id: 'stage', label: '阶段（Stage）', def: 0,
      options: [
        { label: '① 对丙酮加成', variant: '', text: '极性的四中心加成（主流观点）。' },
        { label: '② 格氏试剂的生成（Mg 表面）', variant: 'form', text: '溴苯在镁表面经单电子转移生成 PhMgBr（存在争议）。' },
      ],
    },
    {
      id: 'sub', label: '底物（Substrate）', def: 0,
      options: [
        { label: '酮（本例）→ 叔醇', text: '加成后得到叔醇。' },
        { label: '酯 → 叔醇（加两次）', dE: { TS2: -0.04 }, text: '第一次加成后失去烷氧基生成酮，酮比酯更活泼，立即再加成一次。' },
        { label: '有 α-H 的大位阻酮', dE: { TS2: 0.1 }, text: '格氏试剂作为碱夺取 α-H（烯醇化）或经六元环负氢转移把酮还原，加成产物减少。', jump: 'enolate-control' },
      ],
    },
    {
      id: 'protic', label: '质子性官能团', def: 0,
      options: [
        { label: '无（本例）', text: '必须用无水醚、无质子溶剂。' },
        { label: '有 O–H / N–H / 末端炔 C–H', dE: { TS2: 0.3 }, text: '格氏试剂先被质子化（酸碱反应远快于加成），生成 Ph–H。' },
      ],
    },
  ],
  variantFactor: 'stage',
  variants: { form: formation() },
};
export default rx;
