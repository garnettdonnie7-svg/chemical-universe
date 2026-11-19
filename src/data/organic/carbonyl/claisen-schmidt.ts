import type { Reaction } from '../../../engine/types.ts';
import { aldolBody } from './aldol.ts';

/*
 * Crossed aldol condensation: acetone (the only enolisable partner) + benzaldehyde (no α-H, more electrophilic
 * than acetone) with NaOH → (E)-4-phenylbut-3-en-2-one (benzalacetone). Same mechanism and geometry builder as C03.
 */
const rx: Reaction = {
  id: 'claisen-schmidt',
  module: 'carbonyl',
  ...aldolBody({
    ra: 'Me',
    rb: 'Ph',
    equation: 'CH₃COCH₃ + PhCHO →（NaOH，EtOH / H₂O）PhCH(OH)CH₂COCH₃ →（−H₂O）(E)-PhCH=CHCOCH₃（苄叉丙酮）；Na⁺ 未画出，HO⁻ 为催化量',
    titles: [
      '丙酮 + PhCHO + HO⁻', '过渡态 TS1‡（丙酮 α-去质子化）', '丙酮烯醇负离子 + H₂O', '过渡态 TS2‡（进攻苯甲醛）', '烷氧负离子', '过渡态 TS3‡（O-质子化）',
      'β-羟基酮 + HO⁻', '过渡态 TS4‡（再次 α-去质子化）', '烯醇负离子（E1cB 中间体）', '过渡态 TS5‡（HO⁻ 离去）', '(E)-苄叉丙酮 + H₂O + HO⁻',
    ],
    texts: [
      '两种羰基化合物中只有丙酮有 α-H（pKa ≈ 19），所以只有丙酮能生成烯醇负离子；苯甲醛没有 α-H，只能作亲电试剂。',
      '被夺取的 C–H 与 C=O 的 π 体系平行。',
      '丙酮烯醇负离子可以进攻丙酮或苯甲醛；醛的羰基位阻小、亲电性强，而且丙酮自身的羟醛加成平衡不利，所以主要与苯甲醛反应（交叉羟醛的选择性来源）。',
      '烯醇负离子的 C 以 Bürgi–Dunitz 角进攻苯甲醛的羰基碳。',
      '新的 C–C 键形成；苄位碳成为新的手性中心（外消旋）。',
      '烷氧负离子从水中夺取质子，再生 HO⁻。',
      'β-羟基酮（4-羟基-4-苯基丁-2-酮）。在 Claisen–Schmidt 条件下一般不分离，直接脱水。',
      'HO⁻ 夺取羰基与羟基之间的 α-H，同样要求该 C–H 与 C=O 的 π 体系平行。',
      '烯醇负离子中间体；β-C–OH 键与碳负离子的 p 轨道平行（E1cB）。',
      'HO⁻ 离去，形成的 C=C 同时与苯环和 C=O 共轭，驱动力大，脱水在室温即可进行。',
      '(E)-苄叉丙酮：苯基与乙酰基处于反式，整个 Ph–CH=CH–C=O 共轭体系共平面。产物从反应液中析出，进一步推动平衡。苯甲醛过量时，丙酮的另一个甲基可再反应得到二苄叉丙酮。',
    ],
    orb: [
      'α-C–H 的 σ 轨道与 C=O 的 π* 平行（定性示意），去质子后碳负离子立即与 C=O 共轭。',
      '烯醇负离子的 HOMO（α-C 系数最大）与苯甲醛的 C=O π* 同相重叠；苯基共轭使 π* 降低不多，但没有 α-H 的竞争（定性示意）。',
      '碳负离子 p 轨道与 C–OH 的 σ* 平行同相重叠（定性示意）：推出 HO⁻，形成与苯环、羰基都共轭的 C=C。',
    ],
    labels: ['丙酮 + PhCHO + HO⁻', 'TS1‡', '烯醇负离子', 'TS2‡', '烷氧负离子', 'TS3‡', 'β-羟基酮', 'TS4‡', '烯醇负离子', 'TS5‡', '(E)-苄叉丙酮'],
    E: [0.42, 0.68, 0.62, 0.78, 0.48, 0.54, 0.4, 0.62, 0.54, 0.7, 0.12],
  }),
  view: { target: [0.6, -0.6, -1.4], dir: [0.3, 0.68, -0.67], dist: 18 },
  caveats: ['只画一个 HO⁻ 作为质子穿梭体；Na⁺ 和溶剂未画出。', '各步能量高低为定性示意。'],
  factors: [
    {
      id: 'partner', label: '亲电试剂（Electrophile）', def: 0,
      options: [
        { label: '苯甲醛（无 α-H，本例）', text: '苯甲醛不能形成烯醇负离子，只作亲电试剂；交叉产物为主。' },
        { label: '乙醛（有 α-H）', dE: { TS2: 0.04, P: 0.1 }, text: '两种组分都能形成烯醇负离子，也都能作亲电试剂：得到自身缩合与交叉缩合的混合物（最多 4 种产物），选择性差。可改用预先生成的烯醇锂 / 硼烯醇（定向羟醛）。', jump: 'zimmerman-traxler' },
      ],
    },
    {
      id: 'ratio', label: '配比（Stoichiometry）', def: 0,
      options: [
        { label: '丙酮过量', text: '得到单缩合产物苄叉丙酮。' },
        { label: '苯甲醛 2 当量', text: '丙酮的另一个 α-甲基继续反应，得到 (E,E)-二苄叉丙酮（dba）。' },
      ],
    },
    {
      id: 'sub', label: '芳醛取代基（Substituent）', def: 1,
      options: [
        { label: '4-NO₂（吸电子）', dE: { TS2: -0.08, I2: -0.06, TS5: 0.04 }, text: '吸电子基使醛羰基更亲电，加成更快。' },
        { label: 'H（本例）', text: '苯甲醛。' },
        { label: '4-OMe（给电子）', dE: { TS2: 0.07, I2: 0.05, TS5: -0.03 }, text: '给电子基降低羰基的亲电性，加成变慢；但对脱水阶段（形成共轭 C=C）有利。' },
      ],
    },
  ],
};
export default rx;
