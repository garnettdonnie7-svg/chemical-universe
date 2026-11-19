import type { Reaction } from '../../../engine/types.ts';
import { aldolBody } from './aldol.ts';

/*
 * Knoevenagel condensation: PhCHO + CH2(CO2Et)2 with catalytic piperidine → PhCH=C(CO2Et)2.
 * Drawn on the enolate (aldol-type) pathway with the shared aldol builder: A = diethyl malonate
 * (C1a ester, second ester in the Ha1 slot), B = benzaldehyde, proton shuttle = piperidine / piperidinium.
 */
const rx: Reaction = {
  id: 'knoevenagel',
  module: 'carbonyl',
  ...aldolBody({
    ra: 'OEt',
    h1: 'CO2Et',
    rb: 'Ph',
    base: 'pip',
    equation: 'PhCHO + CH₂(CO₂Et)₂ →（哌啶，催化量；加热，−H₂O）PhCH=C(CO₂Et)₂（苄叉丙二酸二乙酯）',
    titles: [
      'PhCHO + 丙二酸二乙酯 + 哌啶', '过渡态 TS1‡（哌啶夺取活泼亚甲基 H）', '烯醇负离子 + 哌啶鎓', '过渡态 TS2‡（C–C 键形成）', '烷氧负离子 + 哌啶鎓', '过渡态 TS3‡（O-质子化）',
      'β-羟基二酯 + 哌啶', '过渡态 TS4‡（再次去质子化）', '烯醇负离子（E1cB 中间体）', '过渡态 TS5‡（HO⁻ 离去）', '苄叉丙二酸二乙酯 + HO⁻ + 哌啶鎓',
    ],
    texts: [
      '丙二酸二乙酯的 CH₂ 夹在两个酯基之间（活泼亚甲基，pKa ≈ 13）。哌啶是弱碱（共轭酸 pKa ≈ 11），只需催化量，就能维持少量烯醇负离子；强碱（如 NaOEt）反而会引起醛的副反应。',
      '被夺取的 C–H 与酯 C=O 的 π 体系平行。',
      '烯醇负离子的负电荷离域在两个酯羰基上，亲核性比简单酮烯醇负离子弱，但足以进攻醛的羰基（醛比酮活泼，所以 Knoevenagel 多用醛）。',
      '烯醇负离子的中心碳以 Bürgi–Dunitz 角进攻苯甲醛的羰基碳。',
      '新的 C–C 键形成，得到烷氧负离子。',
      '烷氧负离子从哌啶鎓夺取质子，再生哌啶（催化剂）。',
      'β-羟基二酯。中心碳上还剩一个酸性很强的 H。',
      '哌啶再夺取这个 H；它同样与酯 C=O 的 π 体系平行。',
      '烯醇负离子中间体；β-位 C–OH 键与碳负离子的 p 轨道平行（E1cB）。',
      'HO⁻ 离去，形成的 C=C 与苯环和两个酯基都共轭，脱水不可逆，把整个反应拉向产物。',
      '苄叉丙二酸二乙酯（两个酯基相同，没有 E/Z 问题）。HO⁻ 与哌啶鎓结合生成 H₂O 和哌啶，哌啶被再生。另一种观点（存在争议）：哌啶先与醛缩合成亚胺离子，烯醇负离子进攻的是亚胺离子，最后消除哌啶；本页按烯醇负离子路径画出。',
    ],
    orb: [
      'α-C–H 的 σ 轨道与两个酯 C=O 的 π* 平行（定性示意），去质子后负电荷离域到两个羰基上，所以酸性强。',
      '烯醇负离子的 HOMO（中心碳系数大）与苯甲醛 C=O 的 π* 同相重叠（定性示意）。',
      '碳负离子 p 轨道与 C–OH 的 σ* 平行同相重叠（定性示意）：推出 HO⁻，形成共轭的 C=C。',
    ],
    labels: ['反应物', 'TS1‡', '烯醇负离子', 'TS2‡', '烷氧负离子', 'TS3‡', 'β-羟基二酯', 'TS4‡', '烯醇负离子', 'TS5‡', '苄叉丙二酸酯'],
    E: [0.42, 0.62, 0.54, 0.74, 0.5, 0.56, 0.38, 0.58, 0.5, 0.76, 0.18],
  }),
  view: { target: [0, -0.4, -1.2], dir: [0.3, 0.68, -0.67], dist: 21 },
  caveats: ['图中哌啶画成 NH₃ / NH₄⁺（同为胺碱，省略碳骨架）；哌啶鎓与 HO⁻ 之间的最后中和只在说明中描述。', '产物中与苯基同侧的酯基和苯环都扭出 C=C 平面（空间位阻）。', '各步能量高低为定性示意；机理的另一种观点（亚胺离子路径）见最后一帧说明（存在争议）。'],
  factors: [
    {
      id: 'ch2', label: '活泼亚甲基化合物', def: 0,
      options: [
        { label: '丙二酸二乙酯（pKa ≈ 13，本例）', text: '哌啶即可使之部分去质子化。' },
        { label: '丙二腈 / Meldrum 酸（pKa ≈ 5–11）', dE: { TS1: -0.08, I1: -0.1, TS2: -0.04 }, text: '酸性更强，烯醇负离子更容易生成，反应在更温和的条件下进行。' },
        { label: '乙酸乙酯（pKa ≈ 25）', dE: { TS1: 0.35, I1: 0.38, TS2: 0.35 }, text: '只有一个活化基团，哌啶无法生成足量烯醇负离子，Knoevenagel 条件下不反应。' },
      ],
    },
    {
      id: 'base', label: '催化剂（Catalyst）', def: 0,
      options: [
        { label: '哌啶（弱碱，催化量）', text: '温和，醛不发生自身羟醛缩合或 Cannizzaro 反应。' },
        { label: 'NaOEt（强碱）', text: '会引起酯缩合、醛的副反应；Knoevenagel 一般用弱的胺类碱。', jump: 'claisen-condensation' },
      ],
    },
    {
      id: 'doebner', label: 'Doebner 改进', def: 0,
      options: [
        { label: '丙二酸二乙酯（本例）', text: '产物保留两个酯基。' },
        { label: '丙二酸 + 吡啶（Doebner）', text: '缩合后丙二酸结构在加热下脱羧，直接得到 (E)-肉桂酸 PhCH=CHCO₂H。', jump: 'malonic-acetoacetic' },
      ],
    },
  ],
};
export default rx;
