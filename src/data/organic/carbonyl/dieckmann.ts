import type { Reaction } from '../../../engine/types.ts';
import { claisenBody } from './claisen-condensation.ts';

/*
 * Intramolecular Claisen: diethyl adipate (EtO2C–C2H2–C3H2–C4H2–C5H2–CO2Et) + NaOEt → enolate of
 * ethyl 2-oxocyclopentane-1-carboxylate. Same builder as C06 with the C3–C4 tether closing a five-membered ring
 * (C2a = C2, C1b = C6, C5 = the former CH3 position of B).
 */
const rx: Reaction = {
  id: 'dieckmann',
  module: 'carbonyl',
  ...claisenBody({
    ring: true,
    equation: '己二酸二乙酯 + NaOEt → 2-氧代环戊烷甲酸乙酯的钠盐 + EtOH；H₃O⁺ 酸化后得到 2-氧代环戊烷甲酸乙酯（Na⁺ 未画出）',
    titles: [
      '己二酸二乙酯 + EtO⁻', '过渡态 TS1‡（C2 去质子化）', '酯烯醇负离子 + EtOH', '过渡态 TS2‡（成环，进攻 C6 酯基）', '环状四面体中间体', '过渡态 TS3‡（EtO⁻ 离去）',
      '2-氧代环戊烷甲酸乙酯 + EtO⁻', '过渡态 TS4‡（夺取环上两羰基之间的 H）', '稳定的环状烯醇负离子 + EtOH',
    ],
    texts: [
      '同一分子中有两个酯基。EtO⁻ 夺取 C2 上的 α-H（与 C=O 的 π 体系平行的那个），生成少量酯烯醇负离子。',
      '与分子间 Claisen 缩合相同的去质子化步骤。',
      'C2 上的烯醇负离子与同一分子另一端的 C6 酯羰基相距四个键，可以闭合成五元环。',
      '分子内进攻：五元环（以及六元环）的成环过渡态张力小、熵损失小，比分子间反应快。',
      '环状四面体中间体（烷氧负离子），C6 上连着离去基团 OEt。',
      '氧负离子的电子回推形成 C=O，EtO⁻ 离去。',
      '得到环状 β-酮酸酯。到这一步为止各步平衡都不利。',
      '环上两个羰基之间的 C–H 酸性强（pKa ≈ 11），被 EtO⁻ 不可逆地夺取：这是反应的驱动力，所以需要 1 当量碱。',
      '稳定的烯醇负离子（负电荷离域在两个羰基上）。酸化后得到 2-氧代环戊烷甲酸乙酯；它可以继续烷基化、再经水解与脱羧得到 2-取代环戊酮。',
    ],
    orb: [
      'α-C–H 的 σ 轨道与酯 C=O 的 π* 平行（定性示意）。',
      '酯烯醇负离子的 HOMO 与同一分子另一端酯 C=O 的 π* 同相重叠，链的长度决定能否以合适的角度（Bürgi–Dunitz）接近（定性示意）。',
      '氧负离子推电子进入 C–OEt 的 σ*（定性示意），EtO⁻ 离去。',
    ],
    labels: ['二酯 + EtO⁻', 'TS1‡', '酯烯醇负离子', 'TS2‡（成环）', '环状四面体中间体', 'TS3‡', 'β-酮酸酯 + EtO⁻', 'TS4‡', '稳定烯醇负离子'],
    E: [0.36, 0.66, 0.6, 0.74, 0.54, 0.68, 0.48, 0.54, 0.14],
  }),
  view: { target: [0, -0.6, -0.6], dir: [0.3, 0.68, -0.67], dist: 19 },
  caveats: ['Na⁺ 和溶剂未画出；最后的酸化只在说明中描述。', '各步能量高低为定性示意；对称的二酯只画出一个酯基被烯醇化。'],
  factors: [
    {
      id: 'size', label: '环的大小（Ring size）', def: 0,
      options: [
        { label: '己二酸二乙酯 → 五元环（本例）', text: '1,6-二酯生成五元环 β-酮酸酯，产率高。' },
        { label: '庚二酸二乙酯 → 六元环', dE: { TS2: 0.01 }, text: '1,7-二酯生成六元环，同样容易。' },
        { label: '戊二酸二乙酯 → 四元环', dE: { TS2: 0.3, I2: 0.3, TS3: 0.3, I3: 0.3, TS4: 0.3, P: 0.3 }, text: '四元环张力大，分子内 Dieckmann 缩合不发生，分子间缩合占优。' },
      ],
    },
    {
      id: 'conc', label: '浓度（Concentration）', def: 0,
      options: [
        { label: '常规浓度', text: '五、六元环的分子内反应远快于分子间反应。' },
        { label: '大环（需高度稀释）', dE: { TS2: 0.12 }, text: '形成中环、大环时，分子内反应的熵代价大，需要高度稀释条件抑制分子间缩合。' },
      ],
    },
    {
      id: 'inter', label: '分子间版本', def: 0,
      options: [
        { label: '分子内（本例）', text: '同一分子中的两个酯基反应。' },
        { label: '分子间 Claisen 缩合', text: '两分子乙酸乙酯缩合得到乙酰乙酸乙酯。', jump: 'claisen-condensation' },
      ],
    },
  ],
};
export default rx;
