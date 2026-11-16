# CHEMICAL UNIVERSE · 有机化学反应目录（草案）

本文件是网站收录反应的唯一依据。增加或删除反应前需要先征得确认。

## 约定

- 路由：`#/organic/<模块 ID>/<反应 ID>`。
- 每个反应只属于一个**主模块**（即它所在的章节）。“交叉链接”一列列出还会显示指向它的链接的其他模块。
- “争议”：**否** = 机理在主流教材中一致；**是** = 存在主要的不同观点（实现时在说明里标注“存在争议”）；**部分** = 机理主干一致，但某些细节有讨论。
- 底物和试剂只是代表性例子，实现时可以在不改变化学本质的前提下简化（例如为减少原子数而更换取代基），并在说明中注明。

## 统计

| 模块 | 模块 ID | 反应数 |
|---|---|---|
| 取代反应 | `substitution` | 25 |
| 加成反应 | `addition` | 20 |
| 消除反应 | `elimination` | 12 |
| 重排反应 | `rearrangement` | 15 |
| 周环反应 | `pericyclic` | 14 |
| 氧化反应 | `oxidation` | 12 |
| 还原反应 | `reduction` | 13 |
| 羰基缩合与烯醇化学 | `carbonyl` | 16 |
| 自由基反应（取代以外） | `radical` | 8 |
| 金属有机与过渡金属催化 | `organometallic` | 14 |
| **合计** | | **149** |

---

## 1. 取代反应（`substitution`）

### 一、饱和碳上的亲核取代

| 编号 | 反应 ID | 名称 | 代表性底物和试剂 | 交叉链接 | 争议 |
|---|---|---|---|---|---|
| S01 | `sn2` | 双分子亲核取代（SN2） | (R)-2-溴丁烷 + HO⁻ | 消除反应（与 E2 竞争） | 否 |
| S02 | `sn1` | 单分子亲核取代（SN1） | (R)-3-溴-3-甲基己烷，H₂O/EtOH 溶剂解 | 消除反应（与 E1 竞争）、重排反应（碳正离子） | 部分（离子对效应的程度） |
| S03 | `sni` | 分子内亲核取代（SNi） | (R)-2-丁醇 + SOCl₂（无碱，构型保持） | — | 是（离子对正面递送 vs 溶剂参与的两次翻转） |
| S04 | `sn2-prime` | 烯丙位双分子亲核取代（SN2′） | 3-氯-1-丁烯 + HO⁻（γ 位进攻） | 重排反应 | 是（syn / anti 选择性随体系变化） |
| S05 | `sn1-prime` | 烯丙基重排单分子取代（SN1′） | 3-氯-1-丁烯，含水溶剂（经烯丙基正离子） | 重排反应 | 部分（动力学进攻位置） |
| S06 | `ngp` | 邻基参与（Neighboring group participation） | 2-溴丙酸根 + 稀 HO⁻ 或 Ag₂O（经 α-内酯，两次翻转） | 重排反应 | 是（α-内酯是否为真正中间体） |

### 二、芳香亲电取代（SEAr）

| 编号 | 反应 ID | 名称 | 代表性底物和试剂 | 交叉链接 | 争议 |
|---|---|---|---|---|---|
| S07 | `nitration` | 硝化（Nitration） | 苯 + HNO₃ / 浓 H₂SO₄（NO₂⁺） | — | 部分（π 络合物与单电子转移路径） |
| S08 | `halogenation` | Lewis 酸催化卤代（Halogenation） | 苯 + Br₂ / FeBr₃ | — | 否 |
| S09 | `sulfonation` | 磺化（可逆）（Sulfonation） | 苯 + SO₃ / 发烟硫酸；稀酸加热脱磺化 | — | 是（亲电物种 SO₃ / HSO₃⁺） |
| S10 | `fc-alkylation` | 傅–克烷基化（Friedel–Crafts alkylation） | 苯 + 1-氯丙烷 / AlCl₃（1,2-H 迁移得异丙苯） | 重排反应（碳正离子重排） | 是（是否生成游离伯碳正离子） |
| S11 | `fc-acylation` | 傅–克酰基化（Friedel–Crafts acylation） | 苯 + CH₃COCl / AlCl₃（≥1 当量） | — | 部分（游离酰基正离子 vs 络合物） |
| S12 | `ipso` | 本位取代（ipso substitution） | PhSiMe₃ + 强酸（质子脱硅） | — | 部分（硅基离去的方式） |

### 三、芳香亲核取代及相关反应

| 编号 | 反应 ID | 名称 | 代表性底物和试剂 | 交叉链接 | 争议 |
|---|---|---|---|---|---|
| S13 | `snar` | 加成–消除芳香亲核取代（SNAr） | 1-氯-2,4-二硝基苯 + CH₃O⁻（Meisenheimer 络合物） | — | 是（部分体系为协同 SNAr） |
| S14 | `benzyne` | 苯炔机理（Benzyne mechanism） | ¹⁴C-1-氯苯 + KNH₂ / 液 NH₃ | 消除反应、周环反应（苯炔被双烯捕获） | 部分（E1cB 型 vs E2 型消除） |
| S15 | `srn1` | 自由基链式芳香亲核取代（SRN1） | PhI + 丙酮烯醇负离子，hν，液 NH₃ | 自由基反应 | 是（引发方式；解离型电子转移） |
| S16 | `sn1-ar` | 芳基重氮盐经芳基正离子取代（SN1(Ar)） | PhN₂⁺ HSO₄⁻，稀 H₂SO₄ 加热 → 苯酚 | — | 是（游离芳基正离子 vs 溶剂预缔合） |
| S17 | `sandmeyer` | 桑德迈尔反应（Sandmeyer reaction） | PhN₂⁺ + CuCl / HCl | 自由基反应、金属有机 | 是（Cl 原子直接转移 vs Ar–Cu(III)） |
| S18 | `vns` | 替代亲核取代（Vicarious nucleophilic substitution, VNS） | 硝基苯 + ClCH₂SO₂Ph / t-BuOK | — | 部分（消除步骤 E2 vs E1cB） |

### 四、自由基取代

| 编号 | 反应 ID | 名称 | 代表性底物和试剂 | 交叉链接 | 争议 |
|---|---|---|---|---|---|
| S19 | `radical-halogenation` | 烷烃自由基卤代（Free-radical halogenation） | 丙烷 + Cl₂ 或 Br₂，hν（对比选择性） | 自由基反应 | 否 |
| S20 | `nbs` | NBS 烯丙位/苄位溴代（Wohl–Ziegler bromination） | 丙烯（代表环己烯等烯烃）+ NBS，hν 或 AIBN | 自由基反应 | 部分（Goldfinger vs Bloomfield 机理） |

### 五、羰基碳及 α 碳

| 编号 | 反应 ID | 名称 | 代表性底物和试剂 | 交叉链接 | 争议 |
|---|---|---|---|---|---|
| S21 | `acyl-substitution` | 亲核酰基取代（Nucleophilic acyl substitution） | 乙酸甲酯：HO⁻ 皂化 / H₃O⁺ 催化水解（含 Fischer 酯化逆反应） | 羰基缩合与烯醇化学 | 否 |
| S22 | `alpha-halogenation` | 酮的 α-卤代（α-Halogenation of ketones） | 丙酮 + Br₂，H⁺（经烯醇）或 HO⁻（经烯醇负离子，卤仿） | 羰基缩合与烯醇化学 | 否 |

### 六、亲电脂肪取代与杂原子中心

| 编号 | 反应 ID | 名称 | 代表性底物和试剂 | 交叉链接 | 争议 |
|---|---|---|---|---|---|
| S23 | `se2` | 双分子亲电取代（SE2，前面进攻） | (R)-仲丁基溴化汞 + ²⁰³HgBr₂（构型保持） | 金属有机 | 部分（SE2(front) 与 SEi 的划分） |
| S24 | `se1` | 单分子亲电取代（SE1） | (S)-2-硝基丁烷，D₂O / OD⁻（H/D 交换伴随外消旋） | — | 部分（碱协助离解是否算严格 SE1） |
| S25 | `si-substitution` | 硅中心亲核取代（Nucleophilic substitution at Si） | 手性 R₃Si–Cl + HO⁻（五配位硅，构型翻转） | 金属有机 | 是（中间体还是过渡态；假旋转与构型保持） |

---

## 2. 加成反应（`addition`）

| 编号 | 反应 ID | 名称 | 代表性底物和试剂 | 交叉链接 | 争议 |
|---|---|---|---|---|---|
| A01 | `hx-addition` | 烯烃加卤化氢（Markovnikov addition of HX） | 丙烯 + HBr（经碳正离子） | 重排反应（碳正离子重排） | 否 |
| A02 | `acid-hydration` | 烯烃酸催化水合（Acid-catalyzed hydration） | 2-甲基丙烯 + H₂O / H₂SO₄ | — | 否 |
| A03 | `halogen-addition` | 卤素加成（Halogenation via halonium ion） | 环己烯 + Br₂（溴鎓离子，反式加成） | — | 否 |
| A04 | `halohydrin` | 卤醇生成（Halohydrin formation） | 丙烯 + Br₂ / H₂O（区域选择性） | — | 否 |
| A05 | `oxymercuration` | 羟汞化–脱汞（Oxymercuration–demercuration） | 1-己烯 + Hg(OAc)₂ / H₂O；NaBH₄ | — | 部分（脱汞步骤经自由基） |
| A06 | `hydroboration` | 硼氢化–氧化（Hydroboration–oxidation） | 1-甲基环己烯 + BH₃·THF；H₂O₂ / NaOH（顺式、反 Markovnikov） | 氧化反应 | 否 |
| A07 | `diene-hx` | 共轭二烯的 1,2- 与 1,4-加成（Kinetic vs thermodynamic control） | 1,3-丁二烯 + HBr，低温 / 加热 | 羰基缩合与烯醇化学（动力学与热力学控制） | 否 |
| A08 | `radical-hbr` | HBr 自由基加成（Anti-Markovnikov, peroxide effect） | 丙烯 + HBr / ROOR | 自由基反应 | 否 |
| A09 | `alkyne-hx` | 炔烃加卤化氢（Hydrohalogenation of alkynes） | 丙炔 + HBr | — | 是（乙烯基正离子 vs AdE3 三分子历程） |
| A10 | `alkyne-hydration` | 炔烃水合（Hg²⁺-catalyzed hydration） | 丙炔 + H₂O / H₂SO₄ / HgSO₄（烯醇–酮互变） | — | 部分（汞鎓离子的结构） |
| A11 | `alkyne-hydroboration` | 炔烃硼氢化–氧化（Alkyne hydroboration） | 1-己炔 + 9-BBN；H₂O₂ / NaOH → 己醛 | 氧化反应 | 否 |
| A12 | `cyanohydrin` | 氰醇生成（Cyanohydrin formation） | 丙酮 + HCN / CN⁻（碱催化） | 羰基缩合与烯醇化学 | 否 |
| A13 | `acetal` | 半缩醛与缩醛生成（Acetal formation） | 苯甲醛 + MeOH / H⁺（除水） | 羰基缩合与烯醇化学 | 否 |
| A14 | `imine` | 亚胺生成（Imine formation） | 环己酮 + 伯胺，pH ≈ 4–5 | 羰基缩合与烯醇化学（烯胺）、还原反应（还原胺化） | 否 |
| A15 | `felkin-anh` | 羰基加成的立体选择性（Felkin–Anh 与螯合控制） | (S)-2-苯基丙醛 + MeMgBr；α-烷氧基酮 + 螯合金属 | 金属有机 | 是（Felkin–Anh、Cram、螯合模型的适用范围） |
| A16 | `michael` | 迈克尔加成（Michael addition） | 丙二酸二乙酯 + 甲基乙烯基酮 / EtO⁻ | 羰基缩合与烯醇化学 | 否 |
| A17 | `corey-chaykovsky` | 硫叶立德环氧化（Corey–Chaykovsky reaction） | 环己酮 + Me₃S(O)I / NaH | 羰基缩合与烯醇化学 | 否 |
| A18 | `simmons-smith` | 西蒙斯–史密斯环丙烷化（Simmons–Smith cyclopropanation） | 环己烯 + CH₂I₂ / Zn(Cu)（类卡宾） | 金属有机 | 否 |
| A19 | `dichlorocarbene` | 二氯卡宾加成（Dichlorocarbene addition） | 顺-2-丁烯 + CHCl₃ / KOH（相转移，立体专一） | 消除反应（α-消除生成卡宾） | 否 |
| A20 | `carbene-spin` | 单线态与三线态卡宾加成的立体化学（Singlet vs triplet carbene） | 顺-2-丁烯 + CH₂N₂，hν（液相 / 敏化） | 自由基反应 | 部分 |

---

## 3. 消除反应（`elimination`）

| 编号 | 反应 ID | 名称 | 代表性底物和试剂 | 交叉链接 | 争议 |
|---|---|---|---|---|---|
| E01 | `e2` | 双分子消除（E2，反式共平面） | 薄荷基氯 / 新薄荷基氯 + NaOEt（环己烷轴向要求） | 取代反应（与 SN2 竞争） | 否 |
| E02 | `e1` | 单分子消除（E1） | 2-甲基-2-丁醇 / H₂SO₄ 加热 | 取代反应（与 SN1 竞争） | 否 |
| E03 | `e1cb` | 共轭碱单分子消除（E1cB） | 4-羟基-4-甲基-2-戊酮 / NaOH（羟醛产物脱水） | 羰基缩合与烯醇化学 | 否 |
| E04 | `zaitsev-hofmann` | Zaitsev 产物与 Hofmann 产物（碱的体积） | 2-溴-2-甲基丁烷 + EtO⁻ 或 t-BuO⁻ | — | 否 |
| E05 | `hofmann-elimination` | 霍夫曼消除（季铵盐） | 2-丁基三甲基铵氢氧化物，加热 | — | 是（Hofmann 规则的成因：空阻 vs 类 E1cB 酸性） |
| E06 | `cope-elimination` | Cope 消除（氧化胺，顺式热消除） | N,N-二甲基环己胺 N-氧化物，加热 | 周环反应 | 否 |
| E07 | `ester-pyrolysis` | 酯热解（顺式热消除） | 乙酸 2-丁酯，约 450 °C | 周环反应 | 否 |
| E08 | `chugaev` | Chugaev 消除（黄原酸酯） | 薄荷醇黄原酸甲酯，加热 | 周环反应 | 否 |
| E09 | `selenoxide` | 硒氧化物消除（Selenoxide elimination） | α-苯硒基环己酮 + H₂O₂ → 环己烯酮 | 氧化反应 | 否 |
| E10 | `alpha-elimination` | α-消除（卡宾生成） | CHCl₃ + t-BuOK → :CCl₂ | 加成反应 | 否 |
| E11 | `dehalogenation` | 邻二卤代物脱卤（反式消除） | meso-2,3-二溴丁烷 + NaI / 丙酮 → 反-2-丁烯 | — | 否 |
| E12 | `alkyne-formation` | 双重脱卤化氢生成炔烃 | 1,2-二溴丙烷 + NaNH₂ / 液 NH₃ | — | 否 |

---

## 4. 重排反应（`rearrangement`）

| 编号 | 反应 ID | 名称 | 代表性底物和试剂 | 交叉链接 | 争议 |
|---|---|---|---|---|---|
| R01 | `wagner-meerwein` | Wagner–Meerwein 重排（碳正离子 1,2-迁移） | 新戊基溴，Ag⁺ / H₂O → 2-甲基-2-丁醇 | 取代反应 | 部分（非经典碳正离子，如降冰片基） |
| R02 | `pinacol` | 频哪醇重排（Pinacol rearrangement） | 频哪醇 + H₂SO₄ → 频哪酮 | — | 否 |
| R03 | `tiffeneau-demjanov` | Tiffeneau–Demjanov 扩环（半频哪醇重排） | 1-(氨甲基)环己醇 + HNO₂ → 环庚酮 | — | 否 |
| R04 | `benzilic-acid` | 二苯乙醇酸重排（Benzilic acid rearrangement） | 二苯乙二酮 + KOH | 羰基缩合与烯醇化学 | 否 |
| R05 | `favorskii` | Favorskii 重排 | 2-氯环己酮 + NaOMe → 环戊烷甲酸甲酯 | 羰基缩合与烯醇化学 | 是（环丙酮中间体 vs 半二苯乙醇酸路径） |
| R06 | `wolff` | Wolff 重排（Arndt–Eistert 增碳） | α-重氮酮，Ag₂O 或 hν → 烯酮 | 周环反应 | 是（协同迁移 vs 经卡宾 / 氧杂环丙烯） |
| R07 | `beckmann` | Beckmann 重排 | 环己酮肟 + H₂SO₄ → 己内酰胺 | — | 否 |
| R08 | `hofmann-rearrangement` | Hofmann 重排 | 苯甲酰胺 + Br₂ / NaOH → 苯胺 | — | 否 |
| R09 | `curtius` | Curtius 重排 | 苯甲酰叠氮，加热 → 异氰酸苯酯 | — | 部分（热反应协同；光解可经氮宾） |
| R10 | `schmidt` | Schmidt 反应 | 环己酮 + HN₃ / H₂SO₄ → 己内酰胺 | — | 否 |
| R11 | `baeyer-villiger` | Baeyer–Villiger 氧化（迁移到缺电子氧） | 环己酮 + mCPBA → ε-己内酯（迁移能力顺序） | 氧化反应 | 否 |
| R12 | `hock` | Hock 重排（异丙苯氢过氧化物重排） | 异丙苯氢过氧化物 + H⁺ → 苯酚 + 丙酮 | 氧化反应、自由基反应（自动氧化） | 否 |
| R13 | `fries` | Fries 重排 | 乙酸苯酯 + AlCl₃ → 邻/对羟基苯乙酮 | 取代反应（SEAr） | 是（分子内 vs 分子间） |
| R14 | `stevens` | [1,2]-Stevens 重排 | 苄基二甲基苯甲酰甲基铵盐 + 碱 | 自由基反应 | 是（自由基对 vs 协同） |
| R15 | `wittig-12` | [1,2]-Wittig 重排 | 苄基甲基醚 + n-BuLi → 1-苯基乙醇 | 自由基反应 | 是（自由基对 vs 协同） |

另外由本模块显示交叉链接、但主模块在别处的重排：Cope 重排、Claisen 重排、[2,3]-Wittig 重排（周环反应），SN2′、SN1′、邻基参与、傅–克烷基化中的碳正离子重排（取代反应），共轭二烯加成（加成反应）。

---

## 5. 周环反应（`pericyclic`）

| 编号 | 反应 ID | 名称 | 代表性底物和试剂 | 交叉链接 | 争议 |
|---|---|---|---|---|---|
| P01 | `diels-alder` | 狄尔斯–阿尔德反应（Diels–Alder，内型规则） | 环戊二烯 + 马来酸酐 | 加成反应 | 部分（内型选择性的次级轨道作用解释） |
| P02 | `diels-alder-regio` | Diels–Alder 区域选择性（“邻、对位”规则） | 1-甲氧基-1,3-丁二烯 + 丙烯醛 | — | 否 |
| P03 | `electrocyclic-4pi` | 4π 电环化（热顺旋 / 光对旋） | 顺-3,4-二甲基环丁烯 加热开环 | — | 否 |
| P04 | `electrocyclic-6pi` | 6π 电环化（热对旋 / 光顺旋） | (2E,4Z,6E)-2,4,6-辛三烯 → 顺-5,6-二甲基-1,3-环己二烯 | — | 否 |
| P05 | `nazarov` | Nazarov 环化（4π 阳离子电环化） | 二乙烯基酮 + Lewis 酸 | 重排反应 | 否 |
| P06 | `photo-2plus2` | 光化学 [2+2] 环加成 | 2-环己烯酮 + 乙烯，hν | — | 是（烯酮光环加成经三线态双自由基，分步） |
| P07 | `ketene-2plus2` | 烯酮 [2+2] 环加成 | 二氯乙烯酮 + 环戊二烯 | — | 是（[π2s+π2a] 协同 vs 非同步） |
| P08 | `dipolar-cycloaddition` | 1,3-偶极环加成（Huisgen） | 苯基叠氮 + 苯乙炔，加热 | 加成反应 | 部分（协同 vs 双自由基历史争论） |
| P09 | `cope` | Cope 重排（[3,3]-σ 迁移） | meso-3,4-二甲基-1,5-己二烯（椅式过渡态） | 重排反应 | 否 |
| P10 | `claisen` | Claisen 重排（[3,3]-σ 迁移） | 烯丙基苯基醚，加热 → 2-烯丙基苯酚 | 重排反应 | 否 |
| P11 | `sigmatropic-15h` | [1,5]-氢迁移（[1,5]-σ 迁移） | 5-甲基-1,3-环戊二烯 的异构化 | 重排反应 | 否 |
| P12 | `wittig-23` | [2,3]-Wittig 重排 | 烯丙基苄基醚 + n-BuLi，低温 | 重排反应 | 否 |
| P13 | `ene` | 烯反应（Alder-ene reaction） | 1-己烯 + 马来酸酐，加热 | 加成反应 | 否 |
| P14 | `cheletropic` | 螯变反应（Cheletropic reaction） | 1,3-丁二烯 + SO₂ ⇌ 3-环丁烯砜 | — | 否 |

---

## 6. 氧化反应（`oxidation`）

| 编号 | 反应 ID | 名称 | 代表性底物和试剂 | 交叉链接 | 争议 |
|---|---|---|---|---|---|
| O01 | `chromium-oxidation` | 铬(VI) 氧化醇（Jones / PCC） | 2-丁醇 + CrO₃ / H₂SO₄；1-辛醇 + PCC | — | 否 |
| O02 | `swern` | Swern 氧化 | 1-辛醇 + (COCl)₂ / DMSO / Et₃N | — | 否 |
| O03 | `dess-martin` | Dess–Martin 氧化 | 1-辛醇 + Dess–Martin 试剂 | — | 否 |
| O04 | `epoxidation` | 过氧酸环氧化（Prilezhaev） | 反-2-丁烯 + mCPBA（“蝴蝶”过渡态，立体专一） | 加成反应 | 否 |
| O05 | `sharpless-epoxidation` | Sharpless 不对称环氧化 | 香叶醇 + Ti(OiPr)₄ / (+)-DET / TBHP | 金属有机 | 部分（活性物种的二聚体结构） |
| O06 | `osmium-dihydroxylation` | OsO₄ 双羟基化（顺式） | 环己烯 + OsO₄（催化）/ NMO | 加成反应、金属有机 | 是（[3+2] vs [2+2] 机理） |
| O07 | `permanganate` | 高锰酸钾氧化（双羟基化与断裂） | 顺-2-丁烯 + 冷稀 KMnO₄ | — | 否 |
| O08 | `ozonolysis` | 臭氧化（Criegee 机理） | 1-甲基环己烯 + O₃；Me₂S | 周环反应（1,3-偶极环加成） | 否 |
| O09 | `wacker` | Wacker 氧化 | 1-癸烯 + PdCl₂ / CuCl₂ / O₂ / H₂O → 2-癸酮 | 金属有机 | 是（顺式 vs 反式羟基钯化） |
| O10 | `periodate` | 高碘酸断裂邻二醇（Malaprade） | 顺-1,2-环己二醇 + NaIO₄ | — | 否 |
| O11 | `riley` | Riley 氧化（SeO₂ 烯丙位氧化） | 1-甲基环己烯 + SeO₂（ene + [2,3]-σ 迁移） | 周环反应 | 否 |
| O12 | `benzylic-oxidation` | 苄位侧链氧化 | 甲苯 + KMnO₄ → 苯甲酸 | 自由基反应 | 部分（苄位 C–H 断裂方式） |

本模块显示交叉链接：硼氢化–氧化（加成反应）、Baeyer–Villiger 氧化与 Hock 重排（重排反应）、Oppenauer 氧化（还原反应 D11）、自动氧化（自由基反应）、硒氧化物消除（消除反应）。

---

## 7. 还原反应（`reduction`）

| 编号 | 反应 ID | 名称 | 代表性底物和试剂 | 交叉链接 | 争议 |
|---|---|---|---|---|---|
| D01 | `nabh4` | 硼氢化钠还原与 Luche 还原 | 环己酮 + NaBH₄ / MeOH；2-环己烯酮 + NaBH₄ / CeCl₃（1,2-选择性） | 加成反应 | 否 |
| D02 | `lialh4` | 氢化铝锂还原酯和酰胺 | 苯甲酸乙酯 → 苄醇；N,N-二甲基苯甲酰胺 → 胺 | — | 否 |
| D03 | `dibal` | DIBAL-H 部分还原酯成醛 | 苯甲酸乙酯 + DIBAL-H，−78 °C | — | 否 |
| D04 | `stereoselective-hydride` | 环己酮的立体选择还原（轴向 / 平伏进攻） | 4-叔丁基环己酮 + NaBH₄ 或 L-Selectride | 加成反应 | 部分（扭转张力 vs 空阻解释） |
| D05 | `catalytic-hydrogenation` | 多相催化氢化（顺式加氢） | 1,2-二甲基环己烯 + H₂ / Pd–C | 金属有机 | 部分（Horiuti–Polanyi 表面机理细节） |
| D06 | `lindlar` | Lindlar 部分氢化（顺式烯烃） | 2-丁炔 + H₂ / Lindlar 催化剂 | — | 否 |
| D07 | `dissolving-metal-alkyne` | 溶解金属还原炔烃（反式烯烃） | 2-丁炔 + Na / 液 NH₃ | 自由基反应 | 否 |
| D08 | `birch` | 伯奇还原（Birch reduction） | 苯甲醚 + Li / 液 NH₃ / EtOH | 自由基反应 | 部分（自由基负离子的质子化位置） |
| D09 | `clemmensen` | Clemmensen 还原 | 苯乙酮 + Zn(Hg) / 浓 HCl | — | 是（机理至今不明确，可能经锌类卡宾） |
| D10 | `wolff-kishner` | Wolff–Kishner 还原 | 苯乙酮 + N₂H₄ / KOH，加热（Huang Minlon 改良） | — | 否 |
| D11 | `mpv-oppenauer` | Meerwein–Ponndorf–Verley 还原 / Oppenauer 氧化 | 环己酮 + Al(OiPr)₃ / 异丙醇（六元环过渡态） | 氧化反应 | 否 |
| D12 | `cbs` | CBS 不对称还原 | 苯乙酮 + (S)-CBS 催化剂 / BH₃ | — | 否 |
| D13 | `reductive-amination` | 还原胺化（NaBH₃CN 的选择性） | 环己酮 + 苄胺 + NaBH₃CN，pH ≈ 6 | 加成反应 | 否 |

本模块显示交叉链接：Wilkinson 均相氢化与 Noyori 不对称氢化（金属有机），频哪醇偶联与偶姻缩合（自由基反应）。

---

## 8. 羰基缩合与烯醇化学（`carbonyl`）

| 编号 | 反应 ID | 名称 | 代表性底物和试剂 | 交叉链接 | 争议 |
|---|---|---|---|---|---|
| C01 | `enolate-control` | 烯醇负离子的生成：动力学与热力学控制 | 2-甲基环己酮 + LDA，−78 °C / Et₃N、Me₃SiCl，加热 | — | 否 |
| C02 | `enolate-c-o-alkylation` | 烯醇负离子的 C- 与 O-烷基化 | 环己酮烯醇钠 + MeI / Me₃SiCl | 取代反应 | 部分（溶剂与反离子的影响） |
| C03 | `aldol` | 羟醛加成与缩合（Aldol） | 乙醛 + NaOH → 巴豆醛 | 消除反应（E1cB） | 否 |
| C04 | `claisen-schmidt` | 交叉羟醛缩合（Claisen–Schmidt） | 苯甲醛 + 丙酮 / NaOH | — | 否 |
| C05 | `zimmerman-traxler` | 硼烯醇羟醛反应（Zimmerman–Traxler 模型） | 3-戊酮 + Bu₂BOTf / i-Pr₂NEt；苯甲醛 | — | 否 |
| C06 | `claisen-condensation` | Claisen 酯缩合 | 乙酸乙酯 + NaOEt → 乙酰乙酸乙酯 | 取代反应（亲核酰基取代） | 否 |
| C07 | `dieckmann` | Dieckmann 缩合 | 己二酸二乙酯 + NaOEt | — | 否 |
| C08 | `malonic-acetoacetic` | 丙二酸酯 / 乙酰乙酸乙酯合成（烷基化与脱羧） | 丙二酸二乙酯 + NaOEt / BnBr；H₃O⁺ 加热 | 周环反应（六元环脱羧） | 否 |
| C09 | `knoevenagel` | Knoevenagel 缩合 | 苯甲醛 + 丙二酸二乙酯 / 哌啶 | — | 否 |
| C10 | `mannich` | 曼尼希反应（Mannich reaction） | 丙酮 + HCHO + Me₂NH·HCl | 加成反应（亚胺） | 否 |
| C11 | `robinson` | 罗宾逊环化（Robinson annulation） | 2-甲基环己酮 + 甲基乙烯基酮 / 碱 | 加成反应（Michael） | 否 |
| C12 | `wittig` | 维蒂希反应（Wittig，E/Z 选择性） | 苯甲醛 + Ph₃P=CHCH₃（非稳定叶立德） | 加成反应 | 是（氧杂磷杂环丁烷 vs 内鎓盐） |
| C13 | `hwe` | Horner–Wadsworth–Emmons 反应 | 苯甲醛 + (EtO)₂P(O)CH₂CO₂Et / NaH | — | 否 |
| C14 | `stork-enamine` | Stork 烯胺反应 | 环己酮 + 吡咯烷；丙烯腈；H₃O⁺ | 加成反应 | 否 |
| C15 | `cannizzaro` | 康尼扎罗反应（Cannizzaro reaction） | 苯甲醛 + 浓 NaOH | 氧化反应、还原反应 | 部分（负氢转移 vs 单电子转移） |
| C16 | `benzoin` | 安息香缩合（Benzoin condensation，极性反转） | 苯甲醛 + NaCN（或 NHC 催化） | — | 否 |

本模块显示交叉链接：亲核酰基取代与酮的 α-卤代（取代反应），氰醇、缩醛、亚胺、Michael 加成、Corey–Chaykovsky（加成反应），E1cB（消除反应），二苯乙醇酸重排与 Favorskii 重排（重排反应），Reformatsky 反应（金属有机）。

---

## 9. 自由基反应（取代以外）（`radical`）

| 编号 | 反应 ID | 名称 | 代表性底物和试剂 | 交叉链接 | 争议 |
|---|---|---|---|---|---|
| X01 | `radical-cyclization` | 5-exo-trig 自由基环化 | 6-溴-1-己烯 + Bu₃SnH / AIBN → 甲基环戊烷 | — | 否 |
| X02 | `barton-mccombie` | Barton–McCombie 脱氧 | 仲醇的甲基黄原酸酯 + Bu₃SnH / AIBN | 还原反应 | 否 |
| X03 | `barton-decarboxylation` | Barton 脱羧（硫羟肟酸酯） | 羧酸的 Barton 酯 + Bu₃SnH 或 t-BuSH，hν | — | 否 |
| X04 | `kolbe` | Kolbe 电解（自由基偶联） | 戊酸钠水溶液电解 → 辛烷 | — | 部分（电极表面步骤） |
| X05 | `pinacol-coupling` | 频哪醇偶联（单电子还原偶联） | 丙酮 + Mg（或 Mg(Hg)）→ 频哪醇 | 还原反应 | 否 |
| X06 | `acyloin` | 偶姻缩合（Acyloin condensation） | 己二酸二乙酯 + Na / 甲苯（Rühlmann：加 Me₃SiCl） | 还原反应、羰基缩合与烯醇化学 | 部分（二酮中间体还是直接偶联） |
| X07 | `autoxidation` | 自动氧化（Autoxidation） | 异丙苯 + O₂（引发剂）→ 异丙苯氢过氧化物 | 氧化反应、重排反应（Hock） | 否 |
| X08 | `hlf` | Hofmann–Löffler–Freytag 反应（1,5-氢迁移） | N-氯-N-甲基戊胺 + H₂SO₄，hν → N-甲基-2-甲基吡咯烷 | — | 否 |

本模块显示交叉链接：烷烃自由基卤代、NBS 溴代、SRN1、Sandmeyer（取代反应），HBr 自由基加成与三线态卡宾（加成反应），[1,2]-Stevens / Wittig 重排（重排反应），Birch 还原与溶解金属还原（还原反应），苄位氧化（氧化反应）。

---

## 10. 金属有机与过渡金属催化（`organometallic`）

| 编号 | 反应 ID | 名称 | 代表性底物和试剂 | 交叉链接 | 争议 |
|---|---|---|---|---|---|
| M01 | `grignard` | 格氏试剂的生成与对羰基加成 | 溴苯 + Mg / 乙醚；+ 丙酮 | 加成反应 | 是（Mg 表面单电子转移；加成为极性还是 SET） |
| M02 | `organolithium` | 有机锂试剂（卤–锂交换与加成） | 溴苯 + n-BuLi，−78 °C；+ 苯甲醛 | 加成反应 | 部分（“ate” 络合物 vs SET） |
| M03 | `gilman` | 有机铜试剂共轭加成（Gilman reagent） | 2-环己烯酮 + Me₂CuLi | 加成反应 | 是（是否经 Cu(III) 中间体） |
| M04 | `suzuki` | 铃木偶联（Suzuki coupling） | 4-溴甲苯 + PhB(OH)₂ / Pd(PPh₃)₄ / K₂CO₃ | — | 是（转金属化：氧代钯路径 vs 硼酸盐路径） |
| M05 | `sonogashira` | 薗头偶联（Sonogashira coupling） | 碘苯 + 苯乙炔 / PdCl₂(PPh₃)₂ / CuI / Et₃N | — | 部分（铜循环细节） |
| M06 | `heck` | Heck 反应 | 碘苯 + 丙烯酸甲酯 / Pd(OAc)₂ / Et₃N | — | 部分（中性 vs 阳离子路径） |
| M07 | `buchwald-hartwig` | Buchwald–Hartwig C–N 偶联 | 4-溴甲苯 + 吗啉 / Pd₂(dba)₃ / 膦配体 / NaOt-Bu | — | 否 |
| M08 | `metathesis` | 烯烃复分解（Chauvin 机理） | 1,7-辛二烯 + Grubbs 催化剂（关环复分解） | 周环反应（[2+2]） | 否 |
| M09 | `wilkinson` | Wilkinson 均相催化氢化 | 环己烯 + H₂ / RhCl(PPh₃)₃ | 还原反应 | 否 |
| M10 | `noyori` | Noyori 不对称氢化 | 乙酰乙酸甲酯 + H₂ / Ru–BINAP | 还原反应 | 部分（内层 vs 外层机理随催化剂而异） |
| M11 | `tsuji-trost` | Tsuji–Trost 烯丙基取代 | 乙酸环己烯酯 + 丙二酸酯钠 / Pd(PPh₃)₄（两次翻转，净保持） | 取代反应 | 否 |
| M12 | `hydroformylation` | 氢甲酰化（Hydroformylation） | 1-己烯 + CO / H₂ / Rh–膦（Heck–Breslow 机理） | 加成反应 | 否 |
| M13 | `reformatsky` | Reformatsky 反应 | 溴乙酸乙酯 + Zn；苯甲醛 | 羰基缩合与烯醇化学 | 否 |
| M14 | `monsanto` | 甲醇羰基化（Monsanto / Cativa 法） | CH₃OH + CO / [Rh(CO)₂I₂]⁻ / HI → 乙酸 | 氧化反应 | 否 |

本模块显示交叉链接：Sandmeyer、SE2、硅中心取代（取代反应），Felkin–Anh 与 Simmons–Smith（加成反应），Sharpless 环氧化、OsO₄ 双羟基化、Wacker 氧化（氧化反应），多相催化氢化（还原反应）。

---

## 待确认的收录问题

1. **概念型条目**：A15（Felkin–Anh 与螯合控制）、A20（单线态与三线态卡宾）、C01（动力学与热力学烯醇负离子）、C02（C- 与 O-烷基化）、D04（立体选择还原）、P02（DA 区域选择性）讲的是选择性规律，不是单个命名反应。是否保留为独立条目？
2. **合并条目**：D01 把 NaBH₄ 还原与 Luche 还原合在一起；D11 把 MPV 还原与 Oppenauer 氧化合在一起；O01 把 Jones 与 PCC 合在一起；C08 把丙二酸酯与乙酰乙酸乙酯合成合在一起。
3. **主模块归属**：Baeyer–Villiger 放在“重排反应”（迁移到缺电子氧），Hock 重排放在“重排反应”，硼氢化–氧化放在“加成反应”，Reformatsky 放在“金属有机”，Tsuji–Trost 放在“金属有机”，烯烃复分解放在“金属有机”。
4. **数量偏离目标**：周环反应 14 个（目标约 12），还原反应 13 个（目标约 12）。
5. **未收录的常见反应**：Mitsunobu 反应、Stille / Negishi / Kumada 偶联、Baylis–Hillman 反应、Julia 烯化、Shapiro 反应、Prins 反应、Sharpless 不对称双羟基化（目前并入 O06 的说明）、Jacobsen 环氧化、Pauson–Khand 反应、Nef 反应、Peterson 烯化、Grob 碎裂、Arndt–Eistert（并入 R06）、Corey–Fuchs、Ugi 反应。
