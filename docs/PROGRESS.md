# 进度（PROGRESS）

每次新会话先读本文件，从“下一步”继续。整体阶段顺序见 `docs/ROADMAP.md`。

## 当前阶段（2026-11-26）

- 路线图阶段 1“结构调整”已完成：首页（临时样式：标题、化学库入口、全站搜索、语言切换）、化学库 `#/library`（N₂ 价层分子轨道能级图，8 个学科入口，样式和可点击宽度一致）、学科总览分“反应 / 知识”两部分、注册表登记全部 8 个学科（目录为空的部分显示“建设中”）、关于页 `#/about`、页脚（关于入口）、保留路由词的“建设中”占位页。
- 路线图阶段 2“公开基础”已完成（未推送、未部署）：
  - 仓库：https://github.com/garnettdonnie7-svg/chemical-universe（私有）；部署平台：GitHub Pages（`.github/workflows/pages.yml`，只能手动触发）。
  - `LICENSE`（MIT）、`LICENSE-CONTENT`（CC BY 4.0，引用官方法律文本链接）、`THIRD_PARTY_LICENSES.md`；中英双语 README、CONTRIBUTING（含翻译规范）；issue 模板（化学错误 / 网站问题）与 PR 模板。
  - 条目页“报告错误”链接（自动带上页面位置和当前关键帧）；审核状态 `src/data/review.ts`（条目页徽标、总览页筛选）；勘误页 `#/errata`（读取 `docs/ERRATA.md`）。
  - 无障碍：3D 视图可用键盘操作（方向键旋转、+ / − 缩放、0 复位）并有文字替代说明；浅色文字调深以满足 WCAG AA 对比度（脚本检查 8 个页面）。
  - CI：`.github/workflows/ci.yml`（validate、build、build:single、站点 e2e、受影响模块的 e2e，见 `scripts/ci-affected.ts`）；推送到 GitHub 后才能确认实际运行。
  - 按维护者要求，页脚不显示 AI 辅助生成声明（只在“关于”页说明）。
- 内容翻译暂停（CLAUDE.md“多语言”）：已有的取代模块译文保留，其余缺译文时显示中文原文。

## 下一步

- 路线图阶段 3“共享基础设施”（3a Markdown 与公式渲染、3b 术语表、3c 知识页框架、3d 结构绘制、3e 计算工具调研、3f PWA）。其中新增依赖需先提方案、等确认。
- 待确认：推送到 GitHub、仓库公开、首次部署。

## 站点框架

- 通用引擎：`src/engine/`（关键帧插值、分支路径、催化循环、光激发标记、影响因素切换；切换反应时释放 geometry / material / texture；查看页与 three.js 按需加载）。
- 注册表 `src/registry.ts`：8 个学科，每个学科有反应和知识两部分；数据路径 `src/data/<subject>/<module>/<item>.ts`，反应目录模块 `src/data/<subject>/catalog.generated.ts`，知识目录模块 `src/data/<subject>/knowledge-catalog.generated.ts`（尚无）。
- 多语言：中文 / English / 日本語 / Suomi，右上角下拉切换；首次访问跟随浏览器语言（其余用英语），选择保存在本机。界面词典 `src/i18n/index.ts`，名称 `src/i18n/names.ts`，反应说明的译文 `src/i18n/rx/<lang>/<module>.ts`（按路径对应原文，缺译文时显示中文）。`node scripts/i18n-extract.ts <module> <lang>` 列出未翻译的原文。
- 机理页左右两栏可折叠，三栏宽度可拖动调整（双击分隔条复位），布局保存在本机。
- 校验：`npm run validate`；e2e：`npm run test:e2e`（截图在 `tests/screenshots/`，不提交）；单文件版：`npm run build:single`、`npm run test:single`。

## 有机化学

### 反应（149 / 149，已完成）

取代反应模块 25 / 25 全部完成；加成反应模块 20 / 20 全部完成；消除反应模块 12 / 12 全部完成；重排反应模块 15 / 15 全部完成；周环反应模块 14 / 14 全部完成（含试点 P01）；氧化反应模块 12 / 12 全部完成；还原反应模块 13 / 13 全部完成；羰基缩合与烯醇化学模块 16 / 16 全部完成；自由基反应模块 8 / 8 全部完成；金属有机与过渡金属催化模块 14 / 14 全部完成（含试点 M04）。

| 编号 | id | 名称 | 批次 |
|---|---|---|---|
| S01 | `substitution/sn2` | 双分子亲核取代（SN2） | 阶段 1 |
| S02 | `substitution/sn1` | 单分子亲核取代（SN1，背面 / 正面分支） | 第 1 批 |
| S03 | `substitution/sni` | 分子内亲核取代（SNi） | 第 1 批 |
| S04 | `substitution/sn2-prime` | 烯丙位双分子亲核取代（SN2′） | 第 1 批 |
| S05 | `substitution/sn1-prime` | 烯丙基重排单分子取代（SN1′，C1 / C3 分支） | 第 1 批 |
| S06 | `substitution/ngp` | 邻基参与 | 第 1 批 |
| S07 | `substitution/nitration` | 硝化（Nitration） | 阶段 1 |
| S08 | `substitution/halogenation` | Lewis 酸催化卤代 | 第 2 批 |
| S09 | `substitution/sulfonation` | 磺化（可逆） | 第 2 批 |
| S10 | `substitution/fc-alkylation` | 傅–克烷基化（含 1,2-H 迁移） | 第 2 批 |
| S11 | `substitution/fc-acylation` | 傅–克酰基化 | 第 2 批 |
| S12 | `substitution/ipso` | 本位取代（质子脱硅） | 第 2 批 |
| S13 | `substitution/snar` | 加成–消除芳香亲核取代（SNAr） | 阶段 1 |
| S14 | `substitution/benzyne` | 苯炔机理（C1 / C2 加成分支） | 第 3 批 |
| S15 | `substitution/srn1` | 自由基链式芳香亲核取代（SRN1） | 第 3 批 |
| S16 | `substitution/sn1-ar` | 芳基重氮盐经芳基正离子取代（SN1(Ar)） | 第 3 批 |
| S17 | `substitution/sandmeyer` | 桑德迈尔反应 | 第 3 批 |
| S18 | `substitution/vns` | 替代亲核取代（VNS） | 第 3 批 |
| S19 | `substitution/radical-halogenation` | 烷烃自由基卤代（链引发 / 增长 / 终止） | 第 4 批 |
| S20 | `substitution/nbs` | NBS 烯丙位溴代 | 第 4 批 |
| S21 | `substitution/acyl-substitution` | 亲核酰基取代（碱促进 / 酸催化分支） | 第 4 批 |
| S22 | `substitution/alpha-halogenation` | 酮的 α-卤代（碱 / 酸分支） | 第 4 批 |
| S23 | `substitution/se2` | 双分子亲电取代（SE2，前面进攻） | 第 4 批 |
| S24 | `substitution/se1` | 单分子亲电取代（SE1，两面分支） | 第 4 批 |
| S25 | `substitution/si-substitution` | 硅中心亲核取代 | 第 4 批 |
| A01 | `addition/hx-addition` | 烯烃加卤化氢（Markovnikov） | 加成第 1 批 |
| A02 | `addition/acid-hydration` | 烯烃酸催化水合 | 加成第 1 批 |
| A03 | `addition/halogen-addition` | 卤素加成（溴鎓离子，反式） | 加成第 1 批 |
| A04 | `addition/halohydrin` | 卤醇生成（区域选择性） | 加成第 1 批 |
| A05 | `addition/oxymercuration` | 羟汞化–脱汞（两阶段分支） | 加成第 1 批 |
| A06 | `addition/hydroboration` | 硼氢化–氧化（两阶段分支） | 加成第 2 批 |
| A07 | `addition/diene-hx` | 共轭二烯 1,2-/1,4-加成（动力学 / 热力学分支） | 加成第 2 批 |
| A08 | `addition/radical-hbr` | HBr 自由基加成（链增长两步） | 加成第 2 批 |
| A09 | `addition/alkyne-hx` | 炔烃加卤化氢（乙烯基正离子） | 加成第 2 批 |
| A10 | `addition/alkyne-hydration` | 炔烃水合（Hg²⁺；汞催化加水 / 互变两阶段） | 加成第 3 批 |
| A11 | `addition/alkyne-hydroboration` | 炔烃硼氢化（硼氢化 / 烯醇→醛两阶段） | 加成第 3 批 |
| A12 | `addition/cyanohydrin` | 氰醇生成（碱催化） | 加成第 3 批 |
| A13 | `addition/acetal` | 缩醛生成（酸催化，7 个基元步骤） | 加成第 3 批 |
| A14 | `addition/imine` | 亚胺生成（pH 4–5，6 个基元步骤） | 加成第 4 批 |
| A15 | `addition/felkin-anh` | Felkin–Anh 与螯合控制（主 / 次 / 螯合三分支） | 加成第 4 批 |
| A16 | `addition/michael` | 迈克尔加成 | 加成第 4 批 |
| A17 | `addition/corey-chaykovsky` | 硫叶立德环氧化 | 加成第 4 批 |
| A18 | `addition/simmons-smith` | Simmons–Smith 环丙烷化 | 加成第 5 批 |
| A19 | `addition/dichlorocarbene` | 二氯卡宾加成 | 加成第 5 批 |
| A20 | `addition/carbene-spin` | 单线态 / 三线态卡宾（两分支） | 加成第 5 批 |
| E01 | `elimination/e2` | E2（新薄荷基氯 / 薄荷基氯，三分支） | 消除第 1 批 |
| E02 | `elimination/e1` | E1（2-甲基-2-丁醇脱水，两分支） | 消除第 1 批 |
| E03 | `elimination/e1cb` | E1cB（羟醛产物脱水） | 消除第 1 批 |
| E04 | `elimination/zaitsev-hofmann` | Zaitsev / Hofmann（EtO⁻ / t-BuO⁻，四分支） | 消除第 1 批 |
| E05 | `elimination/hofmann-elimination` | 霍夫曼消除（两分支） | 消除第 2 批 |
| E06 | `elimination/cope-elimination` | Cope 消除 | 消除第 2 批 |
| E07 | `elimination/ester-pyrolysis` | 酯热解（两分支） | 消除第 2 批 |
| E08 | `elimination/chugaev` | Chugaev 消除 | 消除第 2 批 |
| E09 | `elimination/selenoxide` | 硒氧化物消除 | 消除第 3 批 |
| E10 | `elimination/alpha-elimination` | α-消除（卡宾生成） | 消除第 3 批 |
| E11 | `elimination/dehalogenation` | 邻二卤代物脱卤（反式） | 消除第 3 批 |
| E12 | `elimination/alkyne-formation` | 双重脱卤化氢生成炔（三步） | 消除第 3 批 |
| R01 | `rearrangement/wagner-meerwein` | Wagner–Meerwein 重排（新戊基，Ag⁺ 促进） | 重排第 1 批 |
| R02 | `rearrangement/pinacol` | 频哪醇重排 | 重排第 1 批 |
| R03 | `rearrangement/tiffeneau-demjanov` | Tiffeneau–Demjanov 扩环 | 重排第 1 批 |
| R04 | `rearrangement/benzilic-acid` | 二苯乙醇酸重排 | 重排第 1 批 |
| R05 | `rearrangement/favorskii` | Favorskii 重排（环丙酮中间体，5 个基元步骤） | 重排第 2 批 |
| R06 | `rearrangement/wolff` | Wolff 重排（光解，协同迁移至烯酮） | 重排第 2 批 |
| R07 | `rearrangement/beckmann` | Beckmann 重排（环己酮肟 → 己内酰胺） | 重排第 2 批 |
| R08 | `rearrangement/hofmann-rearrangement` | Hofmann 重排（N-溴代酰胺 → 异氰酸酯） | 重排第 2 批 |
| R09 | `rearrangement/curtius` | Curtius 重排（热，协同） | 重排第 3 批 |
| R10 | `rearrangement/schmidt` | Schmidt 反应（亚胺重氮离子 → 己内酰胺） | 重排第 3 批 |
| R11 | `rearrangement/baeyer-villiger` | Baeyer–Villiger 氧化（Criegee 中间体） | 重排第 3 批 |
| R12 | `rearrangement/hock` | Hock 重排（异丙苯法，6 个基元步骤） | 重排第 3 批 |
| R13 | `rearrangement/fries` | Fries 重排（邻位，AlCl₃） | 重排第 4 批 |
| R14 | `rearrangement/stevens` | [1,2]-Stevens 重排（自由基对） | 重排第 4 批 |
| R15 | `rearrangement/wittig-12` | [1,2]-Wittig 重排（自由基对） | 重排第 4 批 |
| P01 | `pericyclic/diels-alder` | Diels–Alder 反应（内型 / 外型分支） | 阶段 1 |
| P02 | `pericyclic/diels-alder-regio` | Diels–Alder 区域选择性（“邻位”、内型） | 周环第 1 批 |
| P03 | `pericyclic/electrocyclic-4pi` | 4π 电环化（热顺旋 / 光对旋，两分支） | 周环第 1 批 |
| P04 | `pericyclic/electrocyclic-6pi` | 6π 电环化（热对旋 / 光顺旋，两分支） | 周环第 1 批 |
| P05 | `pericyclic/nazarov` | Nazarov 环化（5 个基元步骤） | 周环第 1 批 |
| P06 | `pericyclic/photo-2plus2` | 光化学 [2+2]（三线态双自由基） | 周环第 2 批 |
| P07 | `pericyclic/ketene-2plus2` | 烯酮 [2+2]（[π2s+π2a]） | 周环第 2 批 |
| P08 | `pericyclic/dipolar-cycloaddition` | 1,3-偶极环加成（Huisgen） | 周环第 2 批 |
| P09 | `pericyclic/cope` | Cope 重排（椅式过渡态） | 周环第 2 批 |
| P10 | `pericyclic/claisen` | Claisen 重排（芳香 Claisen + 互变） | 周环第 3 批 |
| P11 | `pericyclic/sigmatropic-15h` | [1,5]-H 迁移（同面） | 周环第 3 批 |
| P12 | `pericyclic/wittig-23` | [2,3]-Wittig 重排（信封式过渡态） | 周环第 3 批 |
| P13 | `pericyclic/ene` | 烯反应（1-丁烯 + 马来酸酐） | 周环第 3 批 |
| P14 | `pericyclic/cheletropic` | 螯变反应（丁二烯 + SO₂） | 周环第 3 批 |
| O01 | `oxidation/chromium-oxidation` | 铬(VI) 氧化醇（铬酸酯类 E2 消除） | 氧化第 1 批 |
| O02 | `oxidation/swern` | Swern 氧化（硫叶立德五元环消除） | 氧化第 1 批 |
| O03 | `oxidation/dess-martin` | Dess–Martin 氧化（三步） | 氧化第 1 批 |
| O04 | `oxidation/epoxidation` | 过氧酸环氧化（蝴蝶过渡态） | 氧化第 1 批 |
| O05 | `oxidation/sharpless-epoxidation` | Sharpless 不对称环氧化（单体简化模型，含催化循环） | 氧化第 2 批 |
| O06 | `oxidation/osmium-dihydroxylation` | OsO₄ 双羟基化（[3+2] + 两步水解，含催化循环） | 氧化第 2 批 |
| O07 | `oxidation/permanganate` | 高锰酸钾双羟基化 | 氧化第 2 批 |
| O08 | `oxidation/ozonolysis` | 臭氧化（Criegee 机理 + Me₂S 还原，4 个基元步骤） | 氧化第 2 批 |
| O09 | `oxidation/wacker` | Wacker 氧化（反式 / 顺式羟基钯化分支，含催化循环） | 氧化第 3 批 |
| O10 | `oxidation/periodate` | 高碘酸断裂邻二醇（环状高碘酸酯） | 氧化第 3 批 |
| O11 | `oxidation/riley` | Riley 氧化（ene → [2,3]-σ 迁移 → 水解） | 氧化第 3 批 |
| O12 | `oxidation/benzylic-oxidation` | 苄位侧链氧化（HAT + 氧回弹） | 氧化第 3 批 |
| D01 | `reduction/nabh4` | 硼氢化钠还原与 Luche 还原（环己酮 / 烯酮 1,4 / Luche 1,2 三分支） | 还原第 1 批 |
| D02 | `reduction/lialh4` | 氢化铝锂还原酯和酰胺（酯 / 酰胺两分支） | 还原第 1 批 |
| D03 | `reduction/dibal` | DIBAL-H 部分还原酯成醛（铝半缩醛 + 后处理） | 还原第 1 批 |
| D04 | `reduction/stereoselective-hydride` | 环己酮的立体选择还原（直立 / 平伏进攻两分支） | 还原第 1 批 |
| D05 | `reduction/catalytic-hydrogenation` | 多相催化氢化（Horiuti–Polanyi，表面示意，含循环图） | 还原第 2 批 |
| D06 | `reduction/lindlar` | Lindlar 部分氢化（顺式烯烃） | 还原第 2 批 |
| D07 | `reduction/dissolving-metal-alkyne` | 溶解金属还原炔烃（反式烯烃） | 还原第 2 批 |
| D08 | `reduction/birch` | 伯奇还原（苯甲醚） | 还原第 2 批 |
| D09 | `reduction/clemmensen` | Clemmensen 还原（有机锌 / 锌卡宾路径，存在争议） | 还原第 3 批 |
| D10 | `reduction/wolff-kishner` | Wolff–Kishner 还原（从腙开始，黄鸣龙改良） | 还原第 3 批 |
| D11 | `reduction/mpv-oppenauer` | MPV 还原 / Oppenauer 氧化（六元环负氢转移，含循环图） | 还原第 3 批 |
| D12 | `reduction/cbs` | CBS 不对称还原（简化催化剂骨架，含循环图） | 还原第 3 批 |
| D13 | `reduction/reductive-amination` | 还原胺化（NaBH₃CN，pH ≈ 6） | 还原第 3 批 |
| C01 | `carbonyl/enolate-control` | 烯醇负离子的生成：动力学与热力学控制 | 羰基第 1 批 |
| C02 | `carbonyl/enolate-c-o-alkylation` | 烯醇负离子的 C-烷基化与 O-硅基化 | 羰基第 1 批 |
| C03 | `carbonyl/aldol` | 羟醛加成与缩合（乙醛 → 巴豆醛，E1cB 脱水） | 羰基第 1 批 |
| C04 | `carbonyl/claisen-schmidt` | Claisen–Schmidt 交叉羟醛缩合（丙酮 + 苯甲醛） | 羰基第 1 批 |
| C05 | `carbonyl/zimmerman-traxler` | 硼烯醇羟醛反应（椅式过渡态；Z → syn，E → anti） | 羰基第 2 批 |
| C06 | `carbonyl/claisen-condensation` | Claisen 酯缩合（乙酸乙酯 → 乙酰乙酸乙酯） | 羰基第 2 批 |
| C07 | `carbonyl/dieckmann` | Dieckmann 缩合（己二酸二乙酯 → 2-氧代环戊烷甲酸乙酯） | 羰基第 2 批 |
| C08 | `carbonyl/malonic-acetoacetic` | 丙二酸酯合成（烷基化；六元环脱羧） | 羰基第 2 批 |
| C09 | `carbonyl/knoevenagel` | Knoevenagel 缩合（烯醇负离子路径；哌啶画成 NH₃） | 羰基第 3 批 |
| C10 | `carbonyl/mannich` | Mannich 反应（酸催化，烯醇进攻亚胺离子） | 羰基第 3 批 |
| C11 | `carbonyl/robinson` | Robinson 环化（Michael 加成；分子内羟醛缩合） | 羰基第 3 批 |
| C12 | `carbonyl/wittig` | Wittig 反应（无盐、非稳定叶立德，cis-OPA → Z） | 羰基第 3 批 |
| C13 | `carbonyl/hwe` | Horner–Wadsworth–Emmons（trans-OPA → E；膦酸酯乙基画成甲基） | 羰基第 4 批 |
| C14 | `carbonyl/stork-enamine` | Stork 烯胺反应（烯胺 + 丙烯腈，水使碳质子化） | 羰基第 4 批 |
| C15 | `carbonyl/cannizzaro` | Cannizzaro 反应（负氢转移；SET 路径存在争议） | 羰基第 4 批 |
| C16 | `carbonyl/benzoin` | 安息香缩合（CN⁻ 催化，极性反转） | 羰基第 4 批 |
| X01 | `radical/radical-cyclization` | 5-exo-trig 自由基环化（Bu₃SnH 链反应） | 自由基第 1 批 |
| X02 | `radical/barton-mccombie` | Barton–McCombie 脱氧（异丙基黄原酸酯） | 自由基第 1 批 |
| X03 | `radical/barton-decarboxylation` | Barton 脱羧（硫羟肟酸酯，芳构化驱动 N–O 断裂） | 自由基第 1 批 |
| X04 | `radical/kolbe` | Kolbe 电解（Pt 阳极记账，自由基偶联） | 自由基第 1 批 |
| X05 | `radical/pinacol-coupling` | 频哪醇偶联（Mg 两次单电子转移，螯合偶联） | 自由基第 2 批 |
| X06 | `radical/acyloin` | 偶姻缩合（Na，分子内偶联成环；二酮中间体存在争议） | 自由基第 2 批 |
| X07 | `radical/autoxidation` | 自动氧化（枯烯，链传递两步） | 自由基第 2 批 |
| X08 | `radical/hlf` | Hofmann–Löffler–Freytag（hν 均裂、1,5-HAT、C–Cl 形成） | 自由基第 2 批 |
| M01 | `organometallic/grignard` | 格氏试剂（对丙酮加成；Mg 表面生成分支） | 金属有机第 1 批 |
| M02 | `organometallic/organolithium` | 有机锂（锂–卤交换经 ate 络合物；对苯甲醛加成分支） | 金属有机第 1 批 |
| M03 | `organometallic/gilman` | Gilman 试剂共轭加成（π 络合 → Cu(III) → 还原消除） | 金属有机第 1 批 |
| M04 | `organometallic/suzuki` | 铃木偶联（含催化循环） | 阶段 1 |
| M05 | `organometallic/sonogashira` | 薗头偶联（钯循环 / 铜循环切换） | 金属有机第 1 批 |
| M06 | `organometallic/heck` | Heck 反应（中性路径：膦解离、顺式插入、旋转、顺式 β-H 消除，得 E 产物） | 金属有机第 2 批 |
| M07 | `organometallic/buchwald-hartwig` | Buchwald–Hartwig C–N 偶联（单膦 L·Pd，胺配位–去质子化–还原消除） | 金属有机第 2 批 |
| M08 | `organometallic/metathesis` | 烯烃复分解（Chauvin 机理，1,7-辛二烯关环） | 金属有机第 2 批 |
| M09 | `organometallic/wilkinson` | Wilkinson 氢化（氢化物路径，顺式加成） | 金属有机第 2 批 |
| M10 | `organometallic/noyori` | Noyori 不对称氢化（β-酮酯，内层单氢化物，(R)-BINAP → (R)-醇） | 金属有机第 3 批 |
| M11 | `organometallic/tsuji-trost` | Tsuji–Trost 烯丙基取代（两次翻转、净保持） | 金属有机第 3 批 |
| M12 | `organometallic/hydroformylation` | 氢甲酰化（Heck–Breslow，直链醛） | 金属有机第 3 批 |
| M13 | `organometallic/reformatsky` | Reformatsky 反应（锌烯醇盐，六元椅式过渡态） | 金属有机第 3 批 |
| M14 | `organometallic/monsanto` | 甲醇羰基化（Monsanto，SN2 式氧化加成决速） | 金属有机第 3 批 |

### 知识

- 目录尚未起草（路线图阶段 4）。

## 无机化学 · 物理化学 · 分析化学 · 高分子与超分子化学 · 生物化学 · 药物化学 · 材料化学

- 反应、知识：均未开始（路线图阶段 6）。

## 书库

- 未开始（路线图阶段 3a 之后，随笔记提供开始）。

## 练习库 · 合成库 · 数据表 · 计算工具 · 术语表

- 未开始。

## 翻译

- 内容翻译暂停。已完成：取代模块（S01–S25，1233 条 × 英 / 日 / 芬）。

## 已知问题

- 翻译后能量剖面图中较长的点标签可能与 ΔG‡ 标注轻微重叠（如英文 S14 “Benzyne”），中文不受影响。

- Suzuki：顺式 L₂Pd 示意结构较拥挤，转金属化前后几帧仍有短的非键 H···H 接触（界面说明中已注明）。
- 3D 默认视角：沿数据给出的方向，按所有关键帧原子的投影范围自动居中并取最小距离（数据中的 target / dist 只作起点）。离去基团走得远的反应分子仍会偏小，可用滚轮放大。
- 校验脚本在移植中发现并修正的原型问题：卤代、傅–克烷基化 / 酰基化、自由基卤代（终止步）、亲核酰基取代（酸）、α-卤代（酸）的能量图有过渡态却没有对应关键帧，已补上过渡态帧；亲核酰基取代（酸）有两个过渡态低于相邻中间体，已改正。
- 亲核酰基取代（酸催化）原型中 H₃O⁺ 在两次质子转移之间直接穿过分子；现改为经自动选择的绕行点移动，并增加了中间帧。
- 引擎规定弯箭头必须从孤对电子或键出发、指向原子或键。原型中 SRN1、Sandmeyer、NBS 有从环中心或原子出发的箭头，已改为从键或不画出的单电子位点出发。
- 1440 px 宽度下催化循环图在能量剖面图下方；≥1500 px 时两图并排。
- `helpers.ts` 的 `SUBST.grow`、`XH2` 新增的可选参数默认值保持原构象，已完成反应不受影响。
- 加成反应新增 `helpers.ts` 的 `alkenePair`（双键在 xz 平面、π 法向 +y 的 sp²→sp³ 构建器）；`SUBST` 增加 Bu。环己烯构建器 `cyclohexene` / `CYHEX_ATOMS` / `cyhexBonds` 已移到 helpers（A03、A06 共用）。
- 部分视角下仍有原子前后遮挡（如 A02 C1 上的一个 H、A03 溴鎓离子中 C1 与 C6），可拖动旋转查看。
- 第 3 批原计划 A10–A14，A13 缩醛步骤多（21 个关键帧），A14 亚胺生成移到下一批。
- `helpers.ts` 新增 `cisButene`（顺-2-丁烯，可选 C2 取代基旋转 / 反式）与 `cyclohexene`；仅新增导出，已完成反应不受影响。
- `elimination/e2.ts` 导出了椅式构建函数（`ring`、`axEq`、`build`、`MEN_A`、`ATOMS`），供 E08 复用。
- R03 的七元环由六元椅式与起伏七边形线性插值得到，中间帧键角为示意。
- `rearrangement/beckmann.ts` 额外导出了环几何（`BECKMANN_POS`、`beckmannRing`、`BECKMANN_N6`），供 R10、R11 复用；R07 数据本身不变。
- 校验规则调整（重排第 4 批）：鱼钩箭头现在也可以从孤对电子出发（表示其中一个电子移动，用于均裂 / 单电子转移步骤）；改为检查“双电子箭头不能从单电子出发”。已完成反应全部重新通过校验，无需修改。
- e2e 中“切换反应释放 GPU 资源”测试会两次遍历所有已实现反应的所有关键帧，耗时随目录增长；周环第 2 批时超过原来的 180 s 上限，已把该测试单独放宽到 600 s。全套 e2e 偶尔因机器负载出现个别超时，单独重跑可通过。
- 氧化第 2 批：O06 / O07 的四中心水解过渡态、O08 的环状中间体用数据文件内的小型几何松弛（键长 + 理想键角）生成，过渡态几何为示意；O05 的 Ti 位置由网格搜索确定。催化循环图在最后一帧回到起点节点（表示催化剂再生），而三维画面停在 Os(VI) / 产物配合物，说明文字中已写明。
- 氧化第 3 批：`helpers.ts` 新增导出 `relax`（重原子键长 / 键角松弛）、`addH`（按邻接自动加氢、跨帧保持 H 编号连续）、`lerpPos`、`DistC`，仅新增导出，已完成反应不受影响（O08 仍用文件内自带的同等实现）。
- O12 只画到第一次苄位 C–H 氧化（苄醇），后续氧化到苯甲酸只在说明中描述；O09 的 η²-烯烃配位用两根半键（虚线）表示。
- 修正 O07 影响因素文字：“末端 =CH₂ 变成 CO₂”改为“若是末端烯烃”。
- 还原第 1 批：`helpers.ts` 的 `addH` 修正——两个 H 的交换判断只在两者都有记忆方向时进行（之前缺一个时会报错），已完成反应不受影响。
- 用 `relax` 时环上的 H 不能放进去（会被非键排斥推开），D02 / D03 只松弛重原子。
- D02 酰胺分支：N,N-二甲基苯甲酰胺的酰基平面相对苯环扭转约 70°（N-甲基与邻位 H 的位阻），与实际情况一致。
- 还原第 2 批：`CycleNode.e` 改为可选（金属表面没有有意义的价电子数），循环图在缺省时只显示氧化态；已完成反应无需修改。
- D05 导出了 Pd 表面构建件（`PD`、`PD_ATOMS`、`H2_SITES`、`methylMemo`、`SURFACE_CYCLE`），D06 复用。
- 还原第 3 批：校验脚本新增一条检查——键的 `ref: '@名称'` 必须有对应的 `centers.名称`（D13 曾因写成 `ph` 导致播放时渲染报错，e2e 超时）；已完成反应全部通过。
- 本批 e2e 期间电脑曾进入睡眠，单项测试显示耗时 5.8 h，重跑正常（keep-awake 设置是关闭的）。
- 羰基第 1 批：C03 / C04 共用 `aldolBody()`（`carbonyl/aldol.ts` 导出），几何由内坐标（NeRF）构建，二面角约定见文件注释。
- 孤对电子方向修正（羰基第 1 批后）：sp² 氧（羰基、酯羰基、臭氧端基 O、SeO₂ 的 O）的两对孤对电子原写成 `az: 90/270`（垂直于 π 平面），已改为 `az: 0/180`（σ 平面内），涉及 17 个文件；CBS 中与 B 配位的酮氧改为平面内、与 B 反侧。金属 / 碘的端基氧（MnO₄⁻、OsO₄、IO₄⁻、DMP 的 I）方向本身不确定，未改；Riley 中烯丙基亚硒酸的 Se–O 未改；Curtius / Hofmann 的异氰酸酯 O 本来就应垂直于 R–N=C 平面，只把 ref 改为迁移后的芳基碳，避免与 O=C=N 轴共线时方向不确定。
- 羰基第 2 批：C05 的 syn / anti 由三维几何计算（`synAnti()`，比较两个手性中心相对锯齿链的取向），不是手写标签；C06 / C07 共用 `claisenBody()`（`carbonyl/claisen-condensation.ts`），C07 的成环链 C3–C5 每帧单独松弛。
- 羰基第 3 批：`aldolBody()` 增加了 `ra: 'OEt'`、`h1: 'CO2Et'`（丙二酸酯）、`base: 'pip'`（胺碱，画成 NH₃ / NH₄⁺）三个选项；C03 / C04 不受影响（已重新校验并通过 e2e）。C11 的分子内羟醛阶段对 C1–OH 加了距离约束，使它在 E1cB 一步与碳负离子 p 轨道近似平行（约 17°）。
- 羰基第 3 批 e2e：全量运行耗时 1.1 h（电脑较慢），“切换反应释放 GPU 资源”一项超时（10 min 上限）；单独重跑 4.3 min 通过。该测试耗时随反应数增长，后续可能需要放宽上限或分段。
- 羰基第 4 批：C16 原计划用一个水分子同时完成 O-质子化与 C-去质子化（协同接力），但 1,2-关系的两个 H 在过渡态中相距仅 0.7 Å，改为教材的两步溶剂质子转移。
- M05 Sonogashira 只有一个 `cycle` 字段：铜循环做成只覆盖 `cycle` 的变体（影响因素“显示的催化循环”），动画与能量图两者共用。
- M05 转金属化后增加了一个稳定帧（炔基转入 Pd 平面），避免炔基长棒在一次插值中转过约 95° 而变短。
- M06 / M09：插入后的 σ-烷基 / 烷基氢化物的构象（构型）变化各画了额外的稳定帧（同一中间体），不对应能量图上的点。
- M07：胺配位用 Pd–N 共价键加 Lewis 形式电荷 N⁺ / Pd⁻ 记账（同一对原子之间只能有一个键对象，无法从配位键切换成共价键）。
- M10 / M13：金属–氧键（Ru–O、Zn–O）按配位键画，烷氧基 / 烯醇氧的 O⁻ 与金属的 + 只用于记账；M12 / M14：CO 画成 ⁻C≡O⁺，酰基碳–金属键按配位键记账（Cb⁻）。
- e2e：全部反应实现后，site 测试中“尚未实现”页面的检查改为在没有未实现反应时跳过。
- 交付：除多文件版 dist/ 外，新增单文件版 release/chemical-universe.html（npm run build:single，全部 JS/CSS 内联，可双击用 file:// 打开）；npm run test:single 用 file:// 逐个打开 149 个反应测试（150 项通过）。
