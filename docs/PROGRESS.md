# 进度（PROGRESS）

每次新会话先读本文件，从“下一批计划”继续。

## 当前状态（2026-11-16，阶段 2 第 3 批完成）

- 站点框架：首页（星空 + 学科星球，prefers-reduced-motion 时静止）、有机化学总览（各模块进度、跨模块相关反应）、反应查看页（3D / 能量剖面 / 催化循环 / 分步说明 / 影响因素 / 图层 / PNG 导出）、全站搜索。
- 通用引擎：`src/engine/`（关键帧插值、分支路径、催化循环、光激发标记、影响因素切换；切换反应时释放 geometry / material / texture；查看页与 three.js 按需加载）。
- 校验：`npm run validate`；e2e：`npm run test:e2e`（截图在 `tests/screenshots/`，不提交）。

## 已完成的反应（20 / 149）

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
| P01 | `pericyclic/diels-alder` | Diels–Alder 反应（内型 / 外型分支） | 阶段 1 |
| M04 | `organometallic/suzuki` | 铃木偶联（含催化循环） | 阶段 1 |

## 下一批计划

取代反应模块，按目录顺序，从 `mechanisms.html` 原型移植：

- 第 4 批：S19 烷烃自由基卤代、S20 NBS 烯丙/苄位溴代、S21 亲核酰基取代、S22 酮 α-卤代、S23 SE2
- 第 5 批：S24 SE1、S25 硅中心亲核取代（之后取代反应模块完成，停下等待确认）

取代反应模块全部完成后停下，等待确认再开始下一个模块。

## 已知问题

- Suzuki：顺式 L₂Pd 示意结构较拥挤，转金属化前后几帧仍有短的非键 H···H 接触（界面说明中已注明）。
- 3D 默认视角：沿数据给出的方向，按所有关键帧原子的投影范围自动居中并取最小距离（数据中的 target / dist 只作起点）。离去基团走得远的反应分子仍会偏小，可用滚轮放大。
- 原型中卤代、傅–克烷基化、傅–克酰基化的能量图有 Lewis 酸配位过渡态，却没有对应的关键帧（校验脚本发现）；移植时补上了配位过渡态帧。
- 引擎规定弯箭头必须从孤对电子或键出发、指向原子或键。原型中 SRN1、Sandmeyer 有从环中心或金属原子出发的箭头，已改为：从 π 键出发（ArI•⁻ 的额外电子进入 σ*(C–I)）、指向下一个 PhI 的 ipso 碳；Cu(I) 给出的电子用一个不画出的单电子位点作为箭头起点。
- 1440 px 宽度下催化循环图在能量剖面图下方；≥1500 px 时两图并排。
- `helpers.ts` 的 `SUBST.grow` 新增可选参数 `roll`、`hint`（默认值保持原构象，已完成反应不受影响）。
