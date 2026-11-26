# CHEMICAL UNIVERSE

[English](README.en.md) · 中文

CHEMICAL UNIVERSE 是一个开源的化学学习网站，目的是打破知识付费，让每个人都能公平地获得优质的化学教育。网站最看重化学正确性，以及能直观看出“为什么”：反应在轨道层面为什么能发生，一个规律怎样从第一性原理推出来。

网站内容由 AI 辅助生成，尚未全部经过人工审核，可能有错误；发现错误请按下文“报告错误”提交。

- 源代码仓库：https://github.com/garnettdonnie7-svg/chemical-universe
- 整体路线：`docs/ROADMAP.md`；进度：`docs/PROGRESS.md`

## 当前内容

- 首页 `#/`（临时样式）→ 化学库 `#/library`：N₂ 价层分子轨道能级图，每条能级对应一个学科（能级高低只是布局，不代表学科的重要程度）。
- 8 个学科都已注册，每个学科分“反应”和“知识”两部分；目录为空的部分显示“建设中”。
- 有机化学：反应 10 个模块、149 个反应全部完成（以 `docs/catalog.md` 为准）：取代 25、加成 20、消除 12、重排 15、周环 14、氧化 12、还原 13、羰基缩合与烯醇化学 16、自由基 8、金属有机与过渡金属催化 14。每个反应都有 3D 机理动画、轨道示意、弯箭头、能量剖面图（催化反应另有催化循环图）、分步说明、影响因素切换和 PNG 导出。知识部分尚未开始。
- 关于 `#/about`、勘误记录 `#/errata`。
- 待核实与存在争议的内容见 `docs/UNCERTAIN.md`，已改正的错误见 `docs/ERRATA.md`。

## 本地运行

需要 Node.js 26 或更高版本（脚本直接用 `node` 运行 `.ts` 文件）。

```powershell
npm install        # 安装依赖（版本已锁定）
npm run dev        # 开发服务器 http://localhost:5173
npm run validate   # 数据校验
npm run test:e2e   # Playwright 端到端测试（会先构建；截图保存在 tests/screenshots/）
npm run catalog    # 修改 docs/catalog.md 后重新生成目录数据
```

第一次运行 e2e 前需要安装浏览器：`npx playwright install chromium`。

## 构建

```powershell
npm run build          # 类型检查并构建到 dist/
npm run preview        # 预览构建结果
npm run build:single   # 单文件版 release/chemical-universe.html（不进 git）
npm run test:single    # 用 file:// 打开单文件版逐个测试
```

`dist/` 使用相对路径和 hash 路由，可以放在任意静态服务器上运行，不需要联网，例如 `python -m http.server -d dist`。直接双击 `dist/index.html`（file:// 协议）时浏览器会阻止按需加载的模块；需要双击打开时用单文件版：它把全部 JS / CSS（含 three.js 和全部数据）内联进一个文件，代价是首次打开时一次性加载全部内容。

## 部署

部署平台是 GitHub Pages：`.github/workflows/pages.yml` 构建 `dist/` 并发布，只能在 GitHub 的 Actions 页面手动触发（workflow_dispatch）。发布前需要在仓库设置中把 Pages 的来源设为“GitHub Actions”。

每次提交和每个拉取请求都会运行 CI（`.github/workflows/ci.yml`）：`npm run validate`、`npm run build`、`npm run build:single`，以及站点 e2e 和受影响部分的 e2e。CI 不通过的不能合并。

## 语言

界面支持中文、English、日本語、Suomi，右上角下拉菜单切换；首次打开跟随浏览器语言（不在这四种之内时用英语）。网站名称 CHEMICAL UNIVERSE 不翻译。内容先只写中文，内容翻译暂停，缺译文时显示中文原文。翻译规范见 `CONTRIBUTING.md`。

## 报告错误与参与贡献

- 报告错误：在仓库的 Issues 中新建，选择“化学错误”或“网站问题”模板。网站的每个条目页都有“报告错误”链接，会自动带上页面位置。
- 参与贡献：见 [CONTRIBUTING.md](CONTRIBUTING.md)。外部贡献要先通过全部验证，并经维护者同意后合并。

## 许可证

- **代码**：MIT，见 [LICENSE](LICENSE)。包括 `src/`（下列内容文件除外）、`scripts/`、`tests/`、配置文件，以及界面词典 `src/i18n/index.ts`。
- **内容**：CC BY 4.0，见 [LICENSE-CONTENT](LICENSE-CONTENT)。包括：
  - `src/data/**`：反应与知识的数据、目录、审核状态、勘误；
  - `src/i18n/names.ts`、`src/i18n/rx/**`：名称与反应说明的译文；
  - `docs/catalog.md`、`docs/catalog/**`、`docs/UNCERTAIN.md`、`docs/ERRATA.md`、`docs/books/**`；
  - `content/**`：书库笔记与图片（文件另有声明的除外）；
  - 由以上内容导出的开放数据（JSON / CSV）。
- 第三方依赖及其许可证见 [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md)。

## 隐私

网站不使用任何统计、追踪或 cookie，运行时不向外部发送请求。语言、界面布局等设置只保存在用户本机的浏览器里。

## 新增内容

- 新增反应：在 `src/data/<subject_id>/<module_id>/<item_id>.ts` 新建一个文件，默认导出符合 `src/engine/types.ts` 中 `Reaction` 类型的对象；条目必须已在对应目录中（有机为 `docs/catalog.md`）。页面和引擎代码不用改。
- 审核状态记在 `src/data/review.ts`；只有维护者或其指定的审核人能把条目改为“已审核”。

## 文档

- `CLAUDE.md`：项目规则
- `docs/ROADMAP.md`：路线图
- `docs/spec/`：练习库、合成库、数据表、计算工具、术语表的规格
- `docs/catalog.md`：有机反应目录
- `docs/PROGRESS.md`：进度
- `docs/UNCERTAIN.md`：待核实事项
- `docs/ERRATA.md`：勘误记录
