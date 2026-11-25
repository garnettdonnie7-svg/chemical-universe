# CHEMICAL UNIVERSE

个人学习用的化学可视化网站，目前只做有机化学反应机理。

## 本地运行

需要 Node.js（本机使用解压在 `%USERPROFILE%\tools\node-v26.13.0-win-x64` 的便携版，不在系统 PATH 中）。在 PowerShell 中先临时加入 PATH：

```powershell
$env:Path = "$env:USERPROFILE\tools\node-v26.13.0-win-x64;$env:Path"
```

然后：

```powershell
npm install        # 安装依赖（版本已锁定）
npm run dev        # 开发服务器
npm run build      # 构建到 dist/
npm run preview    # 预览构建结果
npm run validate   # 反应数据校验
npm run test:e2e   # Playwright 端到端测试（会先构建；截图保存在 tests/screenshots/）
npm run catalog    # 修改 docs/catalog.md 后重新生成目录数据
```

`dist/` 使用相对路径和 hash 路由，可以放在任意静态服务器上运行，不需要联网。也可以不用 Node，直接用任意静态服务器打开 `dist/`，例如 `python -m http.server -d dist`。

注意：直接双击 `dist/index.html`（file:// 协议）时，浏览器会阻止按需加载的模块，请用静态服务器打开；需要双击打开时用下面的单文件版。

## 当前内容

- 首页 `#/`（临时样式）→ 化学库 `#/library`：N₂ 价层分子轨道能级图，每条能级对应一个学科（能级高低只是布局，不代表学科的重要程度）。
- 8 个学科都已注册，每个学科分“反应”和“知识”两部分；目录为空的部分显示“建设中”。
- 有机化学：反应 10 个模块、149 个反应全部完成（以 `docs/catalog.md` 为准）：取代 25、加成 20、消除 12、重排 15、周环 14、氧化 12、还原 13、羰基缩合与烯醇化学 16、自由基 8、金属有机与过渡金属催化 14。每个反应都有 3D 机理动画、轨道示意、弯箭头、能量剖面图（催化反应另有催化循环图）、分步说明、影响因素切换和 PNG 导出。知识部分尚未开始。
- 关于 `#/about`：项目目的、许可证（代码 MIT，内容 CC BY 4.0）、AI 生成内容的声明、隐私说明。
- 待核实与存在争议的内容见 `docs/UNCERTAIN.md`；整体路线见 `docs/ROADMAP.md`。

## 语言

界面支持中文、English、日本語、Suomi，右上角下拉菜单切换；首次打开跟随浏览器语言（不在这四种之内时用英语），网站名称不翻译。中文是原文，其他语言为翻译，术语待核实；尚未翻译的反应说明显示中文原文。

## 单文件版（直接双击打开）

```powershell
npm run build:single   # 生成 release/chemical-universe.html（约 2 MB，不进 git）
npm run test:single    # 生成后用 file:// 打开逐个反应测试
```

`release/chemical-universe.html` 把全部 JS / CSS（含 three.js 与 149 个反应的数据）内联进一个文件，双击即可在浏览器中打开，不需要服务器，也不需要联网。代价是首次打开时一次性加载全部内容；多文件版 `dist/` 按需加载，适合放在静态服务器上。

## 新增反应

在 `src/data/organic/<module_id>/<reaction_id>.ts` 新建一个文件，默认导出符合 `src/engine/types.ts` 中 `Reaction` 类型的对象；`reaction_id` 必须已在 `docs/catalog.md` 中。页面和引擎代码不用改。

## 文档

- `CLAUDE.md`：项目规则
- `docs/catalog.md`：反应目录（收录范围以它为准）
- `docs/PROGRESS.md`：进度与下一批计划
- `docs/UNCERTAIN.md`：待核实事项
