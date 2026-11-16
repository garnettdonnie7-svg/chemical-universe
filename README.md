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

注意：直接双击 `dist/index.html`（file:// 协议）时，浏览器会阻止按需加载的模块，请用静态服务器打开。

## 新增反应

在 `src/data/organic/<module_id>/<reaction_id>.ts` 新建一个文件，默认导出符合 `src/engine/types.ts` 中 `Reaction` 类型的对象；`reaction_id` 必须已在 `docs/catalog.md` 中。页面和引擎代码不用改。

## 文档

- `CLAUDE.md`：项目规则
- `docs/catalog.md`：反应目录（收录范围以它为准）
- `docs/PROGRESS.md`：进度与下一批计划
- `docs/UNCERTAIN.md`：待核实事项
