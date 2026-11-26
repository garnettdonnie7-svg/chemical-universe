# 第三方许可证（Third-party licences）

网站运行时只包含一个第三方库（three.js），它会被打包进 dist/ 和单文件版；其余都是开发和构建工具，不进入发布的网站。
The published site bundles a single third-party library (three.js); everything else is a development or build tool and is not shipped.

本表由 node_modules 中各包的 package.json 生成（Windows x64 环境；其他平台的可选原生包名称略有不同，许可证相同）。新增依赖时更新本表，并确认许可证与 MIT 兼容。
Generated from the package.json of each package in node_modules (Windows x64; optional native packages differ by platform with the same licences). Update this list whenever a dependency is added.

## 运行时 / Runtime

| 包 Package | 版本 Version | 许可证 Licence | 来源 Source |
|---|---|---|---|
| three | 0.187.0 | MIT | https://github.com/mrdoob/three.js |

## 开发与构建 / Development and build

| 包 Package | 版本 Version | 许可证 Licence | 来源 Source |
|---|---|---|---|
| @dimforge/rapier3d-compat | 0.12.0 | Apache-2.0 | https://github.com/dimforge/rapier.js |
| @oxc-project/types | 0.156.0 | MIT | https://github.com/oxc-project/oxc |
| @playwright/test | 1.65.1 | Apache-2.0 | https://github.com/microsoft/playwright |
| @rolldown/binding-win32-x64-msvc | 1.2.19 | MIT | https://github.com/rolldown/rolldown |
| @rolldown/pluginutils | 1.1.1 | MIT | https://github.com/rolldown/plugins |
| @tweenjs/tween.js | 23.1.3 | MIT | https://github.com/tweenjs/tween.js |
| @types/stats.js | 0.17.4 | MIT | https://github.com/DefinitelyTyped/DefinitelyTyped |
| @types/three | 0.187.0 | MIT | https://github.com/DefinitelyTyped/DefinitelyTyped |
| @types/webxr | 0.5.24 | MIT | https://github.com/DefinitelyTyped/DefinitelyTyped |
| @typescript/typescript-win32-x64 | 7.0.2 | Apache-2.0 | https://github.com/microsoft/TypeScript |
| detect-libc | 2.1.2 | Apache-2.0 | git://github.com/lovell/detect-libc |
| fdir | 6.5.0 | MIT | https://github.com/thecodrr/fdir |
| fflate | 0.8.3 | MIT | https://github.com/101arrowz/fflate |
| lightningcss | 1.33.0 | MPL-2.0 | https://github.com/parcel-bundler/lightningcss |
| lightningcss-win32-x64-msvc | 1.33.0 | MPL-2.0 | https://github.com/parcel-bundler/lightningcss |
| meshoptimizer | 1.1.1 | MIT | https://github.com/zeux/meshoptimizer |
| nanoid | 3.3.20 | MIT | ai/nanoid |
| picocolors | 1.1.1 | ISC | alexeyraspopov/picocolors |
| picomatch | 4.0.7 | MIT | micromatch/picomatch |
| playwright | 1.65.1 | Apache-2.0 | https://github.com/microsoft/playwright |
| playwright-core | 1.65.1 | Apache-2.0 | https://github.com/microsoft/playwright |
| postcss | 8.5.33 | MIT | postcss/postcss |
| rolldown | 1.2.19 | MIT | https://github.com/rolldown/rolldown |
| source-map-js | 1.2.2 | BSD-3-Clause | 7rulnik/source-map-js |
| tinyglobby | 0.2.17 | MIT | https://github.com/SuperchupuDev/tinyglobby |
| typescript | 7.0.2 | Apache-2.0 | https://github.com/microsoft/TypeScript |
| vite | 8.3.8 | MIT | https://github.com/vitejs/vite |

## 兼容性说明 / Compatibility

- three.js（MIT）与本项目的 MIT 许可证兼容。three.js (MIT) is compatible with this project's MIT licence.
- lightningcss（MPL-2.0）是 Vite 在构建时使用的 CSS 工具，不被复制进发布的网站；MPL-2.0 是文件级弱著佐权，只约束它自己的源文件，与以 MIT 发布本项目代码不冲突。lightningcss (MPL-2.0) is a build-time CSS tool used by Vite and is not copied into the published site; MPL-2.0 is file-level weak copyleft and does not conflict with releasing this project's code under MIT.
- 其余开发依赖为 MIT、ISC、Apache-2.0、BSD-3-Clause，均与 MIT 兼容。The remaining development dependencies are MIT, ISC, Apache-2.0 or BSD-3-Clause, all compatible with MIT.
