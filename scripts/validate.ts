// npm run validate: structural checks on the catalog and every reaction data file.
import { readFileSync, readdirSync, statSync } from 'node:fs';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { join } from 'node:path';
import { parseCatalog, renderGenerated } from './catalog-parse.ts';
import { validateReaction } from '../src/engine/validate.ts';
import type { Reaction } from '../src/engine/types.ts';
import { CJK, MARKERS, sourceStrings, type RxDict, type TLang } from '../src/i18n/rx-paths.ts';
import { existsSync } from 'node:fs';

const root = fileURLToPath(new URL('..', import.meta.url));
const issues: string[] = [];

// 1. catalog parses cleanly and the generated module is in sync
const md = readFileSync(join(root, 'docs/catalog.md'), 'utf8');
const parsed = parseCatalog(md);
issues.push(...parsed.problems.map((p) => `catalog: ${p}`));
const generated = readFileSync(join(root, 'src/data/organic/catalog.generated.ts'), 'utf8').replace(/\r\n/g, '\n');
if (generated !== renderGenerated(parsed)) issues.push('catalog: src/data/organic/catalog.generated.ts 与 docs/catalog.md 不同步，请运行 node scripts/gen-catalog.ts');
const catalog = parsed.entries.map((e) => ({ id: e.id, module: e.module }));

// 2. every reaction data file
const dataDir = join(root, 'src/data/organic');
let count = 0;
const loaded: Record<string, Reaction> = {};
for (const mod of readdirSync(dataDir)) {
  const dir = join(dataDir, mod);
  if (!statSync(dir).isDirectory()) continue;
  if (!parsed.modules.some((m) => m.id === mod)) issues.push(`目录 ${mod} 不是目录中的模块`);
  for (const f of readdirSync(dir).filter((x) => x.endsWith('.ts'))) {
    const id = f.replace(/\.ts$/, '');
    try {
      const m = await import(pathToFileURL(join(dir, f)).href);
      const rx = m.default as Reaction;
      if (!rx) {
        issues.push(`${mod}/${id}: 没有默认导出`);
        continue;
      }
      issues.push(...validateReaction(rx, { module: mod, file: id, catalog }));
      loaded[`${mod}/${id}`] = rx;
      count++;
    } catch (e) {
      issues.push(`${mod}/${id}: 载入失败：${(e as Error).message}`);
    }
  }
}

// 3. translations of reaction text (src/i18n/rx/<lang>/<module>.ts): keys must match current source strings,
//    values must be non-empty, en / fi must not keep Chinese characters, and the 待核实 / 存在争议 markers must survive
const coverage: string[] = [];
let totalSrc = 0;
const srcOf: Record<string, Record<string, string>> = {};
for (const [k, rx] of Object.entries(loaded)) {
  srcOf[k] = sourceStrings(rx);
  totalSrc += Object.keys(srcOf[k]).length;
}
for (const l of Object.keys(MARKERS) as TLang[]) {
  let done = 0;
  const dir = join(root, 'src/i18n/rx', l);
  if (existsSync(dir)) {
    for (const f of readdirSync(dir).filter((x) => x.endsWith('.ts'))) {
      const mod = f.replace(/\.ts$/, '');
      const where = `i18n/${l}/${mod}`;
      let dict: RxDict;
      try {
        dict = (await import(pathToFileURL(join(dir, f)).href)).default as RxDict;
      } catch (e) {
        issues.push(`${where}: 载入失败：${(e as Error).message}`);
        continue;
      }
      for (const [rid, tr] of Object.entries(dict)) {
        const src = srcOf[`${mod}/${rid}`];
        if (!src) {
          issues.push(`${where}: 没有反应 ${rid}`);
          continue;
        }
        for (const [path, v] of Object.entries(tr)) {
          const zh = src[path];
          if (zh === undefined) issues.push(`${where}/${rid}: 原文中没有 ${path}（原文已改动？）`);
          else if (!v.trim()) issues.push(`${where}/${rid}: ${path} 译文为空`);
          else {
            if (l !== 'ja' && CJK.test(v)) issues.push(`${where}/${rid}: ${path} 译文含汉字`);
            if (zh.includes('待核实') && !v.includes(MARKERS[l].tbd)) issues.push(`${where}/${rid}: ${path} 缺少"${MARKERS[l].tbd}"标记`);
            if (zh.includes('存在争议') && !v.includes(MARKERS[l].disputed)) issues.push(`${where}/${rid}: ${path} 缺少"${MARKERS[l].disputed}"标记`);
            done++;
          }
        }
      }
    }
  }
  coverage.push(`${l} ${done}/${totalSrc}`);
}

if (issues.length) {
  console.error(issues.join('\n'));
  console.error(`\n校验失败：${issues.length} 处问题（检查了 ${count} 个反应）`);
  process.exit(1);
}
console.log(`校验通过：目录 ${parsed.entries.length} 个反应，已实现 ${count} 个，全部通过。`);
console.log(`译文覆盖（条）：${coverage.join('，')}`);
