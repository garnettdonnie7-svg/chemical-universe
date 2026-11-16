// npm run validate: structural checks on the catalog and every reaction data file.
import { readFileSync, readdirSync, statSync } from 'node:fs';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { join } from 'node:path';
import { parseCatalog, renderGenerated } from './catalog-parse.ts';
import { validateReaction } from '../src/engine/validate.ts';
import type { Reaction } from '../src/engine/types.ts';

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
      count++;
    } catch (e) {
      issues.push(`${mod}/${id}: 载入失败：${(e as Error).message}`);
    }
  }
}

if (issues.length) {
  console.error(issues.join('\n'));
  console.error(`\n校验失败：${issues.length} 处问题（检查了 ${count} 个反应）`);
  process.exit(1);
}
console.log(`校验通过：目录 ${parsed.entries.length} 个反应，已实现 ${count} 个，全部通过。`);
