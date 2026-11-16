// Regenerates src/data/organic/catalog.generated.ts from docs/catalog.md.
import { readFileSync, writeFileSync } from 'node:fs';
import { parseCatalog, renderGenerated } from './catalog-parse.ts';

const md = readFileSync(new URL('../docs/catalog.md', import.meta.url), 'utf8');
const parsed = parseCatalog(md);
if (parsed.problems.length) {
  console.error(parsed.problems.join('\n'));
  process.exit(1);
}
writeFileSync(new URL('../src/data/organic/catalog.generated.ts', import.meta.url), renderGenerated(parsed));
console.log(`catalog: ${parsed.modules.length} modules, ${parsed.entries.length} reactions`);
