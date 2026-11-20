// node scripts/i18n-extract.ts <module> <lang> [reaction ...]
// Prints, as JSON, the Chinese strings of each reaction in <module> that have no <lang> translation yet,
// keyed by reaction id and path; the translations go into src/i18n/rx/<lang>/<module>.ts.
import { existsSync, readdirSync } from 'node:fs';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { join } from 'node:path';
import { sourceStrings, type RxDict } from '../src/i18n/rx-paths.ts';
import type { Reaction } from '../src/engine/types.ts';

const [mod, lang, ...only] = process.argv.slice(2);
if (!mod || !lang) {
  console.error('usage: node scripts/i18n-extract.ts <module> <lang> [reaction ...]');
  process.exit(1);
}
const root = fileURLToPath(new URL('..', import.meta.url));
const dictFile = join(root, 'src/i18n/rx', lang, `${mod}.ts`);
const have: RxDict = existsSync(dictFile) ? (await import(pathToFileURL(dictFile).href)).default : {};
const out: Record<string, Record<string, string>> = {};
const dir = join(root, 'src/data/organic', mod);
for (const f of readdirSync(dir).filter((x) => x.endsWith('.ts'))) {
  const id = f.replace(/\.ts$/, '');
  if (only.length && !only.includes(id)) continue;
  const rx = (await import(pathToFileURL(join(dir, f)).href)).default as Reaction;
  const todo = Object.entries(sourceStrings(rx)).filter(([p]) => !have[id]?.[p]);
  if (todo.length) out[id] = Object.fromEntries(todo);
}
console.log(JSON.stringify(out, null, 1));
