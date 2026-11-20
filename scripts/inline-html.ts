// Inline the single-bundle build (dist-single/) into one self-contained HTML file.
// Module scripts loaded from file:// are blocked by browsers; inline module scripts are not,
// so the resulting file opens with a double-click and needs no server or network.
import { readFileSync, writeFileSync, readdirSync, mkdirSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';

const root = fileURLToPath(new URL('..', import.meta.url));
const dir = join(root, 'dist-single');
let html = readFileSync(join(dir, 'index.html'), 'utf8');
const read = (href: string) => readFileSync(join(dir, href.replace(/^\.\//, '')), 'utf8');

const scripts = [...html.matchAll(/<script\b[^>]*\bsrc="([^"]+)"[^>]*><\/script>/g)];
const styles = [...html.matchAll(/<link\b[^>]*\brel="stylesheet"[^>]*\bhref="([^"]+)"[^>]*>/g)];
for (const [tag, href] of styles) html = html.replace(tag, () => `<style>\n${read(href)}\n</style>`);
for (const [tag, src] of scripts) {
  // "</script" inside the bundle would end the inline element early
  const code = read(src).replace(/<\/script/gi, '<\\/script');
  html = html.replace(tag, () => `<script type="module">\n${code}\n</script>`);
}
// modulepreload hints point at files that no longer exist
html = html.replace(/<link\b[^>]*\brel="modulepreload"[^>]*>\s*/g, '');

const left = [...html.matchAll(/(?:src|href)="\.?\/?assets\/[^"]+"/g)].map((m) => m[0]);
if (left.length) throw new Error('未内联的资源：' + left.join(', '));
const extra = readdirSync(join(dir, 'assets')).filter((f) => !/\.(js|css)$/.test(f));
if (extra.length) throw new Error('assets 中有未处理的文件：' + extra.join(', '));

mkdirSync(join(root, 'release'), { recursive: true });
const out = join(root, 'release', 'chemical-universe.html');
writeFileSync(out, html);
console.log(`已生成 ${out}（${(Buffer.byteLength(html) / 1024 / 1024).toFixed(2)} MB）`);
