// CI helper: which reaction e2e tests a change needs (the site tests always run). Reads the changed files
// (one per line) on stdin and prints one line:
//   all            shared code changed (engine, pages, registry, styles, i18n code, config, catalogue)
//   none           no reaction is affected
//   <regex>        title filter for the modules whose data or translations changed (" <module>/" at the start of a title)
// Usage: git diff --name-only <base>...HEAD | node scripts/ci-affected.ts
const input = await new Promise<string>((res) => {
  let s = '';
  process.stdin.on('data', (d) => (s += d));
  process.stdin.on('end', () => res(s));
});
const files = input.split('\n').map((f) => f.trim()).filter(Boolean);
const shared = files.some((f) =>
  /^(src\/(engine|pages)\/|src\/(registry|router|search|dom|main|site)\.ts$|src\/styles\.css$|src\/i18n\/(index|rx|rx-paths)\.ts$|index\.html$|vite\.config|playwright\.config|package(-lock)?\.json$|tests\/e2e\/(util|reactions)\.spec\.ts$|tests\/e2e\/util\.ts$|src\/data\/organic\/helpers\.ts$)/.test(f),
);
const modules = new Set<string>();
for (const f of files) {
  const m = f.match(/^src\/data\/[^/]+\/([^/]+)\/[^/]+\.ts$/) ?? f.match(/^src\/i18n\/rx\/[^/]+\/([^/]+)\.ts$/);
  if (m) modules.add(m[1]);
}
if (shared || files.some((f) => /catalog/.test(f))) console.log('all');
else if (modules.size) console.log([...modules].map((m) => ` ${m}/`).join('|'));
else console.log('none');
