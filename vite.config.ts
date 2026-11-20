import { defineConfig } from 'vite';

// Relative base so dist/ works from any static server path (hash routing, no server rewrites needed).
// `--mode single` builds one JS bundle (no lazy chunks) into dist-single/; scripts/inline-html.ts then
// inlines it into a single self-contained HTML file that also opens from file:// (double-click).
export default defineConfig(({ mode }) => {
  const single = mode === 'single';
  return {
    base: './',
    build: {
      outDir: single ? 'dist-single' : 'dist',
      target: 'es2022',
      // the viewer chunk is mostly three.js (~590 kB); it is lazy-loaded, so the home page stays small
      chunkSizeWarningLimit: single ? 4000 : 700,
      cssCodeSplit: !single,
      assetsInlineLimit: single ? 100_000_000 : 4096,
      rollupOptions: single ? { output: { inlineDynamicImports: true } } : undefined,
    },
  };
});
