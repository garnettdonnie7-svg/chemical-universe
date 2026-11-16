import { defineConfig } from 'vite';

// Relative base so dist/ works from any static server path (hash routing, no server rewrites needed).
export default defineConfig({
  base: './',
  build: {
    outDir: 'dist',
    target: 'es2022',
    // the viewer chunk is mostly three.js (~590 kB); it is lazy-loaded, so the home page stays small
    chunkSizeWarningLimit: 700,
  },
});
