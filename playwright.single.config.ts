import { defineConfig, devices } from '@playwright/test';

// Tests the single self-contained HTML (release/chemical-universe.html) opened from file://.
// Run `npm run build:single` first (the npm script does both).
export default defineConfig({
  testDir: './tests/e2e-single',
  timeout: 120_000,
  fullyParallel: false,
  workers: 1,
  reporter: [['list']],
  use: { acceptDownloads: true },
  projects: [
    {
      name: 'chromium',
      use: {
        ...devices['Desktop Chrome'],
        viewport: { width: 1440, height: 900 },
        launchOptions: { args: ['--use-angle=swiftshader', '--enable-unsafe-swiftshader', '--ignore-gpu-blocklist'] },
      },
    },
  ],
});
