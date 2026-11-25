import { test, expect, type Page } from '@playwright/test';
import { pathToFileURL } from 'node:url';
import { join } from 'node:path';
import { dbg, implemented, settle, watchErrors } from '../e2e/util.ts';

// The single-file build (release/chemical-universe.html) opened directly from disk (file://, no server).
const FILE = pathToFileURL(join(process.cwd(), 'release', 'chemical-universe.html')).href;

async function open(page: Page, hash: string) {
  await page.goto(FILE + hash);
}

test('home, overview, search and PNG export work from file://', async ({ page }) => {
  const w = watchErrors(page);
  await open(page, '#/');
  await expect(page.locator('body')).toContainText('CHEMICAL UNIVERSE');
  await open(page, '#/library');
  await expect(page.locator('.modiag .mo')).toHaveCount(8);
  await open(page, '#/organic');
  await expect(page.locator('.mod')).toHaveCount(10);
  await open(page, '#/organic/organometallic/suzuki');
  await page.waitForFunction(() => (window as unknown as { __CU__?: { ready: boolean } }).__CU__?.ready === true);
  const [dl] = await Promise.all([page.waitForEvent('download'), page.locator('#bPng').click()]);
  expect(dl.suggestedFilename()).toMatch(/\.png$/);
  w.check();
});

for (const r of implemented()) {
  test(`${r.module}/${r.id} from file://`, async ({ page }) => {
    const w = watchErrors(page);
    await open(page, `#/organic/${r.module}/${r.id}`);
    await page.waitForFunction((rid) => {
      const d = (window as unknown as { __CU__?: { ready: boolean; id: string } }).__CU__;
      return !!d && d.ready && d.id === rid;
    }, r.id);
    await expect(page.locator('#err')).toBeHidden();
    const n = (await dbg(page)).keyframes;
    for (let i = 0; i < n; i++) {
      await page.locator(`.step[data-i="${i}"]`).click();
      await settle(page);
      expect((await dbg(page)).near).toBe(i);
    }
    w.check();
  });
}
