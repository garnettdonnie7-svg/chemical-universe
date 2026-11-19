import { test, expect } from '@playwright/test';
import { join } from 'node:path';
import { SHOTS, implemented, watchErrors } from './util.ts';
import { CATALOG } from '../../src/data/organic/catalog.generated.ts';

test('home page shows the organic planet and links to the overview', async ({ page }) => {
  const w = watchErrors(page);
  await page.goto('./');
  await expect(page.locator('.home h1')).toHaveText('CHEMICAL UNIVERSE');
  const planets = page.locator('.planet');
  await expect(planets).toHaveCount(1);
  await expect(planets.first()).toContainText('有机化学');
  await page.screenshot({ path: join(SHOTS, 'home.png') });
  await planets.first().click();
  await expect(page).toHaveURL(/#\/organic$/);
  await expect(page.locator('.mod')).toHaveCount(10);
  w.check();
});

test('home page is static with reduced motion', async ({ browser }) => {
  const ctx = await browser.newContext({ reducedMotion: 'reduce', viewport: { width: 1000, height: 700 } });
  const page = await ctx.newPage();
  const w = watchErrors(page);
  await page.goto('./');
  const a = await page.locator('canvas.stars').screenshot();
  await page.waitForTimeout(600);
  const b = await page.locator('canvas.stars').screenshot();
  expect(a.equals(b)).toBe(true);
  w.check();
  await ctx.close();
});

test('overview lists every module with progress and links', async ({ page }) => {
  const w = watchErrors(page);
  await page.goto('./#/organic');
  const n = implemented().length;
  await expect(page.locator('.totals')).toContainText(`已完成 ${n} / 149`);
  const count = (m: string) => implemented().filter((r) => r.module === m).length;
  await expect(page.locator('.mod[data-module="substitution"] h2')).toContainText(`已完成 ${count('substitution')} / 25`);
  await expect(page.locator('.mod[data-module="pericyclic"] h2')).toContainText(`已完成 ${count('pericyclic')} / 14`);
  for (const r of implemented()) {
    await expect(page.locator(`a[href="#/organic/${r.module}/${r.id}"]`).first()).toBeVisible();
  }
  await page.screenshot({ path: join(SHOTS, 'overview.png'), fullPage: true });
  w.check();
});

test('global search finds reactions by Chinese, English and named-reaction names', async ({ page }) => {
  const w = watchErrors(page);
  await page.goto('./#/organic');
  const box = page.locator('.topbar .gsearch input');
  await box.fill('双分子亲核');
  await expect(page.locator('.gsearch .hit').first()).toContainText('SN2');
  await box.fill('diels alder');
  await expect(page.locator('.gsearch .hit').first()).toContainText('Diels');
  await box.fill('Nitration');
  await expect(page.locator('.gsearch .hit').first()).toContainText('硝化');
  await box.fill('suzuki');
  await expect(page.locator('.gsearch .hit').first()).toContainText('Suzuki');
  await page.screenshot({ path: join(SHOTS, 'search.png') });
  await box.press('Enter');
  await expect(page).toHaveURL(/#\/organic\/organometallic\/suzuki$/);
  await page.waitForFunction(() => (window as unknown as { __CU__?: { ready: boolean } }).__CU__?.ready === true);
  w.check();
});

test('unknown routes and unimplemented reactions are handled', async ({ page }) => {
  const w = watchErrors(page);
  const done = new Set(implemented().map((r) => `${r.module}/${r.id}`));
  // once the whole catalog is implemented there is no "not yet implemented" page left to visit
  const todo = CATALOG.find((e) => !done.has(`${e.module}/${e.id}`));
  if (todo) {
    await page.goto(`./#/organic/${todo.module}/${todo.id}`);
    await expect(page.locator('#errmsg')).toContainText('尚未实现');
  }
  await page.goto('./#/nothing/here');
  await expect(page.locator('.notyet')).toContainText('页面不存在');
  w.check();
});
