import { test, expect } from '@playwright/test';
import { join } from 'node:path';
import { SHOTS, implemented, openReaction, watchErrors } from './util.ts';
import { CATALOG } from '../../src/data/organic/catalog.generated.ts';

const LEVELS = ['L1', 'L2', 'L3', 'L4', 'L5', 'L6', 'L7', 'L8'];

const SUBJECT_IDS = ['organic', 'inorganic', 'physical', 'analytical', 'polymer', 'biochemistry', 'medicinal', 'materials'];

test('home page: title, chemistry-library entry, search, language switch and footer', async ({ page }) => {
  const w = watchErrors(page);
  await page.goto('./');
  await expect(page.locator('.start h1')).toHaveText('CHEMICAL UNIVERSE');
  await expect(page.locator('.start .gsearch input')).toBeVisible();
  await expect(page.locator('.start .lsel select')).toBeVisible();
  await expect(page.locator('.sitefoot a[href="#/about"]')).toBeVisible();
  await page.screenshot({ path: join(SHOTS, 'home.png') });
  await page.locator('a.entry[href="#/library"]').click();
  await expect(page).toHaveURL(/#\/library$/);
  await expect(page.locator('.modiag .mo')).toHaveCount(8);
  w.check();
});

test('chemistry library: N2 MO diagram, 8 subject levels with the same style, all linked', async ({ page }) => {
  const w = watchErrors(page);
  await page.goto('./#/library');
  await expect(page.locator('.modiag .mo')).toHaveCount(8);
  await expect(page.locator('.lnote')).toContainText('不代表学科的重要程度');
  await expect(page.locator('.modiag')).toContainText('定性示意');
  // every level is a link to its subject, with the same element and hit width
  const links = page.locator('.modiag a.mo');
  await expect(links).toHaveCount(8);
  const hrefs = await links.evaluateAll((els) => els.map((e) => e.getAttribute('href')));
  expect([...hrefs].sort()).toEqual(SUBJECT_IDS.map((id) => `#/${id}`).sort());
  const widths = await page.locator('.modiag .mo rect.hit').evaluateAll((els) => els.map((e) => e.getAttribute('width')));
  expect(new Set(widths).size).toBe(1);
  await expect(page.locator('.modiag .mo[data-s="L4"]')).toHaveAttribute('href', '#/organic');
  await expect(page.locator('.modiag .mo[data-s="L4"]')).not.toContainText('建设中');
  await expect(page.locator('.modiag .mo[data-s="L1"]')).toContainText('建设中');
  // no electrons are drawn
  await expect(page.locator('.modiag .electron, .modiag .e-')).toHaveCount(0);
  await page.waitForTimeout(2500);
  await page.screenshot({ path: join(SHOTS, 'library.png') });
  // the level floats gently, so it is never "stable" for Playwright's actionability check
  await page.locator('.modiag .mo[data-s="L4"]').click({ force: true });
  await expect(page).toHaveURL(/#\/organic$/);
  await expect(page.locator('.mod')).toHaveCount(10);
  w.check();
});

test('chemistry library is static with reduced motion; levels are ordered and degenerate pairs level', async ({ browser }) => {
  const ctx = await browser.newContext({ reducedMotion: 'reduce', viewport: { width: 1000, height: 760 }, locale: 'zh-CN' });
  const page = await ctx.newPage();
  const w = watchErrors(page);
  await page.goto('./#/library');
  await expect(page.locator('.modiag .mo')).toHaveCount(8);
  await expect(page.locator('.modiag animate, .modiag animateTransform')).toHaveCount(0);
  const running = await page.evaluate(() => document.getAnimations().filter((a) => a.playState === 'running').length);
  expect(running).toBe(0);
  // nothing moves: the on-screen positions of every level and label stay the same over time
  const boxes = () => page.locator('.modiag .mo line.lvl, .modiag .mo .lz').evaluateAll((els) => els.map((e) => { const r = e.getBoundingClientRect(); return [r.x, r.y, r.width, r.height].map((v) => Math.round(v * 10) / 10).join(','); }));
  await page.waitForTimeout(300);
  const a = await boxes();
  await page.waitForTimeout(1000);
  expect(await boxes()).toEqual(a);
  // level heights from the drawn lines (SVG y grows downwards; L1 = σ2s is the lowest)
  const y: Record<string, number> = {};
  for (const k of LEVELS) y[k] = Number(await page.locator(`.modiag .mo[data-s="${k}"] line.lvl`).getAttribute('y1'));
  expect(y.L1).toBeGreaterThan(y.L2);
  expect(y.L2).toBeGreaterThan(y.L3);
  expect(y.L3).toBe(y.L4); // π2p pair
  expect(y.L4).toBeGreaterThan(y.L5); // π2p below σ2p in N2 (s–p mixing)
  expect(y.L5).toBeGreaterThan(y.L6);
  expect(y.L6).toBe(y.L7); // π*2p pair
  expect(y.L7).toBeGreaterThan(y.L8);
  const syms = await page.locator('.modiag .mo').evaluateAll((els) => els.map((e) => (e as SVGElement).dataset.sym));
  expect(syms).toEqual(['σ2s', 'σ*2s', 'π2p', 'π2p', 'σ2p', 'π*2p', 'π*2p', 'σ*2p']);
  w.check();
  await ctx.close();
});

test('all eight subjects are registered; empty parts show under construction', async ({ page }) => {
  const w = watchErrors(page);
  for (const id of SUBJECT_IDS) {
    await page.goto(`./#/${id}`);
    await expect(page.locator('.part')).toHaveCount(2);
    await expect(page.locator('#part-reactions .parth')).toContainText('反应');
    await expect(page.locator('#part-knowledge .parth')).toContainText('知识');
    await expect(page.locator('#part-knowledge .building')).toContainText('建设中');
    if (id !== 'organic') await expect(page.locator('#part-reactions .building')).toContainText('建设中');
  }
  await page.goto('./#/inorganic');
  await page.screenshot({ path: join(SHOTS, 'overview-empty.png') });
  w.check();
});

test('about page and reserved section routes', async ({ page }) => {
  const w = watchErrors(page);
  await page.goto('./#/about');
  await expect(page.locator('.about h1')).toContainText('CHEMICAL UNIVERSE');
  for (const id of ['purpose', 'license', 'ai', 'privacy', 'report']) await expect(page.locator(`#about-${id}`)).toBeVisible();
  await expect(page.locator('#about-license')).toContainText('MIT');
  await expect(page.locator('#about-license')).toContainText('CC BY 4.0');
  await page.screenshot({ path: join(SHOTS, 'about.png'), fullPage: true });
  for (const r of ['books', 'paths', 'practice', 'synthesis', 'data', 'compute', 'glossary']) {
    await page.goto(`./#/${r}`);
    await expect(page.locator('.notyet')).toContainText('建设中');
  }
  w.check();
});

test('language: follows the browser on first visit, switches from the dropdown, title stays English', async ({ browser }) => {
  const ctx = await browser.newContext({ locale: 'fi-FI', viewport: { width: 1440, height: 900 } });
  const page = await ctx.newPage();
  const w = watchErrors(page);
  await page.goto('./#/library');
  await expect(page.locator('html')).toHaveAttribute('lang', 'fi');
  const sel = page.locator('.lsel select');
  await expect(sel).toHaveValue('fi');
  const organic = page.locator('.modiag .mo[data-s="L4"]');
  await expect(organic).toContainText('Orgaaninen kemia');
  await expect(organic).toContainText('Organic');
  await sel.selectOption('ja');
  await expect(organic).toContainText('有機化学');
  await expect(page.locator('.topbar .brand')).toHaveText('CHEMICAL UNIVERSE');
  await sel.selectOption('en');
  await expect(organic.locator('.lz')).toContainText('Organic');
  await expect(page.locator('.modiag .le')).toHaveCount(0);
  await page.goto('./');
  await expect(page.locator('.start h1')).toHaveText('CHEMICAL UNIVERSE');
  await expect(page.locator('a.entry')).toContainText('Chemistry library');
  // the choice is remembered and applies to the inner pages
  await page.goto('./#/organic');
  await expect(page.locator('.topbar .lsel select')).toHaveValue('en');
  await expect(page.locator('.mod[data-module="substitution"] h3')).toContainText('25 reactions');
  await page.locator('.topbar .lsel select').selectOption('zh');
  await expect(page.locator('.mod[data-module="substitution"] h3')).toContainText('25 个反应');
  await page.screenshot({ path: join(SHOTS, 'lang-zh-overview.png') });
  w.check();
  await ctx.close();
  // an unsupported browser language falls back to English
  const ctx2 = await browser.newContext({ locale: 'de-DE' });
  const p2 = await ctx2.newPage();
  await p2.goto('./');
  await expect(p2.locator('.lsel select')).toHaveValue('en');
  await ctx2.close();
});

test('overview lists every module and links every reaction', async ({ page }) => {
  const w = watchErrors(page);
  await page.goto('./#/organic');
  await expect(page.locator('.mod')).toHaveCount(10);
  await expect(page.locator('.mod[data-module="substitution"] h3')).toContainText('25 个反应');
  await expect(page.locator('.mod[data-module="pericyclic"] h3')).toContainText('14 个反应');
  // no completion labels or progress bars
  await expect(page.locator('body')).not.toContainText('已完成');
  await expect(page.locator('.bar, .totals')).toHaveCount(0);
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

test('reaction page side panels collapse and resize; the stage adapts', async ({ page }) => {
  const w = watchErrors(page);
  await openReaction(page, 'organometallic', 'suzuki');
  const width = (sel: string) => page.locator(sel).evaluate((el) => el.getBoundingClientRect().width);
  const stage0 = await width('#stage');
  await page.locator('#foldL').click();
  await page.locator('#foldR').click();
  await expect(page.locator('#left')).toHaveClass(/collapsed/);
  await expect(page.locator('#right')).toHaveClass(/collapsed/);
  expect(await width('#left')).toBeLessThan(50);
  expect(await width('#right')).toBeLessThan(50);
  expect(await width('#stage')).toBeGreaterThan(stage0 + 500);
  await page.screenshot({ path: join(SHOTS, 'layout-collapsed.png') });
  await page.locator('#foldL').click();
  await page.locator('#foldR').click();
  // drag both gutters: the side panels widen, the stage gives way
  for (const [gut, dx] of [['#gutL', 120], ['#gutR', -120]] as const) {
    const b = (await page.locator(gut).boundingBox())!;
    await page.mouse.move(b.x + b.width / 2, b.y + b.height / 2);
    await page.mouse.down();
    await page.mouse.move(b.x + b.width / 2 + dx, b.y + b.height / 2, { steps: 5 });
    await page.mouse.up();
  }
  expect(Math.round(await width('#left'))).toBe(252 + 120);
  expect(Math.round(await width('#right'))).toBe(372 + 120);
  expect(Math.round(await width('#stage'))).toBe(Math.round(stage0) - 240);
  // the layout is remembered, and double-clicking a gutter restores the default
  await page.reload();
  await page.waitForFunction(() => (window as unknown as { __CU__?: { ready: boolean } }).__CU__?.ready === true);
  expect(Math.round(await width('#left'))).toBe(372);
  await page.locator('#gutL').dblclick();
  await page.locator('#gutR').dblclick();
  expect(Math.round(await width('#left'))).toBe(252);
  expect(Math.round(await width('#right'))).toBe(372);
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

test('translated reaction texts: substitution module in English has no Chinese left', async ({ browser }) => {
  const ctx = await browser.newContext({ locale: 'en-US', viewport: { width: 1440, height: 900 } });
  const page = await ctx.newPage();
  const w = watchErrors(page);
  for (const id of ['sn2', 'sn1', 'benzyne']) {
    await openReaction(page, 'substitution', id);
    await expect(page.locator('#ovTrans')).toHaveText(/Translated from the Chinese original/);
    const text = await page.locator('#right').innerText();
    expect(text).not.toMatch(/[一-鿿]/);
  }
  await page.screenshot({ path: join(SHOTS, 'lang-en-sn1.png') });
  w.check();
  await ctx.close();
});

test('review status, error reports, errata and keyboard access to the 3D view', async ({ page }) => {
  const w = watchErrors(page);
  // overview: every item has a review status and the list can be filtered by it
  await page.goto('./#/organic');
  await expect(page.locator('li[data-review]')).toHaveCount(CATALOG.length);
  await page.locator('#rfilter').selectOption('questioned');
  await expect(page.locator('#rnone')).toBeVisible();
  await page.locator('#rfilter').selectOption('all');
  await expect(page.locator('.mod:not([hidden])')).toHaveCount(10);
  // item page: review badge, report link with the page location, about link; no AI notice in the footer
  await openReaction(page, 'substitution', 'sn2');
  await expect(page.locator('#ovTitle .rev')).toHaveText('未审核');
  const report = page.locator('#bReport');
  await report.focus();
  const href = await report.getAttribute('href');
  expect(href).toContain('github.com/garnettdonnie7-svg/chemical-universe/issues/new?template=chemistry-error.yml');
  expect(decodeURIComponent(href!)).toContain('#/organic/substitution/sn2');
  await expect(page.locator('#ctrl a[href="#/about"]')).toBeVisible();
  await expect(page.locator('body')).not.toContainText('辅助生成，可能有错误');
  // the 3D view is focusable, labelled, and its arrow keys rotate the view instead of changing the keyframe
  const canvas = page.locator('#gl canvas');
  await expect(canvas).toHaveAttribute('tabindex', '0');
  await expect(canvas).toHaveAttribute('aria-label', /方向键旋转/);
  await page.locator('#bPlay').click();
  const near = await page.locator('#tlab').textContent();
  await canvas.focus();
  await page.keyboard.press('ArrowRight');
  await page.keyboard.press('+');
  await page.keyboard.press('0');
  await expect(page.locator('#tlab')).toHaveText(near!);
  // errata page, reachable from the about page
  await page.goto('./#/about');
  await expect(page.locator('#about-report a[href="#/errata"]')).toBeVisible();
  await expect(page.locator('#about-report a[href$="/issues/new/choose"]')).toBeVisible();
  await page.locator('#about-report a[href="#/errata"]').click();
  await expect(page.locator('.wrap h1')).toHaveText('勘误记录');
  await expect(page.locator('.wrap')).toContainText('暂无勘误');
  w.check();
});
