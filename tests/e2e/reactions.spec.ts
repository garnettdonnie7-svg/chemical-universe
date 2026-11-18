import { test, expect } from '@playwright/test';
import { join } from 'node:path';
import { SHOTS, dbg, implemented, openReaction, settle, watchErrors } from './util.ts';

for (const r of implemented()) {
  test(`${r.module}/${r.id}: keyframes, full playback, factors`, async ({ page }) => {
    const w = watchErrors(page);
    await openReaction(page, r.module, r.id);
    await expect(page.locator('#err')).toBeHidden();
    const d0 = await dbg(page);
    expect(d0.keyframes).toBeGreaterThan(1);

    // every keyframe of the default path, via the step list
    for (let i = 0; i < d0.keyframes; i++) {
      await page.locator(`.step[data-i="${i}"]`).click();
      await settle(page);
      expect((await dbg(page)).near).toBe(i);
      await page.locator('#stage').screenshot({ path: join(SHOTS, `${r.id}-k${String(i + 1).padStart(2, '0')}.png`) });
    }
    await page.screenshot({ path: join(SHOTS, `${r.id}-page.png`) });

    // play from the start to the end at 4x
    await page.locator('.step[data-i="0"]').click();
    await page.selectOption('#speed', '4');
    await page.locator('#bPlay').click();
    await page.waitForFunction(() => {
      const d = (window as unknown as { __CU__: { t: number; total: number; playing: boolean } }).__CU__;
      return !d.playing && d.t >= d.total - 1e-6;
    }, undefined, { timeout: 120_000 });
    expect((await dbg(page)).near).toBe(d0.keyframes - 1);

    // previous / next buttons
    await page.locator('#bPrev').click();
    expect((await dbg(page)).near).toBe(d0.keyframes - 2);
    await page.locator('#bNext').click();
    expect((await dbg(page)).near).toBe(d0.keyframes - 1);

    // layers off / on
    for (const l of ['orb', 'arrows', 'charges', 'lp', 'labels']) await page.locator(`[data-layer="${l}"]`).uncheck();
    await settle(page);
    for (const l of ['orb', 'arrows', 'charges', 'lp', 'labels']) await page.locator(`[data-layer="${l}"]`).check();

    // every factor option: conclusion re-rendered; variant branches get their own keyframe screenshots
    const groups = page.locator('#factors .fac');
    const ng = await groups.count();
    expect(ng).toBeGreaterThanOrEqual(2);
    expect(ng).toBeLessThanOrEqual(4);
    for (let g = 0; g < ng; g++) {
      const opts = groups.nth(g).locator('.opt');
      const no = await opts.count();
      for (let j = 0; j < no; j++) {
        await opts.nth(j).click();
        await expect(opts.nth(j)).toHaveAttribute('aria-pressed', 'true');
        await expect(page.locator('#concl .head')).toContainText('结论');
        const d = await dbg(page);
        if (d.variant && j > 0) {
          for (let i = 0; i < d.keyframes; i++) {
            await page.locator(`.step[data-i="${i}"]`).click();
            await settle(page);
            await page.locator('#stage').screenshot({ path: join(SHOTS, `${r.id}-${d.variant}-k${String(i + 1).padStart(2, '0')}.png`) });
          }
        }
      }
      await opts.first().click();
    }

    // clicking a profile point seeks the animation to that point
    const pts = page.locator('#prof .pt');
    const np = await pts.count();
    await pts.nth(np - 1).locator('.hit').click({ force: true });
    expect((await dbg(page)).t).toBeGreaterThan(0);
    await pts.first().locator('.hit').click({ force: true });
    expect((await dbg(page)).near).toBe(0);

    w.check();
  });
}

test('PNG export downloads a PNG of the current frame', async ({ page }) => {
  const w = watchErrors(page);
  await openReaction(page, 'substitution', 'sn2');
  await page.locator('.step[data-i="2"]').click();
  const [dl] = await Promise.all([page.waitForEvent('download'), page.locator('#bPng').click()]);
  expect(dl.suggestedFilename()).toBe('sn2-keyframe3.png');
  const path = join(SHOTS, 'export-sn2-keyframe3.png');
  await dl.saveAs(path);
  w.check();
});

test('switching reactions releases GPU resources', async ({ page }) => {
  // two full cycles over every implemented reaction and keyframe: the run time grows with the catalog
  test.setTimeout(600000);
  const w = watchErrors(page);
  const all = implemented();
  await openReaction(page, all[0].module, all[0].id);
  // one full cycle through every reaction (and every keyframe) and back; shared geometries are
  // uploaded once, per-reaction ones must be released, so a second cycle must not grow memory
  const cycle = async () => {
    for (const r of [...all.slice(1), all[0]]) {
      await page.evaluate((h) => (location.hash = h), `#/organic/${r.module}/${r.id}`);
      await page.waitForFunction((rid) => {
        const d = (window as unknown as { __CU__?: { ready: boolean; id: string } }).__CU__;
        return !!d && d.ready && d.id === rid;
      }, r.id);
      const n = (await dbg(page)).keyframes;
      for (let i = 0; i < n; i++) {
        await page.locator(`.step[data-i="${i}"]`).click();
        await settle(page);
      }
    }
    await page.locator('.step[data-i="0"]').click();
    await settle(page);
    await settle(page);
    return (await dbg(page)).memory;
  };
  const first = await cycle();
  const back = await cycle();
  expect(back.geometries).toBeLessThanOrEqual(first.geometries + 2);
  expect(back.textures).toBeLessThanOrEqual(first.textures + 2);
  w.check();
});
