import { expect, type Page } from '@playwright/test';
import { readdirSync, statSync, mkdirSync } from 'node:fs';
import { join } from 'node:path';

export const SHOTS = join(process.cwd(), 'tests', 'screenshots');
mkdirSync(SHOTS, { recursive: true });

/** every implemented reaction: src/data/organic/<module>/<id>.ts */
export function implemented(): { module: string; id: string }[] {
  const base = join(process.cwd(), 'src', 'data', 'organic');
  const out: { module: string; id: string }[] = [];
  for (const m of readdirSync(base)) {
    const dir = join(base, m);
    if (!statSync(dir).isDirectory()) continue;
    for (const f of readdirSync(dir)) if (f.endsWith('.ts')) out.push({ module: m, id: f.slice(0, -3) });
  }
  return out;
}

/** collect console errors and uncaught exceptions; call check() at the end of a test */
export function watchErrors(page: Page) {
  const errors: string[] = [];
  page.on('console', (m) => {
    if (m.type() === 'error') errors.push('console: ' + m.text());
  });
  page.on('pageerror', (e) => errors.push('pageerror: ' + e.message));
  return {
    errors,
    check() {
      expect(errors, errors.join('\n')).toEqual([]);
    },
  };
}

export interface Dbg {
  id: string;
  ready: boolean;
  keyframes: number;
  near: number;
  t: number;
  total: number;
  playing: boolean;
  variant: string;
  memory: { geometries: number; textures: number };
}

export const dbg = (page: Page) => page.evaluate(() => (window as unknown as { __CU__: Dbg }).__CU__);

export async function openReaction(page: Page, module: string, id: string) {
  await page.goto(`./#/organic/${module}/${id}`);
  await page.waitForFunction((rid) => {
    const d = (window as unknown as { __CU__?: Dbg }).__CU__;
    return !!d && d.ready && d.id === rid;
  }, id);
}

/** wait until the viewer has rendered the current state */
export const settle = (page: Page) => page.evaluate(() => new Promise((r) => requestAnimationFrame(() => requestAnimationFrame(r))));
