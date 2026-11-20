// Reaction text in other languages. The reaction data files keep the Chinese source; translations live in
// src/i18n/rx/<lang>/<module>.ts as { <reaction id>: { <path>: <text> } }, where <path> addresses a string in
// the reaction object ("keyframes/3/text", "factors/0/options/1/label", "variants/add/keyframes/2/title", ...).
// Only strings that contain Chinese characters are translated; anything without a translation stays Chinese.
import type { Reaction } from '../engine/types.ts';
import { lang } from './index.ts';

import { CJK, walkStrings, type RxDict } from './rx-paths.ts';

const LOADERS = import.meta.glob('./rx/*/*.ts') as Record<string, () => Promise<{ default: RxDict }>>;

/** a copy of the reaction with its text in the current language; missing = strings left in Chinese */
export async function localizeReaction(rx: Reaction, module: string): Promise<{ rx: Reaction; missing: number; total: number }> {
  const l = lang();
  if (l === 'zh') return { rx, missing: 0, total: 0 };
  const load = LOADERS[`./rx/${l}/${module}.ts`];
  let dict: Record<string, string> = {};
  if (load) {
    try {
      dict = (await load()).default[rx.id] ?? {};
    } catch {
      dict = {};
    }
  }
  const out = structuredClone(rx);
  let missing = 0;
  let total = 0;
  walkStrings(out, (h, k, s, p) => {
    if (!CJK.test(s)) return;
    total++;
    const tr = dict[p];
    if (tr) (h as Record<string | number, unknown>)[k] = tr;
    else missing++;
  });
  return { rx: out, missing, total };
}
