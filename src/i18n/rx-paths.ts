// Pure helpers for reaction-text translation (no DOM access), shared by the site and scripts/validate.ts.
import type { Reaction } from '../engine/types.ts';

export type RxDict = Record<string, Record<string, string>>;
export const CJK = /[㐀-鿿]/;

type Holder = Record<string, unknown> | unknown[];
/** visit every string in a value, with its holder, key and "/"-joined path */
export function walkStrings(v: unknown, fn: (holder: Holder, key: string | number, s: string, path: string) => void, path = ''): void {
  if (Array.isArray(v)) {
    v.forEach((x, i) => {
      const p = path ? `${path}/${i}` : String(i);
      if (typeof x === 'string') fn(v, i, x, p);
      else walkStrings(x, fn, p);
    });
  } else if (v && typeof v === 'object') {
    for (const k of Object.keys(v)) {
      const x = (v as Record<string, unknown>)[k];
      const p = path ? `${path}/${k}` : k;
      if (typeof x === 'string') fn(v as Record<string, unknown>, k, x, p);
      else walkStrings(x, fn, p);
    }
  }
}

/** the Chinese strings of a reaction that need translating, keyed by path */
export function sourceStrings(rx: Reaction): Record<string, string> {
  const out: Record<string, string> = {};
  walkStrings(rx, (_h, _k, s, p) => {
    if (CJK.test(s)) out[p] = s;
  });
  return out;
}

/** the "待核实" / "存在争议" markers in each language; must match the tbd / disputed entries in index.ts */
export const MARKERS = {
  en: { tbd: 'to be verified', disputed: 'disputed' },
  ja: { tbd: '要確認', disputed: '議論あり' },
  fi: { tbd: 'tarkistettava', disputed: 'kiistanalainen' },
} as const;
export type TLang = keyof typeof MARKERS;
