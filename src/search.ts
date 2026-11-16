// Site-wide search over every registered subject's catalog (Chinese name, English name,
// named reactions, id, code, substrate).
import { SUBJECTS, isImplemented, reactionHref, type Subject } from './registry.ts';
import type { CatalogEntry } from './data/organic/catalog-types.ts';
import { esc } from './dom.ts';

/** lower-case and drop spaces / hyphens / dashes / primes so "diels alder" matches "Diels–Alder" */
export const norm = (s: string) => s.toLowerCase().replace(/[\s\-–—_·'′’()（）]/g, '');

export interface Hit { s: Subject; e: CatalogEntry; score: number }

export function searchAll(q: string, limit = 30): Hit[] {
  const n = norm(q);
  if (!n) return [];
  const hits: Hit[] = [];
  for (const s of SUBJECTS) {
    const mod = Object.fromEntries(s.modules.map((m) => [m.id, m.zh]));
    for (const e of s.catalog) {
      const name = norm(e.name);
      let score = 0;
      if (norm(e.id) === n || norm(e.code) === n) score = 100;
      else if (name.startsWith(n)) score = 80;
      else if (name.includes(n)) score = 60;
      else if (norm(e.id).includes(n)) score = 50;
      else if (norm(e.substrate).includes(n)) score = 30;
      else if (norm(mod[e.module] ?? '').includes(n)) score = 10;
      if (score) hits.push({ s, e, score: score + (isImplemented(s, e) ? 5 : 0) });
    }
  }
  return hits.sort((a, b) => b.score - a.score).slice(0, limit);
}

/** header search box with a dropdown of results; returns its root element */
export function searchBox(placeholder = '搜索反应：中文 / English / 人名反应'): HTMLElement {
  const root = document.createElement('div');
  root.className = 'gsearch';
  root.setAttribute('role', 'search');
  root.innerHTML = `<input type="search" placeholder="${esc(placeholder)}" aria-label="全站搜索" autocomplete="off"><div class="res" role="listbox" hidden></div>`;
  const input = root.querySelector('input')!;
  const res = root.querySelector<HTMLDivElement>('.res')!;
  let sel = -1;
  const render = () => {
    const hits = searchAll(input.value);
    sel = -1;
    if (!input.value.trim()) {
      res.hidden = true;
      return;
    }
    res.hidden = false;
    if (!hits.length) {
      res.innerHTML = `<div class="empty">没有匹配的反应</div>`;
      return;
    }
    res.innerHTML = hits
      .map(({ s, e }) => {
        const mz = s.modules.find((m) => m.id === e.module)?.zh ?? e.module;
        const ok = isImplemented(s, e);
        return `<a class="hit" role="option" href="${reactionHref(s, e)}"><span class="code">${esc(e.code)}</span><span class="nm">${esc(e.name)}</span><span class="md">${esc(mz)}</span>${ok ? '' : '<span class="badge">待添加</span>'}</a>`;
      })
      .join('');
  };
  const items = () => [...res.querySelectorAll<HTMLAnchorElement>('.hit')];
  const mark = () => items().forEach((a, i) => a.setAttribute('aria-selected', String(i === sel)));
  input.addEventListener('input', render);
  input.addEventListener('focus', render);
  input.addEventListener('keydown', (e) => {
    const L = items();
    if (e.key === 'ArrowDown' && L.length) {
      e.preventDefault();
      sel = (sel + 1) % L.length;
      mark();
    } else if (e.key === 'ArrowUp' && L.length) {
      e.preventDefault();
      sel = (sel - 1 + L.length) % L.length;
      mark();
    } else if (e.key === 'Enter') {
      const a = L[sel >= 0 ? sel : 0];
      if (a) {
        location.hash = a.getAttribute('href')!;
        input.blur();
        res.hidden = true;
      }
    } else if (e.key === 'Escape') {
      res.hidden = true;
      input.blur();
    }
  });
  res.addEventListener('click', () => {
    res.hidden = true;
    input.value = '';
  });
  document.addEventListener('pointerdown', (e) => {
    if (!root.contains(e.target as Node)) res.hidden = true;
  });
  return root;
}
