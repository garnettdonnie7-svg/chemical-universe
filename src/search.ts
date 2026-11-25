// Site-wide search over every registered subject's catalog (Chinese name, English name,
// named reactions, id, code, substrate).
import { SUBJECTS, isImplemented, reactionHref, type Subject } from './registry.ts';
import type { CatalogEntry } from './data/organic/catalog-types.ts';
import { esc } from './dom.ts';
import { allReactionNames, moduleName, reactionName, subjectNames, t } from './i18n/index.ts';

/** lower-case and drop spaces / hyphens / dashes / primes so "diels alder" matches "Diels–Alder" */
export const norm = (s: string) => s.toLowerCase().replace(/[\s\-–—_·'′’()（）]/g, '');

export interface Hit { s: Subject; e: CatalogEntry; score: number }

export function searchAll(q: string, limit = 30): Hit[] {
  const n = norm(q);
  if (!n) return [];
  const hits: Hit[] = [];
  for (const s of SUBJECTS) {
    const mod = Object.fromEntries(s.reactions.modules.map((m) => [m.id, m.zh + ' ' + moduleName(m)]));
    for (const e of s.reactions.catalog) {
      // names in every language are searchable, whatever the interface language
      const names = allReactionNames(e).map(norm);
      let score = 0;
      if (norm(e.id) === n || norm(e.code) === n) score = 100;
      else if (names.some((x) => x.startsWith(n))) score = 80;
      else if (names.some((x) => x.includes(n))) score = 60;
      else if (norm(e.id).includes(n)) score = 50;
      else if (norm(e.substrate).includes(n)) score = 30;
      else if (norm(mod[e.module] ?? '').includes(n)) score = 10;
      if (score) hits.push({ s, e, score: score + (isImplemented(s, e) ? 5 : 0) });
    }
  }
  return hits.sort((a, b) => b.score - a.score).slice(0, limit);
}

/** header search box with a dropdown of results; returns its root element */
export function searchBox(placeholder = t('searchPh')): HTMLElement {
  const root = document.createElement('div');
  root.className = 'gsearch';
  root.setAttribute('role', 'search');
  root.innerHTML = `<input type="search" placeholder="${esc(placeholder)}" aria-label="${t('searchAria')}" autocomplete="off"><div class="res" role="listbox" hidden></div>`;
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
      res.innerHTML = `<div class="empty">${t('noHits')}</div>`;
      return;
    }
    res.innerHTML = hits
      .map(({ s, e }) => {
        const mm = s.reactions.modules.find((m) => m.id === e.module);
        // location: library · subject · part · module
        const mz = [t('library'), subjectNames(s.id, s)[0], t('partShortReactions'), mm ? moduleName(mm) : e.module].join(' · ');
        const ok = isImplemented(s, e);
        return `<a class="hit" role="option" href="${reactionHref(s, e)}"><span class="code">${esc(e.code)}</span><span class="nm">${esc(reactionName(e))}</span><span class="md">${esc(mz)}</span>${ok ? '' : `<span class="badge">${t('pending')}</span>`}</a>`;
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
