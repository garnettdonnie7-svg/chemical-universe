// About (#/about): purpose, licences, AI-generated content, privacy, error reports and contributing.
import { esc } from '../dom.ts';
import { t, type UiKey } from '../i18n/index.ts';
import { footer, topbar } from './chrome.ts';
import { REPO } from '../site.ts';
import errataMd from '../../docs/ERRATA.md?raw';
import type { Page } from '../router.ts';

const SECTIONS: [UiKey, UiKey, string][] = [
  ['aboutPurposeH', 'aboutPurpose', 'purpose'],
  ['aboutLicenseH', 'aboutLicense', 'license'],
  ['aboutAiH', 'aboutAi', 'ai'],
  ['aboutPrivacyH', 'aboutPrivacy', 'privacy'],
  ['aboutReportH', 'aboutReport', 'report'],
];

export function aboutPage(root: HTMLElement): Page {
  const bar = topbar(undefined, { href: '#/about', label: t('about') });
  const page = document.createElement('div');
  page.className = 'page';
  page.appendChild(bar.el);
  const wrap = document.createElement('div');
  wrap.className = 'wrap about';
  const links: Record<string, string> = {
    license: `<p class="links"><a href="${REPO}/blob/main/LICENSE" target="_blank" rel="noopener">LICENSE (MIT)</a> · <a href="${REPO}/blob/main/LICENSE-CONTENT" target="_blank" rel="noopener">LICENSE-CONTENT (CC BY 4.0)</a> · <a href="${REPO}/blob/main/THIRD_PARTY_LICENSES.md" target="_blank" rel="noopener">THIRD_PARTY_LICENSES</a></p>`,
    report: `<p class="links"><a href="${REPO}/issues/new/choose" target="_blank" rel="noopener">${esc(t('issuesLink'))}</a> · <a href="${REPO}/blob/main/CONTRIBUTING.md" target="_blank" rel="noopener">${esc(t('contributingLink'))}</a> · <a href="${REPO}" target="_blank" rel="noopener">${esc(t('repoLink'))}</a> · <a href="#/errata">${esc(t('errata'))}</a></p>`,
  };
  wrap.innerHTML = `<h1>${esc(t('aboutTitle'))}</h1>` + SECTIONS.map(([h, p, id]) => `<section id="about-${id}"><h2>${esc(t(h))}</h2><p>${esc(t(p))}</p>${links[id] ?? ''}</section>`).join('');
  page.appendChild(wrap);
  page.appendChild(footer());
  root.appendChild(page);
  document.title = `${t('about')} · CHEMICAL UNIVERSE`;
  return {
    kind: 'about',
    destroy() {
      bar.destroy();
      page.remove();
    },
  };
}

/** placeholder for a reserved site section that is not built yet (books, paths, practice, ...) */
export function buildingPage(root: HTMLElement): Page {
  const bar = topbar(undefined, { href: '#/', label: t('building') });
  const page = document.createElement('div');
  page.className = 'page';
  page.appendChild(bar.el);
  const wrap = document.createElement('div');
  wrap.className = 'wrap';
  wrap.innerHTML = `<div class="notyet"><h2>${esc(t('building'))}</h2><p>${esc(t('sectionBuilding'))}</p><p><a href="#/">${esc(t('backHome'))}</a></p></div>`;
  page.appendChild(wrap);
  page.appendChild(footer());
  root.appendChild(page);
  return {
    kind: 'building',
    destroy() {
      bar.destroy();
      page.remove();
    },
  };
}

/** rows of the table in docs/ERRATA.md (date, item, original error, correction); newest first */
export function errataRows(md: string): string[][] {
  return md
    .split('\n')
    .filter((l) => l.trim().startsWith('|'))
    .map((l) => l.trim().replace(/^\||\|$/g, '').split('|').map((c) => c.trim()))
    .filter((cells, i) => i > 1 && cells.length >= 4 && cells.some(Boolean));
}

/** errata (#/errata): corrected errors, read from docs/ERRATA.md at build time */
export function errataPage(root: HTMLElement): Page {
  const bar = topbar(undefined, { href: '#/errata', label: t('errata') });
  const page = document.createElement('div');
  page.className = 'page';
  page.appendChild(bar.el);
  const wrap = document.createElement('div');
  wrap.className = 'wrap about';
  const rows = errataRows(errataMd);
  const table = rows.length
    ? `<table class="errata"><thead><tr><th>${esc(t('errataDate'))}</th><th>${esc(t('errataItem'))}</th><th>${esc(t('errataWrong'))}</th><th>${esc(t('errataFix'))}</th></tr></thead><tbody>${rows
        .map((r) => `<tr>${r.slice(0, 4).map((c) => `<td>${esc(c)}</td>`).join('')}</tr>`)
        .join('')}</tbody></table>`
    : `<p class="building">${esc(t('errataEmpty'))}</p>`;
  wrap.innerHTML = `<h1>${esc(t('errata'))}</h1><p class="lead">${esc(t('errataLead'))}</p>${table}`;
  page.appendChild(wrap);
  page.appendChild(footer());
  root.appendChild(page);
  document.title = `${t('errata')} · CHEMICAL UNIVERSE`;
  return {
    kind: 'errata',
    destroy() {
      bar.destroy();
      page.remove();
    },
  };
}
