// About (#/about): purpose, licences, AI-generated content, privacy, error reports and contributing.
import { esc } from '../dom.ts';
import { t, type UiKey } from '../i18n/index.ts';
import { footer, topbar } from './chrome.ts';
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
  wrap.innerHTML = `<h1>${esc(t('aboutTitle'))}</h1>` + SECTIONS.map(([h, p, id]) => `<section id="about-${id}"><h2>${esc(t(h))}</h2><p>${esc(t(p))}</p></section>`).join('');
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
