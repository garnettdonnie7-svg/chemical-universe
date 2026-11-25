// Shared page chrome: the top bar of inner pages (brand, breadcrumbs, global search, language) and the
// site footer (about page, AI-content notice).
import type { Subject } from '../registry.ts';
import { searchBox } from '../search.ts';
import { esc } from '../dom.ts';
import { langSwitch, moduleName, subjectNames, t } from '../i18n/index.ts';

/** top bar; breadcrumbs start at the chemistry library (or the given section), then the subject */
export function topbar(s?: Subject, section?: { href: string; label: string }) {
  const el = document.createElement('header');
  el.className = 'topbar';
  const first = section ?? { href: '#/library', label: t('library') };
  const crumbs = s
    ? `<a href="${first.href}">${esc(first.label)}</a> <span>/</span> <a href="#/${s.id}">${esc(subjectNames(s.id, s)[0])}</a>`
    : `<span class="cur">${esc(first.label)}</span>`;
  el.innerHTML = `<a class="brand" href="#/">CHEMICAL UNIVERSE</a><nav class="crumbs" aria-label="${t('crumbs')}">${crumbs}<span class="more"></span></nav>`;
  el.appendChild(searchBox());
  el.appendChild(langSwitch());
  return {
    el,
    /** breadcrumb: library / subject / module / item */
    setCurrent(moduleId: string, name: string) {
      if (!s) return;
      const mm = s.reactions.modules.find((m) => m.id === moduleId);
      const mz = mm ? moduleName(mm) : moduleId;
      el.querySelector('.more')!.innerHTML = ` <span>/</span> <a href="#/${s.id}?m=${esc(moduleId)}">${esc(mz)}</a> <span>/</span> <span class="cur">${esc(name)}</span>`;
    },
    destroy() {
      el.remove();
    },
  };
}

/** footer line with the about-page entry and the AI-content notice */
export function footer(): HTMLElement {
  const el = document.createElement('footer');
  el.className = 'sitefoot';
  el.innerHTML = `<a href="#/about">${esc(t('about'))}</a><span aria-hidden="true">·</span><span>${esc(t('aiNotice'))}</span>`;
  return el;
}
