// Shared top bar for inner pages: brand, breadcrumbs, global search.
import type { Subject } from '../registry.ts';
import { searchBox } from '../search.ts';
import { esc } from '../dom.ts';
import { langSwitch, moduleName, subjectNames, t } from '../i18n/index.ts';

export function topbar(s: Subject) {
  const el = document.createElement('header');
  el.className = 'topbar';
  el.innerHTML = `<a class="brand" href="#/">CHEMICAL UNIVERSE</a><nav class="crumbs" aria-label="${t('crumbs')}"><a href="#/${s.id}">${esc(subjectNames(s.id, s)[0])}</a><span class="more"></span></nav>`;
  el.appendChild(searchBox());
  el.appendChild(langSwitch());
  return {
    el,
    /** breadcrumb: subject / module / reaction */
    setCurrent(moduleId: string, name: string) {
      const mm = s.modules.find((m) => m.id === moduleId);
      const mz = mm ? moduleName(mm) : moduleId;
      el.querySelector('.more')!.innerHTML = `<span>/</span> <a href="#/${s.id}?m=${esc(moduleId)}">${esc(mz)}</a> <span>/</span> <span class="cur">${esc(name)}</span>`;
    },
    destroy() {
      el.remove();
    },
  };
}
