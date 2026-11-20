// Subject overview: one card per module with its reactions.
import { isImplemented, reactionHref, type Subject } from '../registry.ts';
import { esc } from '../dom.ts';
import { topbar } from './chrome.ts';
import type { Page } from '../router.ts';
import { moduleName, reactionName, subjectNames, t } from '../i18n/index.ts';

export function overviewPage(root: HTMLElement, s: Subject, query: URLSearchParams): Page {
  const bar = topbar(s);
  const page = document.createElement('div');
  page.className = 'page';
  page.appendChild(bar.el);
  const wrap = document.createElement('div');
  wrap.className = 'wrap';
  page.appendChild(wrap);
  root.appendChild(page);
  const [sn, se] = subjectNames(s.id, s);
  document.title = `${sn} · CHEMICAL UNIVERSE`;

  let h = `<h1>${esc(sn)}${se ? `（${esc(se)}）` : ''}</h1><p class="lead">${esc(t('overviewLead', { blurb: t('blurb'), n: s.modules.length }))}</p>`;
  h += '<div class="mods">';
  for (const m of s.modules) {
    const own = s.catalog.filter((e) => e.module === m.id);
    const xl = s.catalog.filter((e) => e.module !== m.id && e.crossLinks.includes(m.id));
    h += `<section class="mod" id="m-${esc(m.id)}" data-module="${esc(m.id)}"><h2>${esc(moduleName(m))}<small>${t('nReactions', { n: own.length })}</small></h2><ol>`;
    for (const e of own) {
      const inner = `<span class="code">${esc(e.code)}</span><span class="nm">${esc(reactionName(e))}</span>`;
      h += isImplemented(s, e)
        ? `<li><a href="${reactionHref(s, e)}">${inner}</a></li>`
        : `<li><span class="na">${inner}<span class="badge">${t('pending')}</span></span></li>`;
    }
    h += '</ol>';
    if (xl.length) {
      h += `<div class="xl">${t('related')}${xl
        .map((e) => (isImplemented(s, e) ? `<a href="${reactionHref(s, e)}">${esc(reactionName(e))}</a>` : `<span>${esc(reactionName(e))} (${t('pending')})</span>`))
        .join(t('listSep'))}</div>`;
    }
    h += '</section>';
  }
  h += '</div>';
  wrap.innerHTML = h;

  const focus = (q: URLSearchParams) => {
    const m = q.get('m');
    if (m) document.getElementById('m-' + m)?.scrollIntoView({ block: 'start' });
  };
  focus(query);

  return {
    kind: 'overview:' + s.id,
    update(_p, q) {
      focus(q);
    },
    destroy() {
      bar.destroy();
      page.remove();
    },
  };
}
