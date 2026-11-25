// Home (#/): temporary, deliberately plain entry page until the home-page design round (ROADMAP stage 7).
// Title, the chemistry-library entry, site search and the language switch. More section entries are added
// as the sections are built (books after the book-library framework).
import { esc } from '../dom.ts';
import { searchBox } from '../search.ts';
import { langSwitch, t } from '../i18n/index.ts';
import { footer } from './chrome.ts';
import type { Page } from '../router.ts';

export function homePage(root: HTMLElement): Page {
  const el = document.createElement('div');
  el.className = 'start';
  el.innerHTML = `<main class="startmain"><h1>CHEMICAL UNIVERSE</h1><p class="sub">${esc(t('subtitle'))}</p>
    <nav class="entries" aria-label="${esc(t('subjectsAria'))}"><a class="entry" href="#/library"><b>${esc(t('library'))}</b><span>${esc(t('homeLibraryDesc'))}</span></a></nav></main>`;
  el.querySelector('.startmain')!.insertBefore(searchBox(), el.querySelector('.entries'));
  el.prepend(langSwitch());
  el.appendChild(footer());
  root.appendChild(el);
  document.title = 'CHEMICAL UNIVERSE';
  return {
    kind: 'home',
    destroy() {
      el.remove();
    },
  };
}
