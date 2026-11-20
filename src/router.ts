// Hash router: #/  ·  #/<subject>[?m=<module>]  ·  #/<subject>/<module>/<reaction>
import { subjectById } from './registry.ts';
import { homePage } from './pages/home.ts';
import { overviewPage } from './pages/overview.ts';
import { esc } from './dom.ts';
import { LANG_EVENT, t } from './i18n/index.ts';

export interface Page {
  /** pages of the same kind are updated in place instead of re-mounted */
  kind: string;
  update?(params: string[], query: URLSearchParams): void;
  destroy(): void;
}

export function parseHash(h: string): { parts: string[]; query: URLSearchParams } {
  const raw = h.replace(/^#\/?/, '');
  const [path, qs] = raw.split('?');
  const parts = path
    .split('/')
    .filter(Boolean)
    .map((p) => decodeURIComponent(p));
  return { parts, query: new URLSearchParams(qs ?? '') };
}

export function startRouter(root: HTMLElement) {
  let page: Page | null = null;
  let nav = 0;
  const render = (force = false) => {
    const token = ++nav;
    const { parts, query } = parseHash(location.hash);
    const subj = parts[0] ? subjectById(parts[0]) : undefined;
    let kind = 'home';
    let params: string[] = [];
    if (parts.length === 0) kind = 'home';
    else if (!subj) kind = 'missing';
    else if (parts.length === 1) kind = 'overview:' + subj.id;
    else if (parts.length === 3) {
      kind = 'reaction:' + subj.id;
      params = [parts[1], parts[2]];
    } else kind = 'missing';

    if (!force && page && page.kind === kind && page.update) {
      page.update(params, query);
      return;
    }
    page?.destroy();
    page = null;
    root.innerHTML = '';
    window.scrollTo(0, 0);
    document.title = 'CHEMICAL UNIVERSE';
    if (kind === 'home') page = homePage(root);
    else if (kind.startsWith('overview:')) page = overviewPage(root, subj!, query);
    else if (kind.startsWith('reaction:')) {
      // the viewer (and three.js) is a separate chunk, loaded only when a reaction is opened
      root.innerHTML = `<div class="notyet">${t('loading')}</div>`;
      page = { kind: 'loading', destroy() {} };
      import('./pages/reaction.ts').then(
        (m) => {
          if (token !== nav) return;
          root.innerHTML = '';
          page = m.reactionPage(root, subj!, params[0], params[1]);
        },
        (err) => {
          if (token === nav) root.innerHTML = `<div class="notyet"><h2>${t('loadFail')}</h2><p>${esc(String(err))}</p></div>`;
        },
      );
    } else {
      root.innerHTML = `<div class="notyet"><h2>${t('notFound')}</h2><p>${t('notFoundBody', { h: `<code>${esc(location.hash)}</code>` })}</p><p><a href="#/">${t('backHome')}</a></p></div>`;
      page = { kind: 'missing', destroy() {} };
    }
  };
  window.addEventListener('hashchange', () => render());
  // a language change re-mounts the current page in the new language
  window.addEventListener(LANG_EVENT, () => render(true));
  render();
}
