// Subject overview: one card per module with its reactions and completion progress.
import { isImplemented, reactionHref, type Subject } from '../registry.ts';
import { esc } from '../dom.ts';
import { topbar } from './chrome.ts';
import type { Page } from '../router.ts';

export function overviewPage(root: HTMLElement, s: Subject, query: URLSearchParams): Page {
  const bar = topbar(s);
  const page = document.createElement('div');
  page.className = 'page';
  page.appendChild(bar.el);
  const wrap = document.createElement('div');
  wrap.className = 'wrap';
  page.appendChild(wrap);
  root.appendChild(page);
  document.title = `${s.zh} · CHEMICAL UNIVERSE`;

  const total = s.catalog.length;
  const done = s.catalog.filter((e) => isImplemented(s, e)).length;
  const pct = (a: number, b: number) => (b ? Math.round((a / b) * 100) : 0);
  let h = `<h1>${esc(s.zh)}（${esc(s.en)}）</h1><p class="lead">${esc(s.blurb)}。按反应类型分为 ${s.modules.length} 个模块；点击已完成的反应进入查看页。</p>`;
  h += `<div class="totals"><b>总进度：已完成 ${done} / ${total}</b><div class="bar" aria-hidden="true"><i style="width:${pct(done, total)}%"></i></div></div>`;
  h += '<div class="mods">';
  for (const m of s.modules) {
    const own = s.catalog.filter((e) => e.module === m.id);
    const n = own.filter((e) => isImplemented(s, e)).length;
    const xl = s.catalog.filter((e) => e.module !== m.id && e.crossLinks.includes(m.id));
    h += `<section class="mod" id="m-${esc(m.id)}" data-module="${esc(m.id)}"><h2>${esc(m.zh)}<small>已完成 ${n} / ${own.length}</small></h2><div class="bar" aria-hidden="true"><i style="width:${pct(n, own.length)}%"></i></div><ol>`;
    for (const e of own) {
      const inner = `<span class="code">${esc(e.code)}</span><span class="nm">${esc(e.name)}</span>`;
      h += isImplemented(s, e)
        ? `<li><a href="${reactionHref(s, e)}">${inner}<span class="badge ok">已完成</span></a></li>`
        : `<li><span class="na">${inner}<span class="badge">待添加</span></span></li>`;
    }
    h += '</ol>';
    if (xl.length) {
      h += `<div class="xl">相关（其他模块）：${xl
        .map((e) => (isImplemented(s, e) ? `<a href="${reactionHref(s, e)}">${esc(e.name)}</a>` : `<span>${esc(e.name)}（待添加）</span>`))
        .join('，')}</div>`;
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
