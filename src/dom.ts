import { allOf } from './i18n/index.ts';
// Small DOM helpers shared by the pages.
export const esc = (s: string) =>
  s.replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' })[c]!);

export function $<T extends Element = HTMLElement>(root: ParentNode, sel: string): T {
  const el = root.querySelector<T>(sel);
  if (!el) throw new Error(`missing element ${sel}`);
  return el;
}

export const reduceMotion = () => window.matchMedia?.('(prefers-reduced-motion: reduce)').matches ?? false;

let toastT = 0;
export function toast(msg: string) {
  let t = document.getElementById('toast');
  if (!t) {
    t = document.createElement('div');
    t.id = 'toast';
    t.setAttribute('role', 'status');
    document.body.appendChild(t);
  }
  t.textContent = msg;
  t.hidden = false;
  clearTimeout(toastT);
  toastT = window.setTimeout(() => (t!.hidden = true), 2600);
}

/** markers used in data text ("待核实" / "存在争议" and their translations) become badges */
const rx = (xs: string[]) => new RegExp(xs.map((x) => x.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')).join('|'), 'g');
const TBD = rx(allOf('tbd'));
const DISP = rx(allOf('disputed'));
export function richText(s: string): string {
  return esc(s).replace(TBD, '<span class="tbd">$&</span>').replace(DISP, '<span class="disp">$&</span>');
}
