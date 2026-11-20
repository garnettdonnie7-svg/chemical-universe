// Catalytic-cycle SVG: nodes on a circle (clockwise), metal oxidation state and electron count
// on each node, step labels on the arcs; the current node follows the animation.
import type { CycleDef } from './types.ts';
import { esc } from '../dom.ts';
import { t } from '../i18n/index.ts';

const W = 340;
const H = 300;
const CX = W / 2;
const CY = H / 2 + 6;
const R = 100;

export class CycleView {
  private def: CycleDef | null = null;
  private host: HTMLElement;
  constructor(host: HTMLElement, onSeek: (ep: number) => void) {
    this.host = host;
    host.addEventListener('click', (e) => {
      const g = (e.target as Element).closest<SVGGElement>('.cy-node');
      if (g) onSeek(+g.dataset.ep!);
    });
  }

  draw(def: CycleDef | undefined) {
    this.def = def ?? null;
    if (!def) {
      this.host.innerHTML = '';
      return;
    }
    const n = def.nodes.length;
    const ang = (i: number) => -Math.PI / 2 + (2 * Math.PI * i) / n;
    const at = (i: number, r = R): [number, number] => [CX + r * Math.cos(ang(i)), CY + r * Math.sin(ang(i))];
    let s = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${t('cycleAria')}"><defs><marker id="cyh" viewBox="0 0 8 8" refX="6" refY="4" markerWidth="7" markerHeight="7" orient="auto"><path d="M0 0L8 4L0 8z" fill="#8d97a2"/></marker></defs>`;
    s += `<text x="${CX}" y="${CY + 4}" text-anchor="middle" class="cy-title">${esc(def.title)}</text>`;
    // arcs between nodes (clockwise), trimmed so they start/end outside the node boxes
    def.nodes.forEach((_, i) => {
      const a0 = ang(i) + 0.32;
      const a1 = ang(i + 1) - 0.32;
      const p0 = [CX + R * Math.cos(a0), CY + R * Math.sin(a0)];
      const p1 = [CX + R * Math.cos(a1), CY + R * Math.sin(a1)];
      s += `<path d="M${p0[0].toFixed(1)} ${p0[1].toFixed(1)} A${R} ${R} 0 0 1 ${p1[0].toFixed(1)} ${p1[1].toFixed(1)}" class="cy-arc" marker-end="url(#cyh)"/>`;
      const am = (ang(i) + ang(i + 1)) / 2;
      const lr = R + 30;
      const lx = CX + lr * Math.cos(am);
      const ly = CY + lr * Math.sin(am);
      const anc = Math.cos(am) > 0.3 ? 'start' : Math.cos(am) < -0.3 ? 'end' : 'middle';
      const lines = wrap(def.steps[i] ?? '', 9);
      s += `<text x="${lx.toFixed(1)}" y="${(ly - (lines.length - 1) * 5.5 + 3).toFixed(1)}" text-anchor="${anc}" class="cy-step">${lines.map((t, k) => `<tspan x="${lx.toFixed(1)}" dy="${k ? 11 : 0}">${esc(t)}</tspan>`).join('')}</text>`;
    });
    def.nodes.forEach((nd, i) => {
      const [x, y] = at(i);
      const lines = wrap(nd.label, 8);
      const h = 14 + lines.length * 11;
      s += `<g class="cy-node" data-ep="${nd.ep}" data-i="${i}"><rect x="${(x - 46).toFixed(1)}" y="${(y - h / 2).toFixed(1)}" width="92" height="${h}" rx="6"/>`;
      lines.forEach((t, k) => {
        s += `<text x="${x.toFixed(1)}" y="${(y - h / 2 + 12 + k * 11).toFixed(1)}" text-anchor="middle">${esc(t)}</text>`;
      });
      s += `<text x="${x.toFixed(1)}" y="${(y + h / 2 - 4).toFixed(1)}" text-anchor="middle" class="ox">${esc(nd.ox)}${nd.e !== undefined ? ` · ${nd.e} e⁻` : ''}</text></g>`;
    });
    s += '</svg>';
    this.host.innerHTML = s;
  }

  /** highlight the node the animation is at (or the last node passed) */
  mark(ep: number) {
    if (!this.def) return;
    let cur = -1;
    // after the last step the catalyst is regenerated: back to the first node
    if (ep >= 0.999) {
      this.host.querySelectorAll('.cy-node').forEach((g, i) => g.classList.toggle('on', i === 0));
      return;
    }
    let best = -1;
    this.def.nodes.forEach((nd, i) => {
      if (nd.ep <= ep + 1e-6 && nd.ep >= best) {
        best = nd.ep;
        cur = i;
      }
    });
    this.host.querySelectorAll('.cy-node').forEach((g, i) => g.classList.toggle('on', i === cur));
  }
}

/** naive wrap by character count (labels are short, mixed CJK / Latin) */
function wrap(t: string, n: number): string[] {
  if (t.length <= n) return [t];
  const parts = t.split(/(?<=[ ，、）])/);
  const out: string[] = [];
  let line = '';
  for (const p of parts) {
    if ((line + p).length > n && line) {
      out.push(line.trim());
      line = p;
    } else line += p;
  }
  if (line) out.push(line.trim());
  return out.flatMap((l) => (l.length > n + 4 ? [l.slice(0, Math.ceil(l.length / 2)), l.slice(Math.ceil(l.length / 2))] : [l]));
}
