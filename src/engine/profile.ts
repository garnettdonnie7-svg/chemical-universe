// Qualitative energy-profile SVG with a marker synced to the animation.
import type { ProfilePoint } from './types.ts';
import { Ecurve, rdsOf } from './compile.ts';
import { clamp } from './geom.ts';
import { esc } from '../dom.ts';
import { t } from '../i18n/index.ts';

const PV = { W: 340, H: 220, X0: 34, X1: 326, Y0: 34, Y1: 186, Emin: -0.2, Emax: 1.45 };
const px = (x: number) => PV.X0 + x * (PV.X1 - PV.X0);
const py = (E: number) => PV.Y1 - ((E - PV.Emin) / (PV.Emax - PV.Emin)) * (PV.Y1 - PV.Y0);

export class ProfileView {
  private pts: ProfilePoint[] = [];
  private host: HTMLElement;
  constructor(host: HTMLElement, onSeek: (x: number, snap: boolean) => void) {
    this.host = host;
    host.addEventListener('click', (e) => {
      const g = (e.target as Element).closest<SVGGElement>('.pt');
      if (g) {
        onSeek(+g.dataset.x!, true);
        return;
      }
      const svg = host.querySelector('svg');
      if (!svg) return;
      const r = svg.getBoundingClientRect();
      const x = (((e.clientX - r.left) / r.width) * PV.W - PV.X0) / (PV.X1 - PV.X0);
      onSeek(clamp(x, 0, 1), false);
    });
  }

  draw(base: ProfilePoint[], cur: ProfilePoint[]) {
    this.pts = cur;
    const path = (pts: ProfilePoint[]) => {
      let d = '';
      for (let i = 0; i <= 160; i++) {
        const x = i / 160;
        d += (i ? 'L' : 'M') + px(x).toFixed(1) + ' ' + py(Ecurve(pts, x)).toFixed(1);
      }
      return d;
    };
    const changed = cur.some((p, i) => Math.abs(p.E - base[i].E) > 1e-6);
    const ri = rdsOf(cur);
    let s = `<svg viewBox="0 0 ${PV.W} ${PV.H}" role="img" aria-label="${t('profAria')}"><defs>
    <marker id="axh" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="7" markerHeight="7" orient="auto"><path d="M0 0L8 4L0 8z" fill="#5a6673"/></marker>
    <marker id="dgh" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto"><path d="M0 0L8 4L0 8z" fill="#b0352a"/></marker></defs>`;
    s += `<line x1="${PV.X0}" y1="${PV.Y1 + 10}" x2="${PV.X0}" y2="${PV.Y0 - 22}" class="ax" marker-end="url(#axh)"/>`;
    s += `<line x1="${PV.X0}" y1="${PV.Y1 + 10}" x2="${PV.X1 + 8}" y2="${PV.Y1 + 10}" class="ax" marker-end="url(#axh)"/>`;
    s += `<text x="${PV.X0 + 6}" y="${PV.Y0 - 16}" class="axl">${t('axisG')}</text>`;
    s += `<text x="${PV.X1}" y="${PV.H - 4}" class="axl" text-anchor="end">${t('axisX')}</text>`;
    if (changed) s += `<path d="${path(base)}" class="base"/>`;
    s += `<path d="${path(cur)}" class="curve"/>`;
    if (ri >= 0) {
      let mi = 0;
      for (let j = 0; j < ri; j++) if (cur[j].E < cur[mi].E) mi = j;
      const xm = px(cur[mi].x);
      const ym = py(cur[mi].E);
      const xt = px(cur[ri].x) + 14;
      const yt = py(cur[ri].E);
      s += `<line x1="${xm}" y1="${ym}" x2="${xt + 4}" y2="${ym}" class="guide"/><line x1="${xt}" y1="${ym - 1}" x2="${xt}" y2="${yt + 5}" class="dg" marker-end="url(#dgh)"/><text x="${xt + 4}" y="${(ym + yt) / 2 + 4}" class="dgl">ΔG‡</text>`;
    }
    cur.forEach((p, i) => {
      const cx = px(p.x);
      const cy = py(p.E);
      const isTS = p.type === 'TS';
      const rds = i === ri;
      const anc = p.x < 0.05 ? 'start' : p.x > 0.95 ? 'end' : 'middle';
      const ty = isTS ? cy - 9 : cy + 16;
      s += `<g class="pt${rds ? ' rds' : ''}" data-x="${p.x}" data-type="${p.type}"><circle cx="${cx}" cy="${cy}" r="10" class="hit"/><circle cx="${cx}" cy="${cy}" r="3.6" class="dot"/><text x="${cx}" y="${ty}" text-anchor="${anc}" class="pl">${esc(p.label)}</text>`;
      if (rds) s += `<text x="${cx}" y="${ty - 12}" text-anchor="${anc}" class="rdsl">${t('rds')}</text>`;
      s += '</g>';
    });
    s += `<circle class="mark pmark" r="6" cx="${px(0)}" cy="${py(cur[0].E)}"/></svg>`;
    this.host.innerHTML = s;
  }

  mark(ep: number) {
    const m = this.host.querySelector('.pmark');
    if (!m || !this.pts.length) return;
    m.setAttribute('cx', px(ep).toFixed(1));
    m.setAttribute('cy', py(Ecurve(this.pts, ep)).toFixed(1));
  }
}
