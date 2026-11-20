// Home: the valence molecular-orbital diagram of N2; each MO level is one subject.
// Registered subjects are links; the others are shown as "建设中" and become links once registered.
import { subjectById } from '../registry.ts';
import { esc, reduceMotion } from '../dom.ts';
import { searchBox } from '../search.ts';
import { langSwitch, subjectNames, t, type UiKey } from '../i18n/index.ts';
import type { Page } from '../router.ts';

/* ---------- the eight subjects (ids are the registry ids to use when a subject is added) ---------- */
interface Disc { id: string; zh: string; en: string }
const DISCS: Disc[] = [
  { id: 'organic', zh: '有机化学', en: 'Organic Chemistry' },
  { id: 'inorganic', zh: '无机化学', en: 'Inorganic Chemistry' },
  { id: 'physical', zh: '物理化学', en: 'Physical Chemistry' },
  { id: 'analytical', zh: '分析化学', en: 'Analytical Chemistry' },
  { id: 'polymer', zh: '高分子与超分子化学', en: 'Polymer & Supramolecular Chemistry' },
  { id: 'biochemistry', zh: '生物化学', en: 'Biochemistry' },
  { id: 'medicinal', zh: '药物化学', en: 'Medicinal Chemistry' },
  { id: 'materials', zh: '材料化学', en: 'Materials Chemistry' },
];

/* ---------- N2 valence MO diagram (qualitative; s–p mixing puts π2p below σ2p) ----------
   e: fraction of the plot height from the top (0 = highest energy). Bonding MOs lie below their
   source AO, antibonding MOs above it. Slots are the 8 drawn lines, bottom to top. */
type MoKind = 's2s' | 's2s*' | 'p2p' | 's2p' | 'p2p*' | 's2p*';
const AO = { s: 0.8, p: 0.4 } as const;
interface Slot { k: string; mo: MoKind; sym: string; e: number; ao: 's' | 'p'; pair?: 'a' | 'b'; subject: string }
/* subject allocation (scheme 1): foundations at the bottom, applied / interdisciplinary fields at the top */
const SLOTS: Slot[] = [
  { k: 'L1', mo: 's2s', sym: 'σ2s', e: 0.95, ao: 's', subject: 'physical' },
  { k: 'L2', mo: 's2s*', sym: 'σ*2s', e: 0.67, ao: 's', subject: 'analytical' },
  { k: 'L3', mo: 'p2p', sym: 'π2p', e: 0.56, ao: 'p', pair: 'a', subject: 'inorganic' },
  { k: 'L4', mo: 'p2p', sym: 'π2p', e: 0.56, ao: 'p', pair: 'b', subject: 'organic' },
  { k: 'L5', mo: 's2p', sym: 'σ2p', e: 0.47, ao: 'p', subject: 'polymer' },
  { k: 'L6', mo: 'p2p*', sym: 'π*2p', e: 0.2, ao: 'p', pair: 'a', subject: 'biochemistry' },
  { k: 'L7', mo: 'p2p*', sym: 'π*2p', e: 0.2, ao: 'p', pair: 'b', subject: 'medicinal' },
  { k: 'L8', mo: 's2p*', sym: 'σ*2p', e: 0.04, ao: 'p', subject: 'materials' },
];
const MO_TEXT: Record<MoKind, UiKey> = {
  s2s: 'moBond', 's2s*': 'moAnti', p2p: 'moBondDeg', s2p: 'moBond', 'p2p*': 'moAntiDeg', 's2p*': 'moAnti',
};

/* motion: amplitude well below half of the smallest gap between non-degenerate levels (≈ 0.09 of the plot) */
const AMP = 2.5;
const PERIOD = 6;
const FAM = '"Segoe UI", "PingFang SC", "Hiragino Sans GB", "Microsoft YaHei", "Noto Sans CJK SC", system-ui, sans-serif';

/* text width via canvas, for wrapping SVG labels */
const meas = document.createElement('canvas').getContext('2d');
const tw = (t: string, px: number, weight = 400) => {
  if (!meas) return t.length * px * 0.6;
  meas.font = `${weight} ${px}px ${FAM}`;
  return meas.measureText(t).width;
};
function wrap(t: string, max: number, px: number): string[] {
  if (tw(t, px) <= max) return [t];
  const lines: string[] = [];
  let cur = '';
  // words where the text has spaces, otherwise (Chinese / Japanese) single characters
  const sep = /[぀-鿿]/.test(t) && !t.includes(' ') ? '' : ' ';
  for (const w of sep ? t.split(' ') : Array.from(t)) {
    const next = cur ? cur + sep + w : w;
    if (cur && tw(next, px) > max) {
      lines.push(cur);
      cur = w;
    } else cur = next;
  }
  if (cur) lines.push(cur);
  return lines;
}

/* ---------- qualitative orbital pictures for the hover panel (internuclear axis horizontal) ----------
   blue = phase +, orange = phase −; dashed lines are nodal planes. Radial nodes of 2s are omitted. */
function orbitalPicture(mo: MoKind, cx: number, cy: number): string {
  const d = 24; // half internuclear distance in the picture
  const A = 'var(--ph-a)';
  const B = 'var(--ph-b)';
  const blob = (x: number, y: number, rx: number, ry: number, c: string) => `<ellipse cx="${cx + x}" cy="${cy + y}" rx="${rx}" ry="${ry}" style="fill:${c}" class="lobe"/>`;
  const vnode = (x: number) => `<line class="node" x1="${cx + x}" x2="${cx + x}" y1="${cy - 30}" y2="${cy + 30}"/>`;
  const hnode = `<line class="node" x1="${cx - 64}" x2="${cx + 64}" y1="${cy}" y2="${cy}"/>`;
  let g = '';
  switch (mo) {
    case 's2s':
      g = blob(0, 0, d + 20, 20, A);
      break;
    case 's2s*':
      g = blob(-d - 4, 0, 19, 19, A) + blob(d + 4, 0, 19, 19, B) + vnode(0);
      break;
    case 'p2p':
      g = blob(0, -14, d + 14, 12, A) + blob(0, 14, d + 14, 12, B) + hnode;
      break;
    case 'p2p*':
      g = blob(-d, -15, 11, 13, A) + blob(-d, 15, 11, 13, B) + blob(d, -15, 11, 13, B) + blob(d, 15, 11, 13, A) + hnode + vnode(0);
      break;
    case 's2p':
      g = blob(-d - 22, 0, 12, 10, B) + blob(0, 0, d - 2, 13, A) + blob(d + 22, 0, 12, 10, B) + vnode(-d) + vnode(d);
      break;
    case 's2p*':
      g = blob(-d - 22, 0, 11, 10, B) + blob(-d + 11, 0, 11, 11, A) + blob(d - 11, 0, 11, 11, B) + blob(d + 22, 0, 11, 10, A) + vnode(-d) + vnode(0) + vnode(d);
      break;
  }
  const nuclei = `<circle class="nuc" cx="${cx - d}" cy="${cy}" r="2.6"/><circle class="nuc" cx="${cx + d}" cy="${cy}" r="2.6"/>`;
  return `<line class="axisline" x1="${cx - 66}" x2="${cx + 66}" y1="${cy}" y2="${cy}"/>${g}${nuclei}`;
}

function render(host: HTMLElement): void {
  const cs = getComputedStyle(host);
  const W = Math.floor(host.clientWidth - parseFloat(cs.paddingLeft) - parseFloat(cs.paddingRight));
  const narrow = W < 640;
  const zhPx = narrow ? 12.5 : 14.5;
  const enPx = narrow ? 9.5 : 11;
  const symPx = narrow ? 10 : 12;
  const lh = (px: number) => Math.round(px * 1.32);
  /* horizontal layout */
  const padL = narrow ? 30 : 64;
  const padR = narrow ? 8 : 24;
  const aoW = narrow ? 30 : 64;
  const gapAO = narrow ? 22 : 70;
  const aoL: [number, number] = [padL, padL + aoW];
  const aoR: [number, number] = [W - padR - aoW, W - padR];
  const mid: [number, number] = [aoL[1] + gapAO, aoR[0] - gapAO];
  const midW = mid[1] - mid[0];
  const pairGap = narrow ? 10 : 24;
  const lineW = (s: Slot) => (s.pair ? Math.min((midW - pairGap) / 2, 220) : Math.min(midW, narrow ? midW * 0.7 : 260));
  const labW = (s: Slot) => (s.pair ? (midW - pairGap) / 2 : Math.min(midW, 300));
  const xOf = (s: Slot): [number, number] => {
    const w = lineW(s);
    const c = (mid[0] + mid[1]) / 2;
    if (!s.pair) return [c - w / 2, c + w / 2];
    return s.pair === 'a' ? [c - pairGap / 2 - w, c - pairGap / 2] : [c + pairGap / 2, c + pairGap / 2 + w];
  };
  /* labels */
  // main name in the interface language (wrapped), then the English name unless the interface is English
  interface Lab { zh: string[]; en: string[]; status: string; h: number; href: string | null }
  const labs: Record<string, Lab> = {};
  for (const s of SLOTS) {
    const disc = DISCS.find((x) => x.id === s.subject)!;
    const reg = subjectById(disc.id);
    const [mainName, enName] = subjectNames(disc.id, reg ?? disc);
    const status = reg ? '' : t('building');
    const zh = wrap(mainName, labW(s), zhPx);
    // the status tag goes after the last line, or on a line of its own when it does not fit there
    if (status && tw(zh[zh.length - 1], zhPx) + 6 + tw(status, enPx) > labW(s)) zh.push('');
    const en = enName ? wrap(enName, labW(s), enPx) : [];
    labs[s.k] = { zh, en, status, h: zh.length * lh(zhPx) + en.length * lh(enPx), href: reg ? `#/${reg.id}` : null };
  }
  const labH = (s: Slot) => labs[s.k].h;
  /* vertical: fill the viewport below the header, but always leave room for each label under its level */
  const top = narrow ? 26 : 30;
  const bottomRoom = Math.max(...SLOTS.filter((s) => s.e > 0.9).map(labH)) + 16;
  const avail = window.innerHeight - host.getBoundingClientRect().top - top - bottomRoom - 28;
  let plotH = Math.max(narrow ? 420 : 460, Math.min(narrow ? 600 : 680, avail));
  const ys = [...new Set(SLOTS.map((s) => s.e))].sort((a, b) => a - b);
  for (let i = 0; i + 1 < ys.length; i++) {
    const room = 10 + Math.max(...SLOTS.filter((s) => s.e === ys[i]).map(labH)) + 14;
    plotH = Math.max(plotH, room / (ys[i + 1] - ys[i]));
  }
  const H = Math.ceil(top + plotH + bottomRoom);
  const Y = (e: number) => top + e * plotH;

  /* ---------- SVG ---------- */
  const anim = !reduceMotion();
  // degenerate partners share one phase, so they always stay level with each other
  const PH = ['L1', 'L2', 'p2p', 'L5', 'p2p*', 'L8'];
  const phase = (s: Slot) => `${(-PH.indexOf(s.pair ? s.mo : s.k) * 0.83).toFixed(2)}s`;
  const spline = 'keyTimes="0;.25;.5;.75;1" calcMode="spline" keySplines=".37 0 .63 1;.37 0 .63 1;.37 0 .63 1;.37 0 .63 1"';
  const floatG = (s: Slot) =>
    anim ? `<animateTransform attributeName="transform" type="translate" values="0 0;0 ${-AMP};0 0;0 ${AMP};0 0" ${spline} dur="${PERIOD}s" begin="${phase(s)}" repeatCount="indefinite"/>` : '';
  const floatEnd = (s: Slot, y: number) =>
    anim ? `<animate attributeName="y2" values="${y};${y - AMP};${y};${y + AMP};${y}" ${spline} dur="${PERIOD}s" begin="${phase(s)}" repeatCount="indefinite"/>` : '';
  // intro order: AOs, then MOs bottom to top, then their connectors
  const order = (s: Slot) => PH.indexOf(s.pair ? s.mo : s.k);
  let defs = `<filter id="moGlow" x="-20%" y="-300%" width="140%" height="700%"><feGaussianBlur stdDeviation="3.2"/></filter>`;
  let g = '';
  // energy axis
  const ax = narrow ? 12 : 26;
  defs += `<marker id="arrowE" viewBox="0 0 10 10" refX="5" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0 0L10 5L0 10z" class="axhead"/></marker>`;
  g += `<line class="axis" x1="${ax}" x2="${ax}" y1="${Y(1) + 8}" y2="${Y(0) - 14}" marker-end="url(#arrowE)"/>`;
  g += `<text class="axlab" x="${ax + 8}" y="${Y(0) - 14}">${t('axisE')}</text>`;
  // axis cursor (moved by hover / focus)
  g += `<g class="cursor" style="transform:translate(0px, ${Y(0)}px)"><path d="M${ax + 1} 0 l9 -5 v10 z"/><text x="${ax + 14}" y="4"></text></g>`;
  // atomic orbitals
  for (const side of ['L', 'R'] as const) {
    const [x0, x1] = side === 'L' ? aoL : aoR;
    for (const k of ['s', 'p'] as const) {
      const y = Y(AO[k]);
      g += `<g class="ao intro" data-ao="${k}" style="--i:0"><line x1="${x0}" x2="${x1}" y1="${y}" y2="${y}" pathLength="1"/><text x="${(x0 + x1) / 2}" y="${y + symPx + 6}" text-anchor="middle" class="sym">2${k}</text></g>`;
    }
    g += `<text class="atom intro" style="--i:0" x="${(x0 + x1) / 2}" y="${Y(1) + bottomRoom - 4}" text-anchor="middle">N</text>`;
  }
  // connectors (dashed) with moving highlights; a degenerate pair connects from its outer ends
  for (const s of SLOTS) {
    const [x0, x1] = xOf(s);
    const y = Y(s.e);
    const yA = Y(AO[s.ao]);
    const key = s.pair ? s.mo : s.k;
    const ends: [number, number][] = [];
    if (s.pair !== 'b') ends.push([aoL[1], x0]);
    if (s.pair !== 'a') ends.push([aoR[0], x1]);
    for (const [xa, xm] of ends) {
      g += `<g class="cg intro" data-k="${key}" style="--i:${order(s) + 2}">`;
      g += `<line class="conn" x1="${xa}" y1="${yA}" x2="${xm}" y2="${y}">${floatEnd(s, y)}</line>`;
      g += `<line class="spark" x1="${xa}" y1="${yA}" x2="${xm}" y2="${y}" style="animation-delay:${(-order(s) * 0.7).toFixed(1)}s">${floatEnd(s, y)}</line></g>`;
    }
  }
  // MO levels
  for (const s of SLOTS) {
    const [x0, x1] = xOf(s);
    const y = Y(s.e);
    const L = labs[s.k];
    const key = s.pair ? s.mo : s.k;
    const lx = (x0 + x1) / 2;
    const ly = y + 12 + lh(zhPx) * 0.78;
    let txt = '';
    L.zh.forEach((line, i) => {
      const st = L.status && i === L.zh.length - 1 ? `<tspan class="st"${line ? ' dx="6"' : ''}>${esc(L.status)}</tspan>` : '';
      txt += `<text class="lz" x="${lx}" y="${ly + i * lh(zhPx)}" text-anchor="middle">${esc(line)}${st}</text>`;
    });
    const enY = ly + (L.zh.length - 1) * lh(zhPx) + lh(zhPx) * 0.92;
    L.en.forEach((line, i) => (txt += `<text class="le" x="${lx}" y="${enY + i * lh(enPx)}" text-anchor="middle">${esc(line)}</text>`));
    const symX = s.pair === 'a' ? x0 - 6 : x1 + 6;
    const sym = `<text class="sym msym" x="${symX}" y="${y + symPx * 0.35}" text-anchor="${s.pair === 'a' ? 'end' : 'start'}">${s.sym}</text>`;
    const hTop = y - 22;
    const hBot = Math.max(y + 12 + L.h + 4, y + 22);
    let line = '';
    if (L.href) {
      defs += `<linearGradient id="g${s.k}" gradientUnits="userSpaceOnUse" x1="${x0}" x2="${x1}" y1="0" y2="0"><stop offset="0" style="stop-color:var(--mo-line-2)"/><stop offset=".5" style="stop-color:var(--mo-line)"/><stop offset="1" style="stop-color:var(--mo-line-2)"/></linearGradient>`;
      line = `<line class="glow" x1="${x0}" x2="${x1}" y1="${y}" y2="${y}" filter="url(#moGlow)"/><line class="lvl" x1="${x0}" x2="${x1}" y1="${y}" y2="${y}" pathLength="1" stroke="url(#g${s.k})"/>`;
    } else line = `<line class="lvl" x1="${x0}" x2="${x1}" y1="${y}" y2="${y}" pathLength="1"/>`;
    const inner = `${floatG(s)}<rect class="hit" x="${x0 - 4}" y="${hTop}" width="${Math.max(44, x1 - x0 + 8)}" height="${hBot - hTop}" rx="6"/>${line}${sym}<g class="lab">${txt}</g>`;
    const aria = `${L.zh.join(' ').trim()}${L.en.length ? ` (${L.en.join(' ')})` : ''}${L.status ? ` · ${L.status}` : ''}`;
    const data = `data-s="${s.k}" data-c="${key}" data-ao="${s.ao}" data-mo="${s.mo}" data-sym="${s.sym}" data-y="${y}" style="--i:${order(s) + 1}"`;
    g += L.href
      ? `<a class="mo link intro" href="${L.href}" ${data} aria-label="${esc(aria)}">${inner}</a>`
      : `<g class="mo na intro" ${data} role="img" aria-label="${esc(aria)}">${inner}</g>`;
  }
  // caption to the right of the axis label
  const noteX = ax + 8 + tw(t('axisE'), narrow ? 10 : 12.5) + 14;
  g += `<text class="note intro" style="--i:0" x="${noteX}" y="${Y(0) - 14}">${esc(t('caption'))}</text>`;
  // hover panel with the orbital picture (wide screens only)
  const PW = 236;
  const PHt = 150;
  if (!narrow) g += `<g class="mopic" transform="translate(${W - padR - PW} ${Math.max(4, top - 22)})" aria-hidden="true"><rect width="${PW}" height="${PHt}" rx="10"/><text class="pt" x="14" y="24"></text><text class="ps" x="14" y="42"></text><g class="pimg"></g><text class="pn" x="${PW - 12}" y="${PHt - 10}" text-anchor="end"></text></g>`;
  host.innerHTML = `<svg class="modiag${anim ? ' anim' : ''}" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="group" aria-label="${esc(t('diagramAria'))}"><defs>${defs}</defs>${g}</svg>`;

  /* hover / focus: highlight the level, its connectors and source AOs; dim the rest; move the axis cursor;
     show the orbital picture */
  const svg = host.querySelector('svg')!;
  const cursor = svg.querySelector<SVGGElement>('.cursor')!;
  const pic = svg.querySelector<SVGGElement>('.mopic');
  const set = (m: SVGElement | null) => {
    svg.classList.toggle('hl', !!m);
    svg.querySelectorAll<SVGElement>('.mo').forEach((el) => el.classList.toggle('on', el === m));
    svg.querySelectorAll<SVGElement>('.cg').forEach((el) => el.classList.toggle('on', !!m && el.dataset.k === m.dataset.c));
    svg.querySelectorAll<SVGElement>('.ao').forEach((el) => el.classList.toggle('on', !!m && el.dataset.ao === m.dataset.ao));
    if (!m) return;
    cursor.style.transform = `translate(0px, ${m.dataset.y}px)`;
    cursor.querySelector('text')!.textContent = m.dataset.sym!;
    if (pic) {
      const mo = m.dataset.mo as MoKind;
      pic.querySelector('.pt')!.textContent = `${m.dataset.sym} · ${t(MO_TEXT[mo])}`;
      pic.querySelector('.ps')!.textContent = labs[m.dataset.s!].zh.join(' ').trim();
      pic.querySelector('.pimg')!.innerHTML = orbitalPicture(mo, PW / 2, 88);
      // the σ pictures are pure s–s / p–p combinations; in N2 s–p mixing reshapes them
      pic.querySelector('.pn')!.textContent = mo === 's2p' || mo === 's2s*' ? t('picNoteMix') : t('picNote');
    }
  };
  svg.querySelectorAll<SVGElement>('.mo').forEach((m) => {
    const on = () => set(m);
    const off = () => set(null);
    m.addEventListener('mouseenter', on);
    m.addEventListener('mouseleave', off);
    m.addEventListener('focusin', on);
    m.addEventListener('focusout', off);
  });
}

export function homePage(root: HTMLElement): Page {
  const el = document.createElement('div');
  el.className = 'home';
  el.innerHTML = `<header class="hhead"><div class="ttl"><h1>CHEMICAL UNIVERSE</h1><p>${esc(t('subtitle'))}</p></div></header><main class="hplot" aria-label="${esc(t('subjectsAria'))}"></main>`;
  el.querySelector('.hhead')!.appendChild(searchBox());
  el.querySelector('.hhead')!.appendChild(langSwitch());
  root.appendChild(el);
  document.title = 'CHEMICAL UNIVERSE';
  const host = el.querySelector<HTMLElement>('.hplot')!;
  let last = '';
  const draw = () => {
    const key = `${host.clientWidth}x${window.innerHeight}`;
    if (key === last) return;
    last = key;
    render(host);
  };
  const ro = new ResizeObserver(draw);
  ro.observe(host);
  draw();
  return {
    kind: 'home',
    destroy() {
      ro.disconnect();
      el.remove();
    },
  };
}
