// Reaction viewer page: #/<subject>/<module>/<reaction>
import type { Reaction } from '../engine/types.ts';
import { compile, rdsOf, shiftedProfile, spanOf, stateAt, timeAtEp, variantOf, type Compiled, type FrameState } from '../engine/compile.ts';
import { clamp } from '../engine/geom.ts';
import { Viewer, type Layers } from '../engine/viewer3d.ts';
import { ProfileView } from '../engine/profile.ts';
import { CycleView } from '../engine/cycle.ts';
import { entryById, isImplemented, reactionHref, reviewOf, type Subject } from '../registry.ts';
import { reportHref } from '../site.ts';
import { $, esc, reduceMotion, richText, toast } from '../dom.ts';
import { topbar } from './chrome.ts';
import { lang, moduleName, reactionName, t } from '../i18n/index.ts';
import { localizeReaction } from '../i18n/rx.ts';
import type { Page } from '../router.ts';

const FONT = '"Segoe UI","PingFang SC","Hiragino Sans GB","Microsoft YaHei","Noto Sans CJK SC",system-ui,sans-serif';
/** full-width colon in Chinese / Japanese text, ASCII colon otherwise */
const COLON = () => (lang() === 'zh' || lang() === 'ja' ? '：' : ': ');
const PLAY = () => '<svg viewBox="0 0 16 16"><path d="M3 1.5v13L14 8z"/></svg>' + t('play');
const PAUSE = () => '<svg viewBox="0 0 16 16"><path d="M3 2h4v12H3zM9 2h4v12H9z"/></svg>' + t('pause');

interface DebugInfo {
  id: string;
  ready: boolean;
  keyframes: number;
  near: number;
  t: number;
  total: number;
  playing: boolean;
  variant: string;
  memory: { geometries: number; textures: number };
}
declare global {
  interface Window {
    __CU__?: DebugInfo;
  }
}

const SHELL = () => `
<div class="viewer">
  <div class="topbar-slot"></div>
  <div class="vgrid">
    <aside id="left" class="panel" aria-label="${t('listAria')}">
      <div class="search"><input id="q" type="search" placeholder="${t('searchModule')}" aria-label="${t('searchModule')}"><button class="fold" id="foldL" aria-controls="left" aria-expanded="true" title="${t('foldL')}"><svg viewBox="0 0 16 16" aria-hidden="true"><path d="M10.5 2.5 5 8l5.5 5.5-1.4 1.4L2.2 8l6.9-6.9z"/></svg></button></div>
      <div class="flabel" aria-hidden="true">${t('listLabel')}</div>
      <nav id="list"></nav>
    </aside>
    <div class="gut" id="gutL" role="separator" aria-orientation="vertical" aria-label="${t('gutL')}" tabindex="0"></div>
    <main id="stage" class="panel">
      <div id="gl"></div>
      <div class="ov" id="ovTitle"><h2></h2><div class="eq"></div><div class="trn" id="ovTrans" hidden></div></div>
      <div class="ov" id="ovLegend">
        <div id="lgOrb"><span class="sw" style="background:var(--ph-a)"></span>${t('phasePlus')}　<span class="sw" style="background:var(--ph-b)"></span>${t('phaseMinus')}　<b>${t('orbQual')}</b></div>
        <div><span class="sw" style="background:var(--faint);opacity:.5"></span>${t('legNode')}</div>
        <div><span class="ln dash"></span>${t('legPartial')}　<span class="ln thin"></span>${t('legBreaking')}</div>
        <div><span class="ln arr"></span>${t('legArrow')}</div>
        <div id="netq"></div>
      </div>
      <div class="ov" id="ovPhoto" hidden></div>
      <div class="ov" id="ovStep"></div>
      <div class="ov" id="ovHint">${t('hint')}</div>
      <div id="err" hidden><div id="errmsg"></div></div>
    </main>
    <div class="gut" id="gutR" role="separator" aria-orientation="vertical" aria-label="${t('gutR')}" tabindex="0"></div>
    <aside id="right" class="panel" aria-label="${t('rightAria')}">
      <div class="rhead"><button class="fold" id="foldR" aria-controls="right" aria-expanded="true" title="${t('foldR')}"><svg viewBox="0 0 16 16" aria-hidden="true"><path d="M5.5 2.5 11 8l-5.5 5.5 1.4 1.4L13.8 8 6.9 1.1z"/></svg></button><span>${t('rhead')}</span></div>
      <div class="flabel" aria-hidden="true">${t('rightLabel')}</div>
      <section class="sec">
        <div class="pair" id="pair">
          <div>
            <h3>${t('profileH')}<small>${t('clickJump')}</small></h3>
            <div id="prof" class="svgbox"></div>
          </div>
          <div id="cycWrap" hidden>
            <h3>${t('cycleH')}<small>${t('clickJump')}</small></h3>
            <div id="cyc" class="svgbox"></div>
          </div>
        </div>
        <p class="note">${t('profNote')}</p>
      </section>
      <section class="sec">
        <h3>${t('stepsH')}<small id="stepcount"></small></h3>
        <ol id="steps"></ol>
      </section>
      <section class="sec">
        <h3>${t('factorsH')}<small>${t('factorsSmall')}</small></h3>
        <div id="factors"></div>
        <div id="concl" aria-live="polite"></div>
      </section>
      <section class="sec">
        <h3>${t('notesH')}</h3>
        <ul id="caveats"></ul>
      </section>
    </aside>
    <footer id="ctrl" class="panel">
      <div class="grpc">
        <button class="btn" id="bPrev" title="${t('prevTitle')}"><svg viewBox="0 0 16 16"><path d="M3 2h2v12H3zM14 2v12L6 8z"/></svg>${t('prev')}</button>
        <button class="btn primary" id="bPlay" title="${t('playTitle')}"></button>
        <button class="btn" id="bNext" title="${t('nextTitle')}">${t('next')}<svg viewBox="0 0 16 16"><path d="M11 2h2v12h-2zM2 2v12l8-6z"/></svg></button>
        <select id="speed" aria-label="${t('speedAria')}">
          <option value="0.25">0.25×</option><option value="0.5">0.5×</option><option value="1" selected>1×</option><option value="1.5">1.5×</option><option value="2">2×</option><option value="4">4×</option>
        </select>
      </div>
      <div class="tl">
        <div class="track"><div class="ticks" id="ticks"></div><input type="range" id="tl" min="0" max="1" step="0.01" value="0" aria-label="${t('timelineAria')}"></div>
        <span id="tlab"></span>
      </div>
      <div class="layers" role="group" aria-label="${t('layers')}">
        <span class="lt">${t('layers')}</span>
        <label class="chip"><input type="checkbox" data-layer="orb" checked>${t('layerOrb')}</label>
        <label class="chip"><input type="checkbox" data-layer="arrows" checked>${t('layerArrows')}</label>
        <label class="chip"><input type="checkbox" data-layer="charges" checked>${t('layerCharges')}</label>
        <label class="chip"><input type="checkbox" data-layer="lp" checked>${t('layerLp')}</label>
        <label class="chip"><input type="checkbox" data-layer="labels" checked>${t('layerLabels')}</label>
      </div>
      <button class="btn" id="bPng"><svg viewBox="0 0 16 16"><path d="M7 1h2v7l2.5-2.5L13 7l-5 5-5-5 1.5-1.5L7 8zM2 13h12v2H2z"/></svg>${t('exportPng')}</button>
      <a class="ctlfoot" id="bReport" href="#/about" target="_blank" rel="noopener" title="${t('reportErrorTitle')}">${t('reportError')}</a>
      <a class="ctlfoot" href="#/about">${t('about')}</a>
    </footer>
  </div>
</div>`;

export function reactionPage(root: HTMLElement, s: Subject, moduleId: string, reactionId: string): Page {
  root.innerHTML = SHELL();
  const q = <T extends Element = HTMLElement>(sel: string) => $<T>(root, sel);
  const bar = topbar(s);
  q('.topbar-slot').replaceWith(bar.el);

  let viewer: Viewer | null = null;
  try {
    viewer = new Viewer(q('#gl'));
    // keyboard-operable canvas with a text alternative (the steps panel carries the full text)
    const cv = q('#gl').querySelector('canvas');
    cv?.setAttribute('tabindex', '0');
    cv?.setAttribute('role', 'img');
    cv?.setAttribute('aria-label', t('stageAria'));
  } catch (err) {
    q('#errmsg').textContent = t('noWebgl') + String((err as Error)?.message ?? err);
    q('#err').hidden = false;
  }
  const prof = new ProfileView(q('#prof'), (x, snap) => {
    if (!ui.C) return;
    setPlaying(false);
    seek(timeAtEp(ui.C, x, snap));
  });
  const cyc = new CycleView(q('#cyc'), (ep) => {
    if (!ui.C) return;
    setPlaying(false);
    seek(timeAtEp(ui.C, ep, true));
  });

  const ui = {
    id: '',
    module: moduleId,
    rx: null as Reaction | null,
    C: null as Compiled | null,
    cache: new Map<string, Compiled>(),
    sel: {} as Record<string, number>,
    st: null as FrameState | null,
    t: 0,
    playing: false,
    speed: 1,
    lastNear: -1,
    token: 0,
    layers: { orb: true, arrows: true, charges: true, lp: true, labels: true } as Layers,
  };
  const debug: DebugInfo = { id: '', ready: false, keyframes: 0, near: 0, t: 0, total: 0, playing: false, variant: '', memory: { geometries: 0, textures: 0 } };
  window.__CU__ = debug;

  /* ---------- side panels: drag the gutters to resize, fold buttons collapse ---------- */
  const layout = panelLayout(q('.vgrid'), q('#left'), q('#right'), q('#gutL'), q('#gutR'), q('#foldL'), q('#foldR'));

  /* ---------- left list ---------- */
  const buildList = () => {
    const filter = (q('#q') as HTMLInputElement).value.trim().toLowerCase().replace(/\s+/g, '');
    const match = (name: string, id: string, code: string) => !filter || (name + id + code).toLowerCase().replace(/\s+/g, '').includes(filter);
    const moduleId = ui.module;
    const own = s.reactions.catalog.filter((e) => e.module === moduleId);
    const xl = s.reactions.catalog.filter((e) => e.module !== moduleId && e.crossLinks.includes(moduleId));
    const item = (e: (typeof own)[number]) => {
      const nm = reactionName(e);
      if (!match(nm + e.name, e.id, e.code)) return '';
      const inner = `<span class="no">${esc(e.code)}</span><span class="nm">${esc(nm)}</span>`;
      if (!isImplemented(s, e)) return `<span class="item" title="${t('notImpl')}">${inner}<span class="badge">${t('pending')}</span></span>`;
      const cur = e.module === moduleId && e.id === ui.id;
      return `<a class="item" href="${reactionHref(s, e)}"${cur ? ' aria-current="page"' : ''}>${inner}</a>`;
    };
    const mm = s.reactions.modules.find((m) => m.id === moduleId);
    const mz = mm ? moduleName(mm) : moduleId;
    let h = `<div class="mhd">${esc(mz)}</div>` + own.map(item).join('');
    const xs = xl.map(item).join('');
    if (xs) h += `<div class="mhd">${t('relatedOther')}</div>` + xs;
    q('#list').innerHTML = h;
  };
  q('#q').addEventListener('input', buildList);

  /* ---------- reaction loading ---------- */
  const compiledFor = (sel: Record<string, number>) => {
    const v = variantOf(ui.rx!, sel);
    let C = ui.cache.get(v);
    if (!C) {
      C = compile(ui.rx!, v);
      ui.cache.set(v, C);
    }
    return C;
  };

  const loadScene = (keepView: boolean) => {
    const C = ui.C!;
    q('#ovTitle .eq').textContent = C.rx.equation;
    // a branch may change the system (e.g. base- vs acid-catalysed), so its charge is read from it
    const nq = C.rx.netCharge;
    q('#netq').textContent = t('netCharge', { q: nq === 0 ? '0' : (nq > 0 ? '+' : '−') + Math.abs(nq) });
    const tl = q<HTMLInputElement>('#tl');
    tl.max = String(C.total);
    tl.step = String(C.total / 400);
    q('#ticks').innerHTML = C.K.map((k) => `<i style="left:${((k.t / C.total) * 100).toFixed(2)}%"></i>`).join('');
    q('#steps').innerHTML = C.K.map(
      (k, i) =>
        `<li><button class="step" data-i="${i}"><span class="sn">${i + 1}</span><span>${esc(k.src.title)}${k.src.ts && !k.src.title.includes('‡') ? ' ‡' : ''}</span></button><div class="sd" hidden><p>${richText(k.src.text)}</p>${k.src.orb ? `<p class="orbt"><b>${t('orbHead')}</b>${richText(k.src.orb)}</p>` : ''}${k.src.photo ? `<p class="orbt" style="border-left-color:#7a4cc2"><b>${t('photoHead')}</b>${richText(k.src.photo)}</p>` : ''}</div></li>`,
    ).join('');
    q('#stepcount').textContent = t('nKeyframes', { n: C.K.length });
    ui.lastNear = -1;
    if (viewer) {
      try {
        viewer.load(C, keepView);
      } catch (err) {
        q('#errmsg').textContent = t('scene3dFail') + String((err as Error)?.message ?? err);
        q('#err').hidden = false;
      }
    }
  };

  const updateFactors = () => {
    const rx = ui.rx!;
    const { base, cur, ev } = shiftedProfile(rx, ui.sel);
    prof.draw(base, cur);
    const d = spanOf(cur) - spanOf(base);
    let head: string;
    if (Math.abs(d) < 0.015) head = t('conclSame');
    else if (d > 0.3) head = t('conclMuchHigher');
    else if (d > 0) head = t('conclHigher');
    else head = t('conclLower');
    const rb = rdsOf(base);
    const rc = rdsOf(cur);
    if (rb !== rc && rc >= 0) head += t('rdsBecomes', { x: cur[rc].label });
    const v = variantOf(rx, ui.sel);
    const vOpt = rx.variantFactor ? rx.factors.find((f) => f.id === rx.variantFactor) : undefined;
    let h = `<p class="head">${t('conclusion')}${esc(head)}</p>`;
    if (v && vOpt) h += `<p class="note" style="margin:0 0 6px">${esc(t('branch', { x: vOpt.options.find((o) => o.variant === v)?.label ?? v }))}</p>`;
    h += `<ul>${ev.lines.map((l) => `<li><b>${esc(l.f)}</b>${COLON()}${richText(l.t)}</li>`).join('')}</ul>`;
    const jumps = [...new Set(ev.jumps)];
    if (jumps.length) {
      h += `<div class="jumps">${jumps
        .map((j) => {
          const e = entryById(s, j);
          if (!e) return '';
          const ok = isImplemented(s, e);
          return ok
            ? `<a class="btn jump" href="${reactionHref(s, e)}">${esc(t('jumpTo', { x: reactionName(e) }))}</a>`
            : `<button class="btn jump" disabled>${esc(t('jumpPending', { x: reactionName(e) }))}</button>`;
        })
        .join('')}</div>`;
    }
    q('#concl').innerHTML = h;
  };

  const showNotFound = (msg: string) => {
    q('#errmsg').textContent = msg;
    q('#err').hidden = false;
  };

  async function select(mod: string, id: string) {
    const token = ++ui.token;
    const e = s.reactions.catalog.find((x) => x.module === mod && x.id === id);
    ui.id = id;
    ui.module = mod;
    debug.ready = false;
    debug.id = id;
    bar.setCurrent(mod, e ? reactionName(e) : id);
    buildList();
    if (!e || !isImplemented(s, e)) {
      setPlaying(false);
      viewer?.clear();
      ui.C = null;
      q('#ovTitle h2').textContent = e ? reactionName(e) : id;
      q('#ovTitle .eq').textContent = '';
      showNotFound(e ? t('notImplMsg') : t('notInCatalog'));
      ['#steps', '#factors', '#concl', '#caveats', '#prof', '#ovStep'].forEach((sel) => (q(sel).innerHTML = ''));
      cyc.draw(undefined);
      q('#cycWrap').hidden = true;
      return;
    }
    let rx: Reaction;
    try {
      rx = await s.reactions.loaders[`${mod}/${id}`]();
    } catch (err) {
      showNotFound(t('dataLoadFail') + String((err as Error)?.message ?? err));
      return;
    }
    // text in the current language (the Chinese source where a translation is missing)
    const loc = await localizeReaction(rx, mod);
    if (token !== ui.token) return;
    rx = loc.rx;
    const tn = q('#ovTrans');
    tn.hidden = !loc.total;
    tn.textContent = loc.missing ? t('untranslated') : t('translatedNotice');
    if (token !== ui.token) return;
    if (viewer) q('#err').hidden = true;
    ui.rx = rx;
    ui.cache.clear();
    ui.sel = {};
    rx.factors.forEach((F) => (ui.sel[F.id] = F.def ?? 0));
    try {
      ui.C = compiledFor(ui.sel);
    } catch (err) {
      showNotFound(t('dataBad') + String((err as Error)?.message ?? err));
      return;
    }
    ui.t = 0;
    document.title = `${reactionName(e)} · CHEMICAL UNIVERSE`;
    q('#ovTitle h2').innerHTML = `${esc(reactionName(e))} <span class="badge">${esc(e.code)}</span>${e.disputed !== 'no' ? ` <span class="disp">${t('disputed')}</span>` : ''}${reviewBadge(s, mod, id)}`;
    q('#cycWrap').hidden = !rx.cycle;
    q('.vgrid').classList.toggle('has-cycle', !!rx.cycle);
    cyc.draw(rx.cycle);
    loadScene(false);
    q('#factors').innerHTML = rx.factors
      .map(
        (F) =>
          `<div class="fac"><div class="fl">${esc(F.label)}</div><div class="chips" role="group" aria-label="${esc(F.label)}">${F.options
            .map((o, j) => `<button class="opt" data-f="${esc(F.id)}" data-j="${j}" aria-pressed="${ui.sel[F.id] === j}">${esc(o.label)}</button>`)
            .join('')}</div></div>`,
      )
      .join('');
    q('#caveats').innerHTML = (rx.caveats ?? []).map((c) => `<li>${richText(c)}</li>`).join('');
    updateFactors();
    onTime();
    setPlaying(!reduceMotion());
    debug.ready = true;
  }

  /* ---------- time ---------- */
  function onTime() {
    const C = ui.C;
    if (!C) return;
    const st = stateAt(C, ui.t);
    ui.st = st;
    q<HTMLInputElement>('#tl').value = String(ui.t);
    q('#tlab').textContent = t('keyframeOf', { i: st.near + 1, n: C.K.length });
    prof.mark(st.ep);
    cyc.mark(st.ep);
    if (st.near !== ui.lastNear) {
      ui.lastNear = st.near;
      root.querySelectorAll('#steps li').forEach((li, i) => {
        const on = i === st.near;
        li.classList.toggle('on', on);
        (li.querySelector('.sd') as HTMLElement).hidden = !on;
      });
      const K = C.K[st.near];
      q('#ovStep').textContent = `${st.near + 1} / ${C.K.length}　${K.src.title}`;
      const ph = q('#ovPhoto');
      ph.hidden = !K.src.photo;
      ph.textContent = K.src.photo ?? '';
    }
    if (viewer) viewer.needs = true;
    debug.near = st.near;
    debug.t = ui.t;
    debug.total = C.total;
    debug.keyframes = C.K.length;
    debug.variant = C.variant;
  }
  const seek = (t: number) => {
    if (!ui.C) return;
    ui.t = clamp(t, 0, ui.C.total);
    onTime();
  };
  function setPlaying(p: boolean) {
    ui.playing = p;
    debug.playing = p;
    q('#bPlay').innerHTML = p ? PAUSE() : PLAY();
  }
  const stepNav = (dir: number) => {
    if (!ui.C || !ui.st) return;
    setPlaying(false);
    const K = ui.C.K;
    const st = ui.st;
    const at = st.f < 1e-4 ? st.i : st.f > 0.9999 ? st.i + 1 : -1;
    const target = clamp(at >= 0 ? at + dir : dir > 0 ? st.i + 1 : st.i, 0, K.length - 1);
    seek(K[target].t);
  };

  /* ---------- events ---------- */
  q('#bPlay').addEventListener('click', () => {
    if (!ui.C) return;
    if (!ui.playing && ui.t >= ui.C.total - 1e-6) seek(0);
    setPlaying(!ui.playing);
  });
  q('#bPrev').addEventListener('click', () => stepNav(-1));
  q('#bNext').addEventListener('click', () => stepNav(1));
  q('#speed').addEventListener('change', (e) => (ui.speed = +(e.target as HTMLSelectElement).value));
  q('#tl').addEventListener('input', (e) => {
    setPlaying(false);
    seek(+(e.target as HTMLInputElement).value);
  });
  root.querySelectorAll<HTMLInputElement>('[data-layer]').forEach((inp) =>
    inp.addEventListener('change', () => {
      const k = inp.dataset.layer as keyof Layers;
      ui.layers[k] = inp.checked;
      if (k === 'orb') q('#lgOrb').style.opacity = inp.checked ? '1' : '0.45';
      if (viewer) viewer.needs = true;
    }),
  );
  q('#steps').addEventListener('click', (e) => {
    const b = (e.target as Element).closest<HTMLElement>('.step');
    if (!b || !ui.C) return;
    setPlaying(false);
    seek(ui.C.K[+b.dataset.i!].t);
  });
  q('#factors').addEventListener('click', (e) => {
    const b = (e.target as Element).closest<HTMLButtonElement>('.opt');
    if (!b || !ui.C) return;
    ui.sel[b.dataset.f!] = +b.dataset.j!;
    b.parentElement!.querySelectorAll('.opt').forEach((x) => x.setAttribute('aria-pressed', x === b ? 'true' : 'false'));
    let C: Compiled;
    try {
      C = compiledFor(ui.sel);
    } catch (err) {
      showNotFound(t('branchBad') + String((err as Error)?.message ?? err));
      return;
    }
    if (C !== ui.C) {
      const frac = ui.t / ui.C.total;
      // branches that only change the keyframes keep the camera (easy comparison, e.g. endo/exo);
      // branches with their own atom set (e.g. acid vs base catalysis) get a freshly fitted view
      const sameSystem = C.rx.atoms === ui.C.rx.atoms;
      ui.C = C;
      loadScene(sameSystem);
      ui.t = frac * C.total;
    }
    updateFactors();
    onTime();
  });
  const onKey = (e: KeyboardEvent) => {
    if ((e.target as Element).closest?.('input,select,textarea')) return;
    if (e.key === ' ') {
      if ((e.target as Element).closest?.('button,a')) return;
      e.preventDefault();
      q('#bPlay').click();
    } else if (e.key === 'ArrowLeft') stepNav(-1);
    else if (e.key === 'ArrowRight') stepNav(1);
  };
  document.addEventListener('keydown', onKey);

  /* ---------- error report: an issue with the page location and current keyframe filled in ---------- */
  const report = q<HTMLAnchorElement>('#bReport');
  const setReport = () => {
    const kf = ui.C && ui.st ? ` · ${t('keyframeOf', { i: ui.st.near + 1, n: ui.C.K.length })}` : '';
    report.href = reportHref('chemistry-error', `${location.hash}${kf}`);
  };
  report.addEventListener('pointerdown', setReport);
  report.addEventListener('focus', setReport);

  /* ---------- PNG export ---------- */
  q('#bPng').addEventListener('click', async () => {
    if (!viewer || !ui.C || !ui.st) {
      toast(t('pngNo3d'));
      return;
    }
    viewer.apply(ui.st, ui.layers);
    viewer.render();
    const src = viewer.renderer.domElement;
    const W = src.width;
    const H = src.height;
    const k = W / (src.clientWidth || W);
    const cv = document.createElement('canvas');
    cv.width = W;
    cv.height = H;
    const ctx = cv.getContext('2d')!;
    ctx.fillStyle = '#f7f9fb';
    ctx.fillRect(0, 0, W, H);
    ctx.drawImage(src, 0, 0);
    const K = ui.C.K[ui.st.near];
    const e = entryById(s, ui.id);
    ctx.fillStyle = '#17202a';
    ctx.font = `600 ${15 * k}px ${FONT}`;
    ctx.fillText(e?.name ?? ui.id, 14 * k, 26 * k);
    ctx.fillStyle = '#5a6673';
    ctx.font = `400 ${12 * k}px ${FONT}`;
    ctx.fillText(`${t('keyframeOf', { i: ui.st.near + 1, n: ui.C.K.length })}${COLON()}${K.src.title}`, 14 * k, 46 * k);
    if (viewer.anyOrb) ctx.fillText(t('pngQual'), 14 * k, H - 14 * k);
    ctx.textAlign = 'right';
    ctx.fillText('CHEMICAL UNIVERSE', W - 14 * k, H - 14 * k);
    const fname = `${ui.id}-keyframe${ui.st.near + 1}.png`;
    const blob = await new Promise<Blob | null>((r) => cv.toBlob(r, 'image/png'));
    if (!blob) {
      toast(t('exportFail'));
      return;
    }
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = fname;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 4000);
    toast(t('exported', { f: fname }));
  });

  /* ---------- render loop (renders only when something changed) ---------- */
  let raf = 0;
  let last = performance.now();
  const loop = (now: number) => {
    const dt = Math.min(0.1, (now - last) / 1000);
    last = now;
    if (ui.playing && ui.C) {
      ui.t += dt * ui.speed;
      if (ui.t >= ui.C.total) {
        ui.t = ui.C.total;
        setPlaying(false);
      }
      onTime();
    }
    if (viewer && viewer.needs && ui.st && ui.C) {
      viewer.apply(ui.st, ui.layers);
      viewer.render();
      const m = viewer.renderer.info.memory;
      debug.memory = { geometries: m.geometries, textures: m.textures };
    }
    raf = requestAnimationFrame(loop);
  };
  setPlaying(false);
  raf = requestAnimationFrame(loop);
  void select(moduleId, reactionId);

  return {
    kind: 'reaction:' + s.id,
    update(params: string[]) {
      void select(params[0], params[1]);
    },
    destroy() {
      layout.destroy();
      cancelAnimationFrame(raf);
      document.removeEventListener('keydown', onKey);
      bar.destroy();
      viewer?.destroy();
      if (window.__CU__ === debug) delete window.__CU__;
    },
  };
}

/* ---------- resizable / collapsible side panels ---------- */
const LAYOUT_KEY = 'cu.layout';
const FOLDED = 38; // width of a collapsed side panel (px)
const MIN_SIDE = { left: 160, right: 260 };
const MIN_STAGE = 320;
interface LayoutState { lw?: number; rw?: number; lc?: boolean; rc?: boolean }

function panelLayout(grid: HTMLElement, left: HTMLElement, right: HTMLElement, gutL: HTMLElement, gutR: HTMLElement, foldL: HTMLElement, foldR: HTMLElement) {
  let st: LayoutState = {};
  try {
    st = JSON.parse(localStorage.getItem(LAYOUT_KEY) || '{}') as LayoutState;
  } catch {
    st = {};
  }
  const save = () => {
    try {
      localStorage.setItem(LAYOUT_KEY, JSON.stringify(st));
    } catch {
      /* storage unavailable: the layout simply is not remembered */
    }
  };
  const apply = () => {
    // an empty value removes the inline override, so the CSS default (and its media queries) applies
    grid.style.setProperty('--lw', st.lc ? FOLDED + 'px' : st.lw ? st.lw + 'px' : '');
    grid.style.setProperty('--rw', st.rc ? FOLDED + 'px' : st.rw ? st.rw + 'px' : '');
    left.classList.toggle('collapsed', !!st.lc);
    right.classList.toggle('collapsed', !!st.rc);
    foldL.setAttribute('aria-expanded', String(!st.lc));
    foldR.setAttribute('aria-expanded', String(!st.rc));
    foldL.title = st.lc ? t('unfoldL') : t('foldL');
    foldR.title = st.rc ? t('unfoldR') : t('foldR');
  };
  /* the widest a side panel may get while the 3D stage keeps MIN_STAGE */
  const maxFor = (side: 'left' | 'right') => {
    const cs = getComputedStyle(grid);
    const inner = grid.clientWidth - parseFloat(cs.paddingLeft) - parseFloat(cs.paddingRight) - gutL.offsetWidth - gutR.offsetWidth;
    const other = side === 'left' ? right.offsetWidth : left.offsetWidth;
    return Math.max(MIN_SIDE[side], inner - other - MIN_STAGE);
  };
  const setWidth = (side: 'left' | 'right', w: number) => {
    const v = Math.round(Math.min(Math.max(w, MIN_SIDE[side]), maxFor(side)));
    if (side === 'left') {
      st.lw = v;
      st.lc = false;
    } else {
      st.rw = v;
      st.rc = false;
    }
    apply();
  };
  const toggle = (side: 'left' | 'right') => {
    if (side === 'left') st.lc = !st.lc;
    else st.rc = !st.rc;
    apply();
    save();
  };
  const offs: (() => void)[] = [];
  const on = <K extends keyof HTMLElementEventMap>(el: HTMLElement, ev: K, fn: (e: HTMLElementEventMap[K]) => void) => {
    el.addEventListener(ev, fn);
    offs.push(() => el.removeEventListener(ev, fn));
  };
  on(foldL, 'click', () => toggle('left'));
  on(foldR, 'click', () => toggle('right'));
  for (const [gut, side, panel] of [[gutL, 'left', left], [gutR, 'right', right]] as const) {
    let x0 = 0;
    let w0 = 0;
    const sign = side === 'left' ? 1 : -1;
    on(gut, 'pointerdown', (e) => {
      if (e.button !== 0) return;
      e.preventDefault();
      x0 = e.clientX;
      // dragging a collapsed panel opens it from its folded width
      w0 = panel.classList.contains('collapsed') ? MIN_SIDE[side] : panel.offsetWidth;
      gut.setPointerCapture(e.pointerId);
      gut.classList.add('drag');
      document.body.classList.add('resizing');
    });
    on(gut, 'pointermove', (e) => {
      if (!gut.hasPointerCapture(e.pointerId)) return;
      setWidth(side, w0 + sign * (e.clientX - x0));
    });
    const end = (e: PointerEvent) => {
      if (!gut.hasPointerCapture(e.pointerId)) return;
      gut.releasePointerCapture(e.pointerId);
      gut.classList.remove('drag');
      document.body.classList.remove('resizing');
      save();
    };
    on(gut, 'pointerup', end);
    on(gut, 'pointercancel', end);
    on(gut, 'dblclick', () => {
      if (side === 'left') {
        delete st.lw;
        st.lc = false;
      } else {
        delete st.rw;
        st.rc = false;
      }
      apply();
      save();
    });
    on(gut, 'keydown', (e) => {
      const step = e.shiftKey ? 48 : 16;
      if (e.key !== 'ArrowLeft' && e.key !== 'ArrowRight') return;
      e.preventDefault();
      const cur = panel.classList.contains('collapsed') ? MIN_SIDE[side] : panel.offsetWidth;
      setWidth(side, cur + sign * (e.key === 'ArrowRight' ? step : -step));
      save();
    });
  }
  apply();
  return {
    destroy() {
      offs.forEach((f) => f());
      document.body.classList.remove('resizing');
    },
  };
}

/** review-status badge shown next to the item title */
function reviewBadge(s: Subject, module: string, id: string): string {
  const r = reviewOf(s, module, id);
  const label = r.status === 'reviewed' && r.reviewer && r.date ? t('reviewedBy', { who: r.reviewer, date: r.date }) : t(`review_${r.status}`);
  return ` <span class="rev rev-${r.status}" title="${esc(t('reviewStatus'))}${r.note ? ': ' + esc(r.note) : ''}">${esc(label)}</span>`;
}
