// Reaction viewer page: #/<subject>/<module>/<reaction>
import type { Reaction } from '../engine/types.ts';
import { compile, rdsOf, shiftedProfile, spanOf, stateAt, timeAtEp, variantOf, type Compiled, type FrameState } from '../engine/compile.ts';
import { clamp } from '../engine/geom.ts';
import { Viewer, type Layers } from '../engine/viewer3d.ts';
import { ProfileView } from '../engine/profile.ts';
import { CycleView } from '../engine/cycle.ts';
import { entryById, isImplemented, reactionHref, type Subject } from '../registry.ts';
import { $, esc, reduceMotion, richText, toast } from '../dom.ts';
import { topbar } from './chrome.ts';
import type { Page } from '../router.ts';

const FONT = '"Segoe UI","PingFang SC","Hiragino Sans GB","Microsoft YaHei","Noto Sans CJK SC",system-ui,sans-serif';
const PLAY = '<svg viewBox="0 0 16 16"><path d="M3 1.5v13L14 8z"/></svg>播放';
const PAUSE = '<svg viewBox="0 0 16 16"><path d="M3 2h4v12H3zM9 2h4v12H9z"/></svg>暂停';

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

const SHELL = `
<div class="viewer">
  <div class="topbar-slot"></div>
  <div class="vgrid">
    <aside id="left" class="panel" aria-label="模块反应列表">
      <div class="search"><input id="q" type="search" placeholder="在本模块中搜索" aria-label="在本模块中搜索"></div>
      <nav id="list"></nav>
    </aside>
    <main id="stage" class="panel">
      <div id="gl"></div>
      <div class="ov" id="ovTitle"><h2></h2><div class="eq"></div></div>
      <div class="ov" id="ovLegend">
        <div id="lgOrb"><span class="sw" style="background:var(--ph-a)"></span>相位 +　<span class="sw" style="background:var(--ph-b)"></span>相位 −　<b>轨道为定性示意</b></div>
        <div><span class="sw" style="background:var(--faint);opacity:.5"></span>灰色圆盘：节面（nodal plane）</div>
        <div><span class="ln dash"></span>部分键 / 正在形成　<span class="ln thin"></span>正在断裂</div>
        <div><span class="ln arr"></span>弯箭头：电子流向（鱼钩箭头为单电子）</div>
        <div id="netq"></div>
      </div>
      <div class="ov" id="ovPhoto" hidden></div>
      <div class="ov" id="ovStep"></div>
      <div class="ov" id="ovHint">拖动旋转 · 滚轮缩放 · 双击复位</div>
      <div id="err" hidden><div id="errmsg"></div></div>
    </main>
    <aside id="right" class="panel" aria-label="能量剖面与说明">
      <section class="sec">
        <div class="pair" id="pair">
          <div>
            <h3>能量剖面（Energy profile）<small>点击跳转</small></h3>
            <div id="prof" class="svgbox"></div>
          </div>
          <div id="cycWrap" hidden>
            <h3>催化循环（Catalytic cycle）<small>点击跳转</small></h3>
            <div id="cyc" class="svgbox"></div>
          </div>
        </div>
        <p class="note">纵轴只表示自由能的定性相对高低，不代表具体数值；切换因素后，虚线为默认条件下的曲线。</p>
      </section>
      <section class="sec">
        <h3>分步说明（Steps）<small id="stepcount"></small></h3>
        <ol id="steps"></ol>
      </section>
      <section class="sec">
        <h3>影响因素（Factors）<small>切换后更新能量图与结论</small></h3>
        <div id="factors"></div>
        <div id="concl" aria-live="polite"></div>
      </section>
      <section class="sec">
        <h3>说明与争议（Notes）</h3>
        <ul id="caveats"></ul>
      </section>
    </aside>
    <footer id="ctrl" class="panel">
      <div class="grpc">
        <button class="btn" id="bPrev" title="上一关键帧（←）"><svg viewBox="0 0 16 16"><path d="M3 2h2v12H3zM14 2v12L6 8z"/></svg>上一步</button>
        <button class="btn primary" id="bPlay" title="播放 / 暂停（空格）"></button>
        <button class="btn" id="bNext" title="下一关键帧（→）">下一步<svg viewBox="0 0 16 16"><path d="M11 2h2v12h-2zM2 2v12l8-6z"/></svg></button>
        <select id="speed" aria-label="播放速度">
          <option value="0.25">0.25×</option><option value="0.5">0.5×</option><option value="1" selected>1×</option><option value="1.5">1.5×</option><option value="2">2×</option><option value="4">4×</option>
        </select>
      </div>
      <div class="tl">
        <div class="track"><div class="ticks" id="ticks"></div><input type="range" id="tl" min="0" max="1" step="0.01" value="0" aria-label="时间轴"></div>
        <span id="tlab"></span>
      </div>
      <div class="layers" role="group" aria-label="图层">
        <span class="lt">图层</span>
        <label class="chip"><input type="checkbox" data-layer="orb" checked>轨道</label>
        <label class="chip"><input type="checkbox" data-layer="arrows" checked>弯箭头</label>
        <label class="chip"><input type="checkbox" data-layer="charges" checked>电荷</label>
        <label class="chip"><input type="checkbox" data-layer="lp" checked>孤对电子</label>
        <label class="chip"><input type="checkbox" data-layer="labels" checked>原子标签</label>
      </div>
      <button class="btn" id="bPng"><svg viewBox="0 0 16 16"><path d="M7 1h2v7l2.5-2.5L13 7l-5 5-5-5 1.5-1.5L7 8zM2 13h12v2H2z"/></svg>导出 PNG</button>
    </footer>
  </div>
</div>`;

export function reactionPage(root: HTMLElement, s: Subject, moduleId: string, reactionId: string): Page {
  root.innerHTML = SHELL;
  const q = <T extends Element = HTMLElement>(sel: string) => $<T>(root, sel);
  const bar = topbar(s);
  q('.topbar-slot').replaceWith(bar.el);

  let viewer: Viewer | null = null;
  try {
    viewer = new Viewer(q('#gl'));
  } catch (err) {
    q('#errmsg').textContent = '无法创建 WebGL 渲染器，3D 视图不可用（其余内容仍可查看）。' + String((err as Error)?.message ?? err);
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

  /* ---------- left list ---------- */
  const buildList = () => {
    const filter = (q('#q') as HTMLInputElement).value.trim().toLowerCase().replace(/\s+/g, '');
    const match = (name: string, id: string, code: string) => !filter || (name + id + code).toLowerCase().replace(/\s+/g, '').includes(filter);
    const moduleId = ui.module;
    const own = s.catalog.filter((e) => e.module === moduleId);
    const xl = s.catalog.filter((e) => e.module !== moduleId && e.crossLinks.includes(moduleId));
    const item = (e: (typeof own)[number]) => {
      if (!match(e.name, e.id, e.code)) return '';
      const inner = `<span class="no">${esc(e.code)}</span><span class="nm">${esc(e.name)}</span>`;
      if (!isImplemented(s, e)) return `<span class="item" title="尚未实现">${inner}<span class="badge">待添加</span></span>`;
      const cur = e.module === moduleId && e.id === ui.id;
      return `<a class="item" href="${reactionHref(s, e)}"${cur ? ' aria-current="page"' : ''}>${inner}</a>`;
    };
    const mz = s.modules.find((m) => m.id === moduleId)?.zh ?? moduleId;
    let h = `<div class="mhd">${esc(mz)}</div>` + own.map(item).join('');
    const xs = xl.map(item).join('');
    if (xs) h += `<div class="mhd">其他模块中的相关反应</div>` + xs;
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
    q('#netq').textContent = '体系总电荷：' + (nq === 0 ? '0' : (nq > 0 ? '+' : '−') + Math.abs(nq)) + '（每帧守恒）';
    const tl = q<HTMLInputElement>('#tl');
    tl.max = String(C.total);
    tl.step = String(C.total / 400);
    q('#ticks').innerHTML = C.K.map((k) => `<i style="left:${((k.t / C.total) * 100).toFixed(2)}%"></i>`).join('');
    q('#steps').innerHTML = C.K.map(
      (k, i) =>
        `<li><button class="step" data-i="${i}"><span class="sn">${i + 1}</span><span>${esc(k.src.title)}${k.src.ts && !k.src.title.includes('‡') ? ' ‡' : ''}</span></button><div class="sd" hidden><p>${richText(k.src.text)}</p>${k.src.orb ? `<p class="orbt"><b>轨道相互作用（定性示意）</b>${richText(k.src.orb)}</p>` : ''}${k.src.photo ? `<p class="orbt" style="border-left-color:#7a4cc2"><b>光激发</b>${richText(k.src.photo)}</p>` : ''}</div></li>`,
    ).join('');
    q('#stepcount').textContent = `${C.K.length} 个关键帧`;
    ui.lastNear = -1;
    if (viewer) {
      try {
        viewer.load(C, keepView);
      } catch (err) {
        q('#errmsg').textContent = '3D 场景加载失败：' + String((err as Error)?.message ?? err);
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
    if (Math.abs(d) < 0.015) head = '决速步能垒与默认条件基本相同（定性）。';
    else if (d > 0.3) head = '决速步能垒显著高于默认条件（定性），在该条件下这一机理很难进行。';
    else if (d > 0) head = '决速步能垒高于默认条件（定性），反应变慢。';
    else head = '决速步能垒低于默认条件（定性），反应变快。';
    const rb = rdsOf(base);
    const rc = rdsOf(cur);
    if (rb !== rc && rc >= 0) head += ` 决速步变为 ${cur[rc].label}。`;
    const v = variantOf(rx, ui.sel);
    const vOpt = rx.variantFactor ? rx.factors.find((f) => f.id === rx.variantFactor) : undefined;
    let h = `<p class="head">结论：${esc(head)}</p>`;
    if (v && vOpt) h += `<p class="note" style="margin:0 0 6px">动画已切换到分支路径：${esc(vOpt.options.find((o) => o.variant === v)?.label ?? v)}</p>`;
    h += `<ul>${ev.lines.map((l) => `<li><b>${esc(l.f)}</b>：${richText(l.t)}</li>`).join('')}</ul>`;
    const jumps = [...new Set(ev.jumps)];
    if (jumps.length) {
      h += `<div class="jumps">${jumps
        .map((j) => {
          const e = entryById(s, j);
          if (!e) return '';
          const ok = isImplemented(s, e);
          return ok
            ? `<a class="btn jump" href="${reactionHref(s, e)}">机理改变 → 查看 ${esc(e.name)}</a>`
            : `<button class="btn jump" disabled>机理改变 → ${esc(e.name)}（待添加）</button>`;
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
    const e = s.catalog.find((x) => x.module === mod && x.id === id);
    ui.id = id;
    ui.module = mod;
    debug.ready = false;
    debug.id = id;
    bar.setCurrent(mod, e ? e.name : id);
    buildList();
    if (!e || !isImplemented(s, e)) {
      setPlaying(false);
      viewer?.clear();
      ui.C = null;
      q('#ovTitle h2').textContent = e ? e.name : id;
      q('#ovTitle .eq').textContent = '';
      showNotFound(e ? '这个反应已列入目录，但尚未实现（待添加）。' : '目录中没有这个反应。');
      ['#steps', '#factors', '#concl', '#caveats', '#prof', '#ovStep'].forEach((sel) => (q(sel).innerHTML = ''));
      cyc.draw(undefined);
      q('#cycWrap').hidden = true;
      return;
    }
    let rx: Reaction;
    try {
      rx = await s.loaders[`${mod}/${id}`]();
    } catch (err) {
      showNotFound('反应数据加载失败：' + String((err as Error)?.message ?? err));
      return;
    }
    if (token !== ui.token) return;
    if (viewer) q('#err').hidden = true;
    ui.rx = rx;
    ui.cache.clear();
    ui.sel = {};
    rx.factors.forEach((F) => (ui.sel[F.id] = F.def ?? 0));
    try {
      ui.C = compiledFor(ui.sel);
    } catch (err) {
      showNotFound('反应数据有误：' + String((err as Error)?.message ?? err));
      return;
    }
    ui.t = 0;
    document.title = `${e.name} · CHEMICAL UNIVERSE`;
    q('#ovTitle h2').innerHTML = `${esc(e.name)} <span class="badge">${esc(e.code)}</span>${e.disputed !== 'no' ? ' <span class="disp">存在争议</span>' : ''}`;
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
    q('#tlab').textContent = `关键帧 ${st.near + 1}/${C.K.length}`;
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
    q('#bPlay').innerHTML = p ? PAUSE : PLAY;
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
      showNotFound('分支路径数据有误：' + String((err as Error)?.message ?? err));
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

  /* ---------- PNG export ---------- */
  q('#bPng').addEventListener('click', async () => {
    if (!viewer || !ui.C || !ui.st) {
      toast('3D 视图不可用，无法导出');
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
    ctx.fillText(`关键帧 ${ui.st.near + 1}/${ui.C.K.length}：${K.src.title}`, 14 * k, 46 * k);
    if (viewer.anyOrb) ctx.fillText('轨道为定性示意（蓝 / 橙 = 两种相位）', 14 * k, H - 14 * k);
    ctx.textAlign = 'right';
    ctx.fillText('CHEMICAL UNIVERSE', W - 14 * k, H - 14 * k);
    const fname = `${ui.id}-keyframe${ui.st.near + 1}.png`;
    const blob = await new Promise<Blob | null>((r) => cv.toBlob(r, 'image/png'));
    if (!blob) {
      toast('导出失败');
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
    toast('已导出 ' + fname);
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
      cancelAnimationFrame(raf);
      document.removeEventListener('keydown', onKey);
      bar.destroy();
      viewer?.destroy();
      if (window.__CU__ === debug) delete window.__CU__;
    },
  };
}
