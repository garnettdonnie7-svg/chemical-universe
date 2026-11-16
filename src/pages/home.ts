// Home: dark starfield, one planet per registered subject.
import { SUBJECTS, isImplemented } from '../registry.ts';
import { esc, reduceMotion } from '../dom.ts';
import { searchBox } from '../search.ts';
import type { Page } from '../router.ts';

export function homePage(root: HTMLElement): Page {
  const el = document.createElement('div');
  el.className = 'home';
  el.innerHTML = `<canvas class="stars" aria-hidden="true"></canvas>
    <div class="title"><h1>CHEMICAL UNIVERSE</h1><p>化学可视化 · 从轨道理解反应</p></div>
    <nav class="planets" aria-label="学科">${SUBJECTS.map((s) => {
      const done = s.catalog.filter((e) => isImplemented(s, e)).length;
      return `<a class="planet" href="#/${esc(s.id)}" data-subject="${esc(s.id)}"><span class="orb" style="background:radial-gradient(circle at 34% 30%, ${s.colors[0]}, ${s.colors[1]} 72%)"></span><span class="pn">${esc(s.zh)}</span><span class="pe">${esc(s.en)}</span><span class="pp">已完成 ${done} / ${s.catalog.length}</span></a>`;
    }).join('')}</nav>
    <div class="foot">个人学习用 · 机理按主流教材，轨道与能量均为定性示意</div>`;
  el.appendChild(searchBox());
  root.appendChild(el);
  document.title = 'CHEMICAL UNIVERSE';

  const cv = el.querySelector('canvas')!;
  const ctx = cv.getContext('2d');
  // deterministic pseudo-random stars so the static (reduced-motion) frame is stable
  let seed = 7;
  const rnd = () => ((seed = (seed * 16807) % 2147483647) / 2147483647);
  const stars = Array.from({ length: 260 }, () => ({ x: rnd(), y: rnd(), r: 0.3 + rnd() * 1.3, p: rnd() * Math.PI * 2, s: 0.4 + rnd() * 1.2, d: 0.004 + rnd() * 0.01 }));
  let W = 0;
  let H = 0;
  const resize = () => {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    W = el.clientWidth;
    H = el.clientHeight;
    cv.width = Math.round(W * dpr);
    cv.height = Math.round(H * dpr);
    ctx?.setTransform(dpr, 0, 0, dpr, 0, 0);
  };
  const draw = (t: number) => {
    if (!ctx) return;
    ctx.clearRect(0, 0, W, H);
    for (const st of stars) {
      const tw = 0.55 + 0.45 * Math.sin(st.p + t * 0.001 * st.s);
      const x = ((st.x + t * 0.00001 * st.d * 100) % 1) * W;
      ctx.globalAlpha = tw;
      ctx.fillStyle = '#dfe9ff';
      ctx.beginPath();
      ctx.arc(x, st.y * H, st.r, 0, Math.PI * 2);
      ctx.fill();
    }
    ctx.globalAlpha = 1;
  };
  resize();
  const ro = new ResizeObserver(() => {
    resize();
    draw(performance.now());
  });
  ro.observe(el);
  let raf = 0;
  if (reduceMotion()) draw(0);
  else {
    const loop = (t: number) => {
      draw(t);
      raf = requestAnimationFrame(loop);
    };
    raf = requestAnimationFrame(loop);
  }
  return {
    kind: 'home',
    destroy() {
      cancelAnimationFrame(raf);
      ro.disconnect();
      el.remove();
    },
  };
}
