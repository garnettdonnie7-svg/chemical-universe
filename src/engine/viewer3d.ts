// three.js scene for one reaction: atoms, bonds (continuous bond-order changes), lone pairs,
// qualitative orbital lobes and node planes, curved arrows, charge/radical labels and notes.
import * as THREE from 'three';
import type { Compiled, FrameState, PosFn } from './compile.ts';
import { lpDirSt } from './compile.ts';
import { basis, clamp, vadd, vcross, vdot, vfrom, vlen, vlerp, vmul, vnorm, vsub } from './geom.ts';
import type { Vec3 } from './types.ts';

export interface Layers {
  orb: boolean;
  arrows: boolean;
  charges: boolean;
  lp: boolean;
  labels: boolean;
}

/* CPK colours (Jmol convention, a few tuned for a light background); r = drawn radius */
export const ELEMENTS: Record<string, { c: number; r: number }> = {
  H: { c: 0xf3f3f3, r: 0.25 }, D: { c: 0xf1edc8, r: 0.25 }, B: { c: 0xffb5b5, r: 0.36 }, C: { c: 0x4b4f55, r: 0.36 }, N: { c: 0x3050f8, r: 0.35 },
  O: { c: 0xee2a24, r: 0.34 }, F: { c: 0x90e050, r: 0.32 }, Si: { c: 0xf0c8a0, r: 0.46 }, P: { c: 0xff8000, r: 0.44 }, S: { c: 0xe6cf2e, r: 0.44 },
  Cl: { c: 0x1fc01f, r: 0.42 }, Br: { c: 0xa62929, r: 0.46 }, I: { c: 0x940094, r: 0.52 }, Al: { c: 0xbfa6a6, r: 0.48 }, Fe: { c: 0xe06633, r: 0.5 },
  Cu: { c: 0xc88033, r: 0.5 }, Hg: { c: 0xb8b8d0, r: 0.56 }, Pd: { c: 0x006985, r: 0.55 }, Na: { c: 0xab5cf2, r: 0.5 }, Li: { c: 0xcc80ff, r: 0.45 },
  Mg: { c: 0x8aff00, r: 0.48 }, Zn: { c: 0x7d80b0, r: 0.5 }, Rh: { c: 0x0a7d8c, r: 0.55 }, Ru: { c: 0x248f8f, r: 0.55 }, Os: { c: 0x266696, r: 0.55 },
  Ti: { c: 0xbfc2c7, r: 0.5 }, Sn: { c: 0x668080, r: 0.55 }, K: { c: 0x8f40d4, r: 0.55 }, Se: { c: 0xffa100, r: 0.46 }, Cr: { c: 0x8a99c7, r: 0.5 }, Mn: { c: 0x9c7ac7, r: 0.5 },
};
export const PHASE_A = 0x2f6fde;
export const PHASE_B = 0xe0812a;
const ARROW = 0xc8372d;
const FONT = '"Segoe UI","PingFang SC","Hiragino Sans GB","Microsoft YaHei","Noto Sans CJK SC",system-ui,sans-serif';

type Style = 'atom' | 'neg' | 'pos' | 'rad' | 'note';
const STY: Record<Style, { c: string; halo?: string; bg?: string; bd?: string; h: number; w: number }> = {
  atom: { c: '#18212b', halo: 'rgba(255,255,255,0.95)', h: 0.3, w: 600 },
  neg: { c: '#c0282d', halo: 'rgba(255,255,255,0.95)', h: 0.5, w: 700 },
  pos: { c: '#1f58c4', halo: 'rgba(255,255,255,0.95)', h: 0.5, w: 700 },
  rad: { c: '#6a3d9a', halo: 'rgba(255,255,255,0.95)', h: 0.5, w: 700 },
  note: { c: '#18212b', bg: 'rgba(255,255,255,0.92)', bd: '#9aa6b2', h: 0.34, w: 600 },
};
export const chargeStyle = (t: string): Style => (/[−-]/.test(t) ? 'neg' : /\+/.test(t) ? 'pos' : 'rad');

const _Y = new THREE.Vector3(0, 1, 0);
const _Z = new THREE.Vector3(0, 0, 1);
const _v = new THREE.Vector3();
const V3 = (a: Vec3) => new THREE.Vector3(a[0], a[1], a[2]);

interface Line { mat: THREE.MeshPhongMaterial; solid: THREE.Mesh; dashes: THREE.Mesh[] }
interface LpObj { mat: THREE.MeshBasicMaterial; d: [THREE.Mesh, THREE.Mesh] }
interface OrbObj { group: THREE.Group; lobes: { m: THREE.Mesh; mat: THREE.MeshPhongMaterial; l: Compiled['rx']['orbitals'][number]['lobes'][number] }[]; nodes: { d: THREE.Mesh; r: THREE.Mesh; mat: THREE.MeshBasicMaterial; rmat: THREE.MeshBasicMaterial; n: NonNullable<Compiled['rx']['orbitals'][number]['nodes']>[number] }[] }
interface ArrowObj { mat: THREE.MeshPhongMaterial; tube: THREE.Mesh; head: THREE.Mesh }

class Orbit {
  target = new THREE.Vector3();
  theta = 0;
  phi = 1.2;
  dist = 12;
  private home: { t: Vec3; theta: number; phi: number; dist: number } | null = null;
  private ptrs = new Map<number, { x: number; y: number }>();
  private cam: THREE.PerspectiveCamera;
  private onChange: () => void;
  constructor(cam: THREE.PerspectiveCamera, dom: HTMLElement, onChange: () => void) {
    this.cam = cam;
    this.onChange = onChange;
    dom.addEventListener('pointerdown', (e) => {
      try { dom.setPointerCapture(e.pointerId); } catch { /* ignore */ }
      this.ptrs.set(e.pointerId, { x: e.clientX, y: e.clientY });
    });
    dom.addEventListener('pointermove', (e) => {
      const p = this.ptrs.get(e.pointerId);
      if (!p) return;
      if (this.ptrs.size === 1) {
        this.theta -= (e.clientX - p.x) * 0.009;
        this.phi = clamp(this.phi - (e.clientY - p.y) * 0.009, 0.05, Math.PI - 0.05);
        p.x = e.clientX;
        p.y = e.clientY;
      } else {
        const v = [...this.ptrs.values()];
        const d0 = Math.hypot(v[0].x - v[1].x, v[0].y - v[1].y);
        p.x = e.clientX;
        p.y = e.clientY;
        const d1 = Math.hypot(v[0].x - v[1].x, v[0].y - v[1].y);
        if (d0 > 0 && d1 > 0) this.dist = clamp((this.dist * d0) / d1, 4, 80);
      }
      this.apply();
    });
    const up = (e: PointerEvent) => this.ptrs.delete(e.pointerId);
    dom.addEventListener('pointerup', up);
    dom.addEventListener('pointercancel', up);
    dom.addEventListener('wheel', (e) => {
      e.preventDefault();
      this.dist = clamp(this.dist * Math.exp(e.deltaY * 0.0012), 4, 80);
      this.apply();
    }, { passive: false });
    dom.addEventListener('dblclick', () => this.reset());
    // keyboard (when the canvas has focus): arrows rotate, + / − zoom, 0 or Home resets the view.
    // The keys are consumed here so the page-level arrow keys (previous / next keyframe) do not fire.
    dom.addEventListener('keydown', (e) => {
      const k = e.key;
      if (k === 'ArrowLeft' || k === 'ArrowRight') this.theta += k === 'ArrowLeft' ? 0.12 : -0.12;
      else if (k === 'ArrowUp' || k === 'ArrowDown') this.phi = clamp(this.phi + (k === 'ArrowUp' ? -0.12 : 0.12), 0.05, Math.PI - 0.05);
      else if (k === '+' || k === '=') this.dist = clamp(this.dist / 1.12, 4, 80);
      else if (k === '-' || k === '_') this.dist = clamp(this.dist * 1.12, 4, 80);
      else if (k === '0' || k === 'Home') {
        e.preventDefault();
        e.stopPropagation();
        this.reset();
        return;
      } else return;
      e.preventDefault();
      e.stopPropagation();
      this.apply();
    });
  }
  setHome(v: { target: Vec3; dir: Vec3; dist: number }) {
    const d = vnorm(v.dir);
    this.home = { t: v.target, theta: Math.atan2(d[0], d[2]), phi: Math.acos(clamp(d[1], -1, 1)), dist: v.dist };
    this.reset();
  }
  reset() {
    if (!this.home) return;
    const h = this.home;
    this.target.set(h.t[0], h.t[1], h.t[2]);
    this.theta = h.theta;
    this.phi = h.phi;
    this.dist = h.dist;
    this.apply();
  }
  apply() {
    const s = Math.sin(this.phi);
    const t = this.target;
    this.cam.position.set(t.x + this.dist * s * Math.sin(this.theta), t.y + this.dist * Math.cos(this.phi), t.z + this.dist * s * Math.cos(this.theta));
    this.cam.lookAt(t);
    this.onChange();
  }
}

function placeCyl(m: THREE.Mesh, p: Vec3, q: Vec3, r: number) {
  const d = vsub(q, p);
  const L = vlen(d);
  if (L < 1e-4) {
    m.visible = false;
    return;
  }
  m.visible = true;
  m.position.set((p[0] + q[0]) / 2, (p[1] + q[1]) / 2, (p[2] + q[2]) / 2);
  _v.set(d[0] / L, d[1] / L, d[2] / L);
  m.quaternion.setFromUnitVectors(_Y, _v);
  m.scale.set(r, L, r);
}

export class Viewer {
  readonly renderer: THREE.WebGLRenderer;
  private scene = new THREE.Scene();
  readonly camera = new THREE.PerspectiveCamera(38, 1, 0.1, 300);
  private root = new THREE.Group();
  private G;
  private orbit: Orbit;
  needs = true;
  anyOrb = false;
  private C: Compiled | null = null;
  private st: FrameState | null = null;
  private tex = new Map<string, { tex: THREE.CanvasTexture; aspect: number; h: number }>();
  private atomMat = new Map<string, THREE.MeshPhongMaterial>();
  private ro: ResizeObserver;
  private atomMeshes: THREE.Mesh[] = [];
  private bondObjs: Line[][] = [];
  private lpObjs: LpObj[] = [];
  private orbObjs: OrbObj[] = [];
  private arrowObjs: ArrowObj[] = [];
  private atomLabels: (THREE.Sprite | null)[] = [];
  private qSpr: Record<string, [THREE.Sprite, THREE.Sprite]> = {};
  private noteSpr: Record<string, [THREE.Sprite, THREE.Sprite]> = {};

  private host: HTMLElement;
  constructor(host: HTMLElement) {
    this.host = host;
    this.renderer = new THREE.WebGLRenderer({ antialias: true, preserveDrawingBuffer: true });
    this.renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    this.renderer.setClearColor(0xf7f9fb, 1);
    host.appendChild(this.renderer.domElement);
    this.scene.add(this.camera);
    this.scene.add(new THREE.HemisphereLight(0xffffff, 0xd6dce4, 1.6));
    const dl = new THREE.DirectionalLight(0xffffff, 1.6);
    dl.position.set(3, 4, 6);
    this.camera.add(dl);
    this.scene.add(this.root);
    const lobePts: THREE.Vector2[] = [];
    for (let i = 0; i <= 28; i++) {
      const t = i / 28;
      lobePts.push(new THREE.Vector2(Math.pow(t, 0.55) * Math.pow(1 - t, 0.45), t));
    }
    const head = new THREE.ConeGeometry(0.13, 0.34, 18, 1, false, 0, Math.PI * 2);
    head.translate(0, 0.17, 0);
    const half = new THREE.ConeGeometry(0.15, 0.36, 18, 1, false, 0, Math.PI);
    half.translate(0, 0.18, 0);
    this.G = {
      sphere: new THREE.SphereGeometry(1, 32, 22),
      cyl: new THREE.CylinderGeometry(1, 1, 1, 14, 1),
      lobe: new THREE.LatheGeometry(lobePts, 28),
      disk: new THREE.CircleGeometry(1, 48),
      ring: new THREE.RingGeometry(0.97, 1, 64),
      dot: new THREE.SphereGeometry(0.062, 12, 8),
      head,
      half,
    };
    this.orbit = new Orbit(this.camera, this.renderer.domElement, () => (this.needs = true));
    this.ro = new ResizeObserver(() => this.resize());
    this.ro.observe(host);
    this.resize();
  }

  resize() {
    const w = this.host.clientWidth || 1;
    const h = this.host.clientHeight || 1;
    this.renderer.setSize(w, h, false);
    this.camera.aspect = w / h;
    this.camera.updateProjectionMatrix();
    this.needs = true;
  }

  /* ---------- text sprites ---------- */
  private texFor(text: string, style: Style) {
    const key = style + '\u0001' + text;
    let t = this.tex.get(key);
    if (t) return t;
    const S = STY[style];
    const fs = 64;
    const cv = document.createElement('canvas');
    const ctx = cv.getContext('2d')!;
    const font = `${S.w} ${fs}px ${FONT}`;
    ctx.font = font;
    const tw = ctx.measureText(text).width;
    const pad = S.bg ? 22 : 14;
    cv.width = Math.ceil(tw + pad * 2);
    cv.height = fs + (S.bg ? 30 : 22);
    ctx.font = font;
    ctx.textAlign = 'center';
    ctx.textBaseline = 'middle';
    const cx = cv.width / 2;
    const cy = cv.height / 2 + 3;
    if (S.bg) {
      const r = 14;
      const w = cv.width - 4;
      const h = cv.height - 4;
      ctx.beginPath();
      ctx.moveTo(2 + r, 2);
      ctx.arcTo(2 + w, 2, 2 + w, 2 + h, r);
      ctx.arcTo(2 + w, 2 + h, 2, 2 + h, r);
      ctx.arcTo(2, 2 + h, 2, 2, r);
      ctx.arcTo(2, 2, 2 + w, 2, r);
      ctx.closePath();
      ctx.fillStyle = S.bg;
      ctx.fill();
      ctx.lineWidth = 3;
      ctx.strokeStyle = S.bd!;
      ctx.stroke();
    }
    if (S.halo) {
      ctx.lineJoin = 'round';
      ctx.lineWidth = 14;
      ctx.strokeStyle = S.halo;
      ctx.strokeText(text, cx, cy);
    }
    ctx.fillStyle = S.c;
    ctx.fillText(text, cx, cy);
    const tex = new THREE.CanvasTexture(cv);
    tex.minFilter = THREE.LinearFilter;
    tex.generateMipmaps = false;
    tex.colorSpace = THREE.SRGBColorSpace;
    t = { tex, aspect: cv.width / cv.height, h: (S.h * cv.height) / fs };
    this.tex.set(key, t);
    return t;
  }
  private makeSprite() {
    const s = new THREE.Sprite(new THREE.SpriteMaterial({ transparent: true, depthTest: false, depthWrite: false }));
    s.renderOrder = 10;
    s.visible = false;
    this.root.add(s);
    return s;
  }
  private setText(s: THREE.Sprite, text: string, style: Style) {
    const k = style + '|' + text;
    if (s.userData.k === k) return;
    const t = this.texFor(text, style);
    (s.material as THREE.SpriteMaterial).map = t.tex;
    s.material.needsUpdate = true;
    s.scale.set(t.h * t.aspect, t.h, 1);
    s.userData.k = k;
  }
  private spr(S: THREE.Sprite, txt: string, op: number, pos: Vec3, style: Style) {
    if (!txt || op < 0.02) {
      S.visible = false;
      return;
    }
    this.setText(S, txt, style);
    S.material.opacity = op;
    S.position.set(pos[0], pos[1], pos[2]);
    S.visible = true;
  }
  private fade(pair: [THREE.Sprite, THREE.Sprite], ta: string, tb: string, f: number, pos: Vec3, show: boolean, styleOf: (t: string) => Style) {
    const [A, B] = pair;
    if (!show) {
      A.visible = B.visible = false;
      return;
    }
    if (ta === tb) {
      this.spr(A, ta, 1, pos, styleOf(ta));
      B.visible = false;
    } else {
      this.spr(A, ta, 1 - f, pos, styleOf(ta));
      this.spr(B, tb, f, pos, styleOf(tb));
    }
  }

  /** release everything owned by the previous reaction (geometries, materials, textures) */
  clear() {
    const all: THREE.Object3D[] = [];
    this.root.traverse((o) => {
      if (o !== this.root) all.push(o);
    });
    all.forEach((o) => {
      const m = o as THREE.Mesh;
      const mat = m.material as THREE.Material | undefined;
      if (mat && !mat.userData.shared) mat.dispose();
      if (m.geometry && m.geometry.userData.own) m.geometry.dispose();
    });
    while (this.root.children.length) this.root.remove(this.root.children[0]);
    this.tex.forEach((t) => t.tex.dispose());
    this.tex.clear();
    this.C = null;
    this.st = null;
  }

  private makeLine(): Line {
    const mat = new THREE.MeshPhongMaterial({ color: 0x9ea7b1, shininess: 40, transparent: true });
    const solid = new THREE.Mesh(this.G.cyl, mat);
    this.root.add(solid);
    const dashes: THREE.Mesh[] = [];
    for (let i = 0; i < 5; i++) {
      const d = new THREE.Mesh(this.G.cyl, mat);
      this.root.add(d);
      dashes.push(d);
    }
    return { mat, solid, dashes };
  }
  private setLine(L: Line, p: Vec3 | null, q: Vec3 | null, mode: 'off' | 'solid' | 'dash', r = 0, op = 1) {
    if (mode === 'off' || !p || !q) {
      L.solid.visible = false;
      L.dashes.forEach((d) => (d.visible = false));
      return;
    }
    L.mat.opacity = op;
    if (mode === 'solid') {
      placeCyl(L.solid, p, q, r);
      L.dashes.forEach((d) => (d.visible = false));
    } else {
      L.solid.visible = false;
      const n = L.dashes.length;
      for (let i = 0; i < n; i++) placeCyl(L.dashes[i], vlerp(p, q, (i + 0.22) / n), vlerp(p, q, (i + 0.78) / n), r);
    }
  }
  private getAtomMat(el: string) {
    let m = this.atomMat.get(el);
    if (!m) {
      m = new THREE.MeshPhongMaterial({ color: (ELEMENTS[el] ?? { c: 0xff1493 }).c, shininess: 70, specular: 0x2a2a2a });
      m.userData.shared = true;
      this.atomMat.set(el, m);
    }
    return m;
  }

  load(C: Compiled, keepView = false) {
    this.clear();
    this.C = C;
    const rx = C.rx;
    const G = this.G;
    this.atomMeshes = rx.atoms.map((a) => {
      const m = new THREE.Mesh(G.sphere, this.getAtomMat(a.el));
      m.scale.setScalar((ELEMENTS[a.el] ?? { r: 0.4 }).r);
      this.root.add(m);
      return m;
    });
    this.bondObjs = rx.bonds.map(() => [0, 1, 2].map(() => this.makeLine()));
    this.lpObjs = rx.lps.map(() => {
      const mat = new THREE.MeshBasicMaterial({ color: 0x26313c, transparent: true });
      const d: [THREE.Mesh, THREE.Mesh] = [new THREE.Mesh(G.dot, mat), new THREE.Mesh(G.dot, mat)];
      this.root.add(d[0], d[1]);
      return { mat, d };
    });
    this.orbObjs = rx.orbitals.map((o) => {
      const group = new THREE.Group();
      this.root.add(group);
      const lobes = o.lobes.map((l) => {
        const mat = new THREE.MeshPhongMaterial({ color: l.ph > 0 ? PHASE_A : PHASE_B, transparent: true, opacity: 0.45, depthWrite: false, side: THREE.DoubleSide, shininess: 30 });
        const m = new THREE.Mesh(l.between ? G.sphere : G.lobe, mat);
        m.renderOrder = 2;
        group.add(m);
        return { m, mat, l };
      });
      const nodes = (o.nodes ?? []).map((n) => {
        const mat = new THREE.MeshBasicMaterial({ color: 0x56616d, transparent: true, opacity: 0.14, side: THREE.DoubleSide, depthWrite: false });
        const rmat = new THREE.MeshBasicMaterial({ color: 0x56616d, transparent: true, opacity: 0.6, side: THREE.DoubleSide, depthWrite: false });
        const d = new THREE.Mesh(G.disk, mat);
        const r = new THREE.Mesh(G.ring, rmat);
        d.renderOrder = 1;
        r.renderOrder = 1;
        group.add(d, r);
        return { d, r, mat, rmat, n };
      });
      return { group, lobes, nodes };
    });
    this.arrowObjs = rx.arrows.map((a) => {
      const mat = new THREE.MeshPhongMaterial({ color: ARROW, transparent: true, side: THREE.DoubleSide, shininess: 20 });
      const tube = new THREE.Mesh(new THREE.BufferGeometry(), mat);
      tube.geometry.userData.own = true;
      const head = new THREE.Mesh(a.half ? G.half : G.head, mat);
      tube.renderOrder = 3;
      head.renderOrder = 3;
      this.root.add(tube, head);
      return { mat, tube, head };
    });
    this.atomLabels = rx.atoms.map((a) => {
      const txt = a.lab !== undefined ? a.lab : a.el === 'H' ? '' : a.el;
      if (!txt) return null;
      const s = this.makeSprite();
      this.setText(s, txt, 'atom');
      return s;
    });
    this.qSpr = {};
    C.qKeys.forEach((k) => (this.qSpr[k] = [this.makeSprite(), this.makeSprite()]));
    this.noteSpr = {};
    C.noteIds.forEach((k) => (this.noteSpr[k] = [this.makeSprite(), this.makeSprite()]));
    if (!keepView) this.orbit.setHome(this.fitView(C));
    this.needs = true;
  }

  /**
   * Default view: the data's viewing direction, re-centred on the projected extent of every atom
   * in every keyframe, at the smallest distance that keeps all of them inside the stage (leaving
   * room for the corner overlays). The data's `view.target` / `view.dist` are only a starting point.
   */
  private fitView(C: Compiled): { target: Vec3; dir: Vec3; dist: number } {
    const v = C.rx.view;
    const d = vnorm(v.dir);
    let right = vcross(vmul(d, -1), [0, 1, 0]);
    if (vlen(right) < 1e-3) right = [1, 0, 0];
    right = vnorm(right);
    const up = vcross(right, vmul(d, -1));
    const vf = Math.tan(((this.camera.fov / 2) * Math.PI) / 180);
    const hf = vf * this.camera.aspect;
    const M = 0.7; // atom radius + label margin
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    C.K.forEach((k) =>
      k.pos.forEach((p) => {
        const o = vsub(p, v.target);
        const x = vdot(o, right);
        const y = vdot(o, up);
        x0 = Math.min(x0, x); x1 = Math.max(x1, x);
        y0 = Math.min(y0, y); y1 = Math.max(y1, y);
      }),
    );
    // shift slightly down so the title / legend overlays at the top do not cover atoms
    const target = vadd(vadd(v.target, vmul(right, (x0 + x1) / 2)), vmul(up, (y0 + y1) / 2 + 0.06 * (y1 - y0)));
    let need = 6;
    C.K.forEach((k) =>
      k.pos.forEach((p) => {
        const o = vsub(p, target);
        const z = vdot(o, d);
        need = Math.max(need, z + (Math.abs(vdot(o, right)) + M) / (hf * 0.92), z + (Math.abs(vdot(o, up)) + M) / (vf * 0.78));
      }),
    );
    return { target, dir: v.dir, dist: Math.min(need, 70) };
  }

  private endPt(e: { lp?: string; bond?: [string, string]; atom?: string; t?: number; off?: Vec3 }, P: PosFn, R: (id: string) => number, from: Vec3 | null): Vec3 {
    const C = this.C!;
    if (e.lp !== undefined) {
      const j = C.lpIdx[e.lp];
      const lp = C.rx.lps[j];
      const A = P(lp.atom);
      return vadd(vfrom(A, lpDirSt(this.st!, j, P), R(lp.atom) + 0.3), e.off ?? [0, 0, 0]);
    }
    if (e.bond) {
      const p = vlerp(P(e.bond[0]), P(e.bond[1]), e.t ?? 0.5);
      return e.off ? vadd(p, e.off) : p;
    }
    if (e.atom !== undefined) {
      const A = P(e.atom);
      if (e.off) return vadd(A, e.off);
      if (from) return vfrom(A, vsub(from, A), R(e.atom) + 0.1);
      return A;
    }
    return [0, 0, 0];
  }

  apply(st: FrameState, L: Layers) {
    const C = this.C;
    if (!C) return;
    this.st = st;
    const rx = C.rx;
    const cam = this.camera;
    cam.updateMatrixWorld();
    const vv = new THREE.Vector3();
    cam.getWorldDirection(vv);
    const vd: Vec3 = [vv.x, vv.y, vv.z];
    const rt = new THREE.Vector3().setFromMatrixColumn(cam.matrixWorld, 0);
    const uq = new THREE.Vector3().setFromMatrixColumn(cam.matrixWorld, 1);
    const RU: Vec3 = [rt.x + uq.x, rt.y + uq.y, rt.z + uq.z];
    const P: PosFn = (id) => (id[0] === '@' ? C.centroid(st.pos, id.slice(1)) : st.pos[C.idx[id]]);
    const R = (id: string) => (id[0] === '@' ? 0 : (ELEMENTS[rx.atoms[C.idx[id]].el] ?? { r: 0.4 }).r);
    st.pos.forEach((p, i) => this.atomMeshes[i].position.set(p[0], p[1], p[2]));

    /* bonds: integer part solid; forming / partial bonds dashed; bonds breaking from an integer order thin out */
    rx.bonds.forEach((b, j) => {
      const lines = this.bondObjs[j];
      const pa = P(b.a);
      const pb = P(b.b);
      const o = st.bo[j];
      const o0 = st.bo0[j];
      const tr = st.bt[j];
      let full = Math.floor(o + 1e-3);
      let frac = o - full;
      if (frac < 0.03) frac = 0;
      if (frac > 0.97) {
        full++;
        frac = 0;
      }
      const d = vnorm(vsub(pb, pa));
      let perp: Vec3;
      if (b.ref) {
        let w = vsub(P(b.ref), vlerp(pa, pb, 0.5));
        w = vsub(w, vmul(d, vdot(w, d)));
        perp = vlen(w) > 1e-3 ? vnorm(w) : basis(d)[1];
      } else {
        const w = vcross(d, vd);
        perp = vlen(w) > 1e-3 ? vnorm(w) : basis(d)[1];
      }
      const offs = [0, b.ref ? 0.25 : 0.2, b.ref ? -0.25 : -0.2];
      for (let k = 0; k < 3; k++) {
        const base = k === 0 ? 0.085 : 0.06;
        let mode: 'off' | 'solid' | 'dash' = 'off';
        let r = base;
        let op = 1;
        if (k < full) mode = 'solid';
        else if (k === full && frac > 0) {
          const brk = tr < 0;
          const fromInt = Math.abs(o0 - Math.round(o0)) < 1e-3;
          if (brk && fromInt) {
            mode = 'solid';
            r = base * (0.3 + 0.7 * frac);
            op = 0.55 + 0.45 * frac;
          } else {
            mode = 'dash';
            r = base * (brk ? 0.45 + 0.55 * frac : 0.9);
            op = 0.45 + 0.55 * frac;
          }
        }
        if (mode === 'off') {
          this.setLine(lines[k], null, null, 'off');
          continue;
        }
        let p = pa;
        let q = pb;
        if (k > 0) {
          const off = vmul(perp, offs[k]);
          p = vadd(pa, off);
          q = vadd(pb, off);
          if (b.ref) {
            const p2 = vlerp(p, q, 0.17);
            const q2 = vlerp(p, q, 0.83);
            p = p2;
            q = q2;
          }
        }
        this.setLine(lines[k], p, q, mode, r, op);
      }
    });

    /* lone pairs (two dots kept perpendicular to the view) and single electrons */
    rx.lps.forEach((lp, j) => {
      const obj = this.lpObjs[j];
      const o = st.lp[j] * (L.lp ? 1 : 0);
      if (o < 0.02) {
        obj.d[0].visible = obj.d[1].visible = false;
        return;
      }
      const A = P(lp.atom);
      const d = lpDirSt(st, j, P);
      const c = vfrom(A, d, R(lp.atom) + 0.2);
      let off = vcross(d, vd);
      off = vlen(off) > 1e-3 ? vmul(vnorm(off), 0.1) : vmul(basis(d)[1], 0.1);
      obj.mat.opacity = o;
      if (lp.e === 1) {
        obj.d[0].position.set(c[0], c[1], c[2]);
        obj.d[0].visible = true;
        obj.d[1].visible = false;
      } else {
        const p1 = vadd(c, off);
        const p2 = vsub(c, off);
        obj.d[0].position.set(p1[0], p1[1], p1[2]);
        obj.d[1].position.set(p2[0], p2[1], p2[2]);
        obj.d[0].visible = obj.d[1].visible = true;
      }
    });

    /* orbitals (qualitative) */
    let anyOrb = false;
    rx.orbitals.forEach((_o, j) => {
      const obj = this.orbObjs[j];
      const op = st.ob[j] * (L.orb ? 1 : 0);
      obj.group.visible = op > 0.02;
      if (!obj.group.visible) return;
      anyOrb = true;
      obj.lobes.forEach(({ m, mat, l }) => {
        mat.opacity = 0.46 * op;
        if (l.between) {
          const a = P(l.between[0]);
          const b = P(l.between[1]);
          const c = vlerp(a, b, 0.5);
          const Ln = vlen(vsub(b, a));
          m.position.set(c[0], c[1], c[2]);
          const u = vnorm(vsub(b, a));
          _v.set(u[0], u[1], u[2]);
          m.quaternion.setFromUnitVectors(_Y, _v);
          m.scale.set(l.w / 2, Ln * 0.62, l.w / 2);
          return;
        }
        const A = P(l.at!);
        let d: Vec3 = [0, 1, 0];
        if (l.dir) d = vnorm(l.dir);
        else if (l.perp) {
          const c = vcross(vsub(P(l.perp[0]), A), vsub(P(l.perp[1]), A));
          d = vlen(c) > 1e-4 ? vnorm(c) : [0, 1, 0];
        } else if (l.par) d = vnorm(vsub(P(l.par[1]), P(l.par[0])));
        else if (l.toward) d = vnorm(vsub(P(l.toward), A));
        else if (l.away) d = vnorm(vsub(A, P(l.away)));
        m.position.set(A[0], A[1], A[2]);
        _v.set(d[0], d[1], d[2]);
        m.quaternion.setFromUnitVectors(_Y, _v);
        m.scale.set(l.w || 0.6, l.len || 1, l.w || 0.6);
      });
      obj.nodes.forEach(({ d, r, mat, rmat, n }) => {
        let c: Vec3;
        let nv: Vec3;
        if (n.between) {
          const a = P(n.between[0]);
          const b = P(n.between[1]);
          c = vlerp(a, b, n.f ?? 0.5);
          nv = vnorm(vsub(b, a));
        } else {
          c = P(n.at!);
          nv = vnorm(n.normal!);
        }
        _v.set(nv[0], nv[1], nv[2]);
        const qn = new THREE.Quaternion().setFromUnitVectors(_Z, _v);
        [d, r].forEach((m) => {
          m.position.set(c[0], c[1], c[2]);
          m.quaternion.copy(qn);
          m.scale.setScalar(n.r ?? 0.75);
        });
        mat.opacity = 0.13 * op;
        rmat.opacity = 0.55 * op;
      });
    });
    this.anyOrb = anyOrb;

    /* curved arrows: cubic Bezier tube + cone head; fish-hook = half cone */
    rx.arrows.forEach((a, j) => {
      const obj = this.arrowObjs[j];
      const op = st.ar[j] * (L.arrows ? 1 : 0);
      if (op < 0.02) {
        obj.tube.visible = obj.head.visible = false;
        return;
      }
      const p0 = this.endPt(a.from, P, R, null);
      let p1: Vec3;
      if (a.to.atom !== undefined && !a.to.off && a.from.bond && a.from.bond.includes(a.to.atom)) {
        // bond -> one of its own atoms: end on that atom's outer side (where the new lone pair sits)
        const At = P(a.to.atom);
        const o = P(a.from.bond[0] === a.to.atom ? a.from.bond[1] : a.from.bond[0]);
        const out = vnorm(vsub(At, o));
        let sd = a.side ? vsub(a.side, vmul(out, vdot(a.side, out))) : vcross(out, vd);
        sd = vlen(sd) > 1e-3 ? vnorm(sd) : basis(out)[1];
        p1 = vfrom(At, vadd(out, vmul(sd, 0.9)), R(a.to.atom) + 0.2);
      } else p1 = this.endPt(a.to, P, R, p0);
      const ch = vsub(p1, p0);
      const Ln = vlen(ch);
      if (Ln < 0.2) {
        obj.tube.visible = obj.head.visible = false;
        return;
      }
      const u = vmul(ch, 1 / Ln);
      let s = a.side ? vsub(a.side, vmul(u, vdot(a.side, u))) : vcross(u, vd);
      s = vlen(s) > 1e-3 ? vnorm(s) : basis(u)[1];
      const bend = (a.bend ?? clamp(0.38 * Ln, 0.35, 1.1)) * 1.33;
      const c1 = vadd(vadd(p0, vmul(ch, 0.22)), vmul(s, bend));
      const c2 = vadd(vadd(p0, vmul(ch, 0.78)), vmul(s, bend));
      const pts = new THREE.CubicBezierCurve3(V3(p0), V3(c1), V3(c2), V3(p1)).getSpacedPoints(48);
      const HL = a.half ? 0.36 : 0.34;
      let acc = 0;
      let k = pts.length - 1;
      while (k > 1) {
        acc += pts[k].distanceTo(pts[k - 1]);
        if (acc >= HL) break;
        k--;
      }
      const body = pts.slice(0, Math.max(k, 2));
      const base = body[body.length - 1];
      const tan = V3(p1).sub(base).normalize();
      obj.tube.geometry.dispose();
      obj.tube.geometry = new THREE.TubeGeometry(new THREE.CatmullRomCurve3(body), Math.max(12, body.length * 2), 0.042, 8, false);
      obj.tube.geometry.userData.own = true;
      obj.head.position.copy(base);
      const X = new THREE.Vector3(s[0], s[1], s[2]);
      X.sub(tan.clone().multiplyScalar(X.dot(tan)));
      if (X.lengthSq() < 1e-8) X.set(1, 0, 0);
      X.normalize();
      const Zb = new THREE.Vector3().crossVectors(X, tan);
      obj.head.quaternion.setFromRotationMatrix(new THREE.Matrix4().makeBasis(X, tan, Zb));
      obj.mat.opacity = op;
      obj.tube.visible = obj.head.visible = true;
    });

    /* atom labels, charges, notes */
    rx.atoms.forEach((a, i) => {
      const s = this.atomLabels[i];
      if (!s) return;
      s.visible = L.labels;
      if (!L.labels) return;
      const p = vsub(st.pos[i], vmul(vd, (ELEMENTS[a.el] ?? { r: 0.4 }).r));
      s.position.set(p[0], p[1], p[2]);
    });
    C.qKeys.forEach((key) => {
      const pos = key[0] === '@' ? P(key) : vadd(P(key), vmul(RU, R(key) * 0.72 + 0.2));
      this.fade(this.qSpr[key], st.a.q[key] ?? '', st.b.q[key] ?? '', st.f, pos, L.charges, chargeStyle);
    });
    C.noteIds.forEach((id) => {
      const na = st.a.notes[id];
      const nb = st.b.notes[id];
      const spec = na ?? nb;
      const pos = vadd(P(spec.at), spec.off ?? [0, 0, 0]);
      this.fade(this.noteSpr[id], na ? na.text : '', nb ? nb.text : '', st.f, pos, true, () => 'note');
    });
  }

  render() {
    this.renderer.render(this.scene, this.camera);
    this.needs = false;
  }

  /** free the GL context and all resources (leaving the viewer page) */
  destroy() {
    this.clear();
    this.ro.disconnect();
    Object.values(this.G).forEach((g) => g.dispose());
    this.atomMat.forEach((m) => m.dispose());
    this.renderer.dispose();
    this.renderer.forceContextLoss();
    this.renderer.domElement.remove();
  }
}
