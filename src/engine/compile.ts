// Keyframe compilation and interpolation. Pure logic shared by the viewer and the validation script.
import type { Keyframe, LpDef, LpMode, NoteDef, ProfilePoint, Reaction, FactorResult, Vec3 } from './types.ts';
import { clamp, coneDir, lerp, perpDir, vadd, vcross, vdot, vlen, vlerp, vmul, vnorm, vsub, D2R } from './geom.ts';

export interface CompiledFrame {
  src: Keyframe;
  pos: Vec3[];
  bo: number[];
  lp: number[];
  lpS: LpDef[];
  ar: number[];
  ob: number[];
  q: Record<string, string>;
  notes: Record<string, NoteDef>;
  ep: number;
  dur: number;
  t: number;
}

export interface Compiled {
  rx: Reaction;
  variant: string;
  idx: Record<string, number>;
  bidx: Record<string, number>;
  lpIdx: Record<string, number>;
  K: CompiledFrame[];
  total: number;
  qKeys: string[];
  noteIds: string[];
  centroid: (pos: Vec3[], name: string) => Vec3;
}

export interface FrameState {
  i: number;
  f: number;
  a: CompiledFrame;
  b: CompiledFrame;
  t: number;
  near: number;
  pos: Vec3[];
  bo: number[];
  bo0: number[];
  bt: number[];
  lp: number[];
  ar: number[];
  ob: number[];
  ep: number;
}

/** eased progress within a segment, holding briefly at each keyframe */
export const ease = (s: number): number => {
  const h = 0.12;
  const u = clamp((s - h) / (1 - 2 * h), 0, 1);
  return u * u * (3 - 2 * u);
};

/** formal charge of a label: "+", "−", "2+", "•−" ... ; partial charges (δ) and radical dots count 0 */
export function formalOf(s?: string): number {
  if (!s || /δ/.test(s)) return 0;
  const t = s.replace(/•/g, '');
  if (!t) return 0;
  const m = t.replace('−', '-').match(/^(\d*)([+-])$/);
  if (!m) return 0;
  return (m[1] ? +m[1] : 1) * (m[2] === '+' ? 1 : -1);
}

export function variantOf(rx: Reaction, sel: Record<string, number>): string {
  if (!rx.variantFactor) return '';
  const F = rx.factors.find((f) => f.id === rx.variantFactor);
  if (!F) return '';
  const j = sel[F.id] ?? F.def ?? 0;
  return F.options[j]?.variant ?? '';
}

export function variantKeys(rx: Reaction): string[] {
  if (!rx.variantFactor) return [''];
  const F = rx.factors.find((f) => f.id === rx.variantFactor);
  return F ? F.options.map((o) => o.variant ?? '') : [''];
}

/** merge a variant (keyframe array or partial body) into the reaction */
export function resolveVariant(rx0: Reaction, variant: string): Reaction {
  if (!variant) return rx0;
  const V = rx0.variants?.[variant];
  if (!V) throw new Error(`缺少变体 ${variant}`);
  if (Array.isArray(V)) return { ...rx0, keyframes: V };
  return { ...rx0, ...V } as Reaction;
}

export function compile(rx0: Reaction, variant = ''): Compiled {
  const rx = resolveVariant(rx0, variant);
  const idx: Record<string, number> = {};
  rx.atoms.forEach((a, i) => {
    if (idx[a.id] !== undefined) throw new Error(`原子 id 重复：${a.id}`);
    idx[a.id] = i;
  });
  const bidx: Record<string, number> = {};
  rx.bonds.forEach((b, i) => {
    if (!(b.a in idx) || !(b.b in idx)) throw new Error(`键 ${b.a}-${b.b} 的原子不存在`);
    bidx[b.a + '-' + b.b] = i;
    bidx[b.b + '-' + b.a] = i;
  });
  const lpIdx: Record<string, number> = {};
  rx.lps.forEach((l, i) => {
    if (!(l.atom in idx)) throw new Error(`孤对电子 ${l.id} 的原子不存在`);
    lpIdx[l.id] = i;
  });
  const arIds = new Set(rx.arrows.map((a) => a.id));
  const obIds = new Set(rx.orbitals.map((o) => o.id));
  const K: CompiledFrame[] = [];
  let prev: CompiledFrame | null = null;
  rx.keyframes.forEach((kf, k) => {
    const pos: (Vec3 | null)[] = prev ? prev.pos.map((p) => [...p] as Vec3) : new Array(rx.atoms.length).fill(null);
    for (const id in kf.pos ?? {}) {
      if (!(id in idx)) throw new Error(`关键帧 ${k + 1}：未知原子 ${id}`);
      pos[idx[id]] = [...kf.pos![id]] as Vec3;
    }
    pos.forEach((p, i) => {
      if (!p || p.some((v) => !isFinite(v))) throw new Error(`关键帧 ${k + 1}：原子 ${rx.atoms[i].id} 缺少坐标`);
    });
    const bo = prev ? prev.bo.slice() : rx.bonds.map((b) => b.o);
    for (const key in kf.bonds ?? {}) {
      const j = bidx[key];
      if (j === undefined) throw new Error(`关键帧 ${k + 1}：未定义的键 ${key}`);
      bo[j] = kf.bonds![key];
    }
    const lp = prev ? prev.lp.slice() : rx.lps.map((l) => l.on ?? 1);
    for (const id in kf.lp ?? {}) {
      if (!(id in lpIdx)) throw new Error(`关键帧 ${k + 1}：未知孤对 ${id}`);
      lp[lpIdx[id]] = kf.lp![id];
    }
    const lpS = prev ? prev.lpS.slice() : rx.lps.slice();
    for (const id in kf.lpSpec ?? {}) {
      const j = lpIdx[id];
      if (j === undefined) throw new Error(`关键帧 ${k + 1}：未知孤对 ${id}`);
      const b = rx.lps[j];
      lpS[j] = { id: b.id, atom: b.atom, e: b.e, ...(kf.lpSpec![id] as LpMode) } as LpDef;
    }
    (kf.arrows ?? []).forEach((id) => {
      if (!arIds.has(id)) throw new Error(`关键帧 ${k + 1}：未知箭头 ${id}`);
    });
    (kf.orbs ?? []).forEach((id) => {
      if (!obIds.has(id)) throw new Error(`关键帧 ${k + 1}：未知轨道 ${id}`);
    });
    const notes: Record<string, NoteDef> = {};
    (kf.notes ?? []).forEach((n) => {
      notes[n.id] = n;
    });
    const fr: CompiledFrame = {
      src: kf,
      pos: pos as Vec3[],
      bo,
      lp,
      lpS,
      ar: rx.arrows.map((a) => ((kf.arrows ?? []).includes(a.id) ? 1 : 0)),
      ob: rx.orbitals.map((o) => ((kf.orbs ?? []).includes(o.id) ? 1 : 0)),
      q: { ...(kf.q ?? {}) },
      notes,
      ep: kf.ep,
      dur: kf.dur ?? 2.6,
      t: 0,
    };
    K.push(fr);
    prev = fr;
  });
  let t = 0;
  K.forEach((k, i) => {
    k.t = t;
    if (i < K.length - 1) t += k.dur;
  });
  const qKeys = [...new Set(K.flatMap((k) => Object.keys(k.q)))];
  qKeys.forEach((q) => {
    if (q[0] === '@') {
      if (!rx.centers?.[q.slice(1)]) throw new Error(`未定义的中心 ${q}`);
    } else if (!(q in idx)) throw new Error(`电荷标签指向未知原子 ${q}`);
  });
  const noteIds = [...new Set(K.flatMap((k) => Object.keys(k.notes)))];
  const centroid = (p: Vec3[], name: string): Vec3 => {
    const L = rx.centers![name];
    let s: Vec3 = [0, 0, 0];
    L.forEach((id) => {
      s = vadd(s, p[idx[id]]);
    });
    return vmul(s, 1 / L.length);
  };
  return { rx, variant, idx, bidx, lpIdx, K, total: t, qKeys, noteIds, centroid };
}

export function stateAt(C: Compiled, t: number): FrameState {
  const K = C.K;
  t = clamp(t, 0, C.total);
  let i = 0;
  while (i < K.length - 2 && t >= K[i + 1].t) i++;
  const a = K[i];
  const b = K[i + 1] ?? a;
  const f = b === a ? 0 : ease((t - a.t) / a.dur);
  return {
    i,
    f,
    a,
    b,
    t,
    near: b === a ? i : f < 0.5 ? i : i + 1,
    pos: a.pos.map((p, j) => vlerp(p, b.pos[j], f)),
    bo: a.bo.map((o, j) => lerp(o, b.bo[j], f)),
    bo0: a.bo,
    bt: a.bo.map((o, j) => (f > 0.001 && f < 0.999 ? Math.sign(b.bo[j] - o) : 0)),
    lp: a.lp.map((o, j) => lerp(o, b.lp[j], f)),
    ar: a.ar.map((o, j) => lerp(o, b.ar[j], f)),
    ob: a.ob.map((o, j) => lerp(o, b.ob[j], f)),
    ep: lerp(a.ep, b.ep, f),
  };
}

export type PosFn = (id: string) => Vec3;

export function lpDir(lp: LpDef, P: PosFn): Vec3 {
  const A = P(lp.atom);
  const m = lp as LpMode;
  if ('dir' in m) return vnorm(m.dir);
  if ('toward' in m) return vnorm(vsub(P(m.toward), A));
  if ('perp' in m) return perpDir(A, P(m.perp[0]), P(m.perp[1]));
  if ('opp' in m) {
    let s: Vec3 = [0, 0, 0];
    m.opp.forEach((id) => {
      s = vadd(s, vnorm(vsub(P(id), A)));
    });
    return vlen(s) > 1e-3 ? vnorm(vmul(s, -1)) : [0, 1, 0];
  }
  if ('tet' in m) {
    const e1 = vnorm(vsub(P(m.tet[0]), A));
    const e2 = vnorm(vsub(P(m.tet[1]), A));
    const s = vnorm(vadd(e1, e2));
    const n = vnorm(vcross(e1, e2));
    const a = 54.75 * D2R;
    return vnorm(vadd(vmul(s, -Math.cos(a)), vmul(n, (m.k ? -1 : 1) * Math.sin(a))));
  }
  if ('away' in m) {
    const u = vnorm(vsub(A, P(m.away)));
    let hint: Vec3 = m.hint ?? [0, 1, 0];
    if (m.ref) {
      const r = vsub(P(m.ref), A);
      const rp = vsub(r, vmul(u, vdot(r, u)));
      if (vlen(rp) > 0.05) hint = rp;
    }
    return coneDir(u, hint, m.ang ?? 0, m.az ?? 0);
  }
  return [0, 1, 0];
}

/** lone-pair direction in the current frame (interpolated when its definition changes) */
export function lpDirSt(st: FrameState, j: number, P: PosFn): Vec3 {
  const da = lpDir(st.a.lpS[j], P);
  if (st.f <= 0 || st.a.lpS[j] === st.b.lpS[j]) return da;
  const db = lpDir(st.b.lpS[j], P);
  if (st.f >= 1) return db;
  const m = vlerp(da, db, st.f);
  return vlen(m) > 1e-3 ? vnorm(m) : da;
}

/* ---------- energy profile ---------- */

/** zero-slope cubic Hermite through the points, so every given point is a stationary point */
export function Ecurve(pts: ProfilePoint[], x: number): number {
  if (x <= pts[0].x) return pts[0].E;
  for (let i = 0; i < pts.length - 1; i++) {
    const a = pts[i];
    const b = pts[i + 1];
    if (x <= b.x) {
      const s = (x - a.x) / (b.x - a.x);
      return a.E + (b.E - a.E) * s * s * (3 - 2 * s);
    }
  }
  return pts[pts.length - 1].E;
}

/** rate-determining TS by the energetic-span idea: largest rise from the lowest earlier point */
export function rdsOf(pts: ProfilePoint[]): number {
  let best = -1;
  let bi = -1;
  pts.forEach((p, i) => {
    if (p.type !== 'TS') return;
    let mn = Infinity;
    for (let j = 0; j < i; j++) mn = Math.min(mn, pts[j].E);
    if (p.E - mn > best) {
      best = p.E - mn;
      bi = i;
    }
  });
  return bi;
}

export function spanOf(pts: ProfilePoint[]): number {
  const i = rdsOf(pts);
  if (i < 0) return 0;
  let mn = Infinity;
  for (let j = 0; j < i; j++) mn = Math.min(mn, pts[j].E);
  return pts[i].E - mn;
}

export function evalFactors(rx: Reaction, sel: Record<string, number>): FactorResult {
  if (rx.evalFactors) return rx.evalFactors(sel);
  const dE: Record<string, number> = {};
  const lines: { f: string; t: string }[] = [];
  const jumps: string[] = [];
  rx.factors.forEach((F) => {
    const o = F.options[sel[F.id] ?? F.def ?? 0];
    for (const k in o.dE ?? {}) dE[k] = (dE[k] ?? 0) + o.dE![k];
    if (o.text) lines.push({ f: F.label.replace(/\s*[（(].*$/, ''), t: o.text });
    if (o.jump) jumps.push(o.jump);
  });
  return { dE, lines, jumps };
}

/** profile points after factor shifts; each TS is kept above its neighbours */
export function shiftedProfile(rx: Reaction, sel: Record<string, number>): { base: ProfilePoint[]; cur: ProfilePoint[]; ev: FactorResult } {
  const ev = evalFactors(rx, sel);
  const base = rx.profile.points.map((p) => ({ ...p }));
  const cur = rx.profile.points.map((p) => ({ ...p, E: p.E + (ev.dE[p.id] ?? 0) }));
  cur.forEach((p, i) => {
    if (p.type === 'TS') {
      const m = Math.max(cur[i - 1]?.E ?? -9, cur[i + 1]?.E ?? -9);
      if (p.E < m + 0.05) p.E = m + 0.05;
    }
  });
  return { base, cur, ev };
}

/** time at which the profile marker reaches x (inverse of the eased keyframe mapping) */
export function timeAtEp(C: Compiled, x: number, snap: boolean): number {
  const K = C.K;
  if (snap) {
    let bi = 0;
    let bd = 9;
    K.forEach((k, i) => {
      const d = Math.abs(k.ep - x);
      if (d < bd) {
        bd = d;
        bi = i;
      }
    });
    return K[bi].t;
  }
  for (let i = 0; i < K.length - 1; i++) {
    const a = K[i].ep;
    const b = K[i + 1].ep;
    if (x >= a && x <= b && b > a) {
      const f = (x - a) / (b - a);
      let lo = 0;
      let hi = 1;
      for (let n = 0; n < 30; n++) {
        const m = (lo + hi) / 2;
        if (ease(m) < f) lo = m;
        else hi = m;
      }
      return K[i].t + hi * K[i].dur;
    }
  }
  return x <= K[0].ep ? 0 : C.total;
}
