// Pure vector helpers shared by the engine and by reaction data builders (no DOM, no three.js).
import type { Vec3 } from './types.ts';

export const D2R = Math.PI / 180;
export const vadd = (a: Vec3, b: Vec3): Vec3 => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
export const vsub = (a: Vec3, b: Vec3): Vec3 => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
export const vmul = (a: Vec3, s: number): Vec3 => [a[0] * s, a[1] * s, a[2] * s];
export const vdot = (a: Vec3, b: Vec3): number => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
export const vcross = (a: Vec3, b: Vec3): Vec3 => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
export const vlen = (a: Vec3): number => Math.hypot(a[0], a[1], a[2]);
export const vnorm = (a: Vec3): Vec3 => {
  const l = vlen(a) || 1;
  return [a[0] / l, a[1] / l, a[2] / l];
};
export const vlerp = (a: Vec3, b: Vec3, t: number): Vec3 => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
export const lerp = (a: number, b: number, t: number): number => a + (b - a) * t;
export const clamp = (x: number, a: number, b: number): number => Math.max(a, Math.min(b, x));
/** point at distance r from p along direction d */
export const vfrom = (p: Vec3, d: Vec3, r: number): Vec3 => vadd(p, vmul(vnorm(d), r));
export const vavg = (...ps: Vec3[]): Vec3 => vmul(ps.reduce((s, p) => vadd(s, p), [0, 0, 0] as Vec3), 1 / ps.length);

/** orthonormal frame [u, v, w] with u along `u` and v as close as possible to `hint` */
export function basis(u: Vec3, hint?: Vec3): [Vec3, Vec3, Vec3] {
  const U = vnorm(u);
  let h: Vec3 = hint ?? [0, 1, 0];
  if (vlen(h) < 1e-6 || Math.abs(vdot(vnorm(h), U)) > 0.985) h = Math.abs(U[0]) < 0.9 ? [1, 0, 0] : [0, 0, 1];
  const V = vnorm(vsub(h, vmul(U, vdot(h, U))));
  return [U, V, vcross(U, V)];
}

/** three remaining tetrahedral directions at a centre whose bond to its parent points along -u */
export function tet3(u: Vec3, hint?: Vec3, roll = 0): [Vec3, Vec3, Vec3] {
  const [U, V, W] = basis(u, hint);
  const s = Math.sqrt(8 / 9);
  const out: Vec3[] = [];
  for (let k = 0; k < 3; k++) {
    const a = (roll + 120 * k) * D2R;
    out.push(vnorm(vadd(vmul(U, 1 / 3), vmul(vadd(vmul(V, Math.cos(a)), vmul(W, Math.sin(a))), s))));
  }
  return out as [Vec3, Vec3, Vec3];
}

/** unit vector making angle `ang` (deg) with `back`, in the plane of `back` and `perp` */
export function bent(back: Vec3, perp: Vec3, ang: number): Vec3 {
  const [U, V] = basis(back, perp);
  const a = ang * D2R;
  return vnorm(vadd(vmul(U, Math.cos(a)), vmul(V, Math.sin(a))));
}

/** direction at polar angle `ang` from `axis`, azimuth `az` measured from `hint` */
export function coneDir(axis: Vec3, hint: Vec3, ang: number, az: number): Vec3 {
  const [U, V, W] = basis(axis, hint);
  const a = ang * D2R;
  const z = az * D2R;
  return vnorm(vadd(vmul(U, Math.cos(a)), vmul(vadd(vmul(V, Math.cos(z)), vmul(W, Math.sin(z))), Math.sin(a))));
}

/** the one missing direction of a tetrahedral/trigonal centre: opposite the sum of unit vectors to its neighbours */
export function fill1(c: Vec3, ...nb: Vec3[]): Vec3 {
  const s = nb.reduce((acc, p) => vadd(acc, vnorm(vsub(p, c))), [0, 0, 0] as Vec3);
  return vnorm(vmul(s, -1));
}

/** the two missing tetrahedral directions of an sp3 centre with two neighbours */
export function fill2(c: Vec3, n1: Vec3, n2: Vec3): [Vec3, Vec3] {
  const e1 = vnorm(vsub(n1, c));
  const e2 = vnorm(vsub(n2, c));
  const s = vnorm(vadd(e1, e2));
  const n = vnorm(vcross(e1, e2));
  const a = 54.75 * D2R;
  return [vnorm(vadd(vmul(s, -Math.cos(a)), vmul(n, Math.sin(a)))), vnorm(vadd(vmul(s, -Math.cos(a)), vmul(n, -Math.sin(a))))];
}

/** normal of the plane through A, X, Y with sign (X-A) x (Y-A) */
export function perpDir(A: Vec3, X: Vec3, Y: Vec3): Vec3 {
  const c = vcross(vsub(X, A), vsub(Y, A));
  return vlen(c) > 1e-4 ? vnorm(c) : [0, 1, 0];
}

/** rotate v about the z axis by deg */
export const rotZ = (v: Vec3, deg: number): Vec3 => {
  const a = deg * D2R;
  const c = Math.cos(a);
  const s = Math.sin(a);
  return [v[0] * c - v[1] * s, v[0] * s + v[1] * c, v[2]];
};

/** Object.assign for position maps */
export const merge = <T extends object>(...o: T[]): T => Object.assign({}, ...o);
