// Structural validation of reaction data (run by `npm run validate`).
// It checks bookkeeping only; mechanism, stereochemistry and orbital phases still need human review.
import type { Reaction } from './types.ts';
import { compile, formalOf, variantKeys } from './compile.ts';

/** valence electrons for formal-charge bookkeeping; metals are deliberately absent (skipped) */
export const VALENCE: Record<string, number> = { H: 1, D: 1, B: 3, C: 4, N: 5, O: 6, F: 7, Si: 4, P: 5, S: 6, Cl: 7, Br: 7, I: 7, Al: 3 };
const SECOND_ROW = new Set(['B', 'C', 'N', 'O', 'F']);

export interface CatalogRef {
  id: string;
  module: string;
}

export function validateReaction(rx: Reaction, opts: { module: string; file: string; catalog: CatalogRef[] }): string[] {
  const out: string[] = [];
  const err = (m: string) => out.push(`${opts.module}/${opts.file}: ${m}`);
  const catIds = new Map(opts.catalog.map((c) => [c.id, c.module]));

  // required fields
  const req: (keyof Reaction)[] = ['id', 'module', 'equation', 'netCharge', 'view', 'atoms', 'bonds', 'lps', 'orbitals', 'arrows', 'keyframes', 'profile', 'factors', 'caveats'];
  req.forEach((k) => {
    if (rx[k] === undefined || rx[k] === null) err(`缺少必填字段 ${String(k)}`);
  });
  if (rx.id !== opts.file) err(`id "${rx.id}" 与文件名不一致`);
  if (rx.module !== opts.module) err(`module "${rx.module}" 与目录不一致`);
  if (catIds.get(rx.id) !== opts.module) err(`目录 docs/catalog.md 中找不到 ${opts.module}/${rx.id}`);
  if (!rx.factors || rx.factors.length < 2 || rx.factors.length > 4) err(`影响因素应为 2–4 个，实际 ${rx.factors?.length}`);

  // factors: jumps and variants resolve
  const keys = variantKeys(rx);
  rx.factors?.forEach((F) => {
    if (!F.options.length) err(`因素 ${F.id} 没有选项`);
    F.options.forEach((o) => {
      if (o.jump && !catIds.has(o.jump)) err(`因素 ${F.id} 的跳转目标 ${o.jump} 不在目录中`);
      if (o.variant && !rx.variants?.[o.variant]) err(`因素 ${F.id} 引用了不存在的变体 ${o.variant}`);
    });
  });

  for (const v of keys) {
    const tag = v ? `[${v}] ` : '';
    let C;
    try {
      C = compile(rx, v);
    } catch (e) {
      err(tag + (e as Error).message);
      continue;
    }
    const R = C.rx;
    const K = C.K;
    const atomEl = new Map(R.atoms.map((a) => [a.id, a.el]));
    const centerAtoms = new Set(Object.values(R.centers ?? {}).flat());
    // a bond drawn toward a named centre ("@name") needs that centre (otherwise the renderer throws)
    R.bonds.forEach((b) => {
      if (b.ref?.startsWith('@') && b.ref !== '@center' && !(R.centers ?? {})[b.ref.slice(1)]) err(tag + `键 ${b.a}-${b.b} 的 ref ${b.ref} 没有对应的 centers.${b.ref.slice(1)}`);
    });

    if (K.length < 2) err(tag + '关键帧少于 2 个');
    if (K[0]?.ep !== 0 || K[K.length - 1]?.ep !== 1) err(tag + '第一帧 ep 应为 0，最后一帧 ep 应为 1');
    K.forEach((k, i) => {
      if (i && k.ep < K[i - 1].ep) err(tag + `关键帧 ${i + 1} 的 ep 小于上一帧`);
      if (!k.src.title || !k.src.text) err(tag + `关键帧 ${i + 1} 缺少标题或说明`);
    });
    if (!R.keyframes.some((k) => k.orbs?.length && k.orb)) err(tag + '没有任何关键帧同时给出轨道和轨道说明');
    const usedArrows = new Set(R.keyframes.flatMap((k) => k.arrows ?? []));
    if (!usedArrows.size) err(tag + '没有任何弯箭头');

    // curved arrows: from lone pair or bond, to atom or bond
    R.arrows.forEach((a) => {
      const fromKinds = [a.from.lp !== undefined, a.from.bond !== undefined].filter(Boolean).length;
      const toKinds = [a.to.atom !== undefined, a.to.bond !== undefined].filter(Boolean).length;
      if (fromKinds !== 1) err(tag + `箭头 ${a.id} 的起点必须是孤对电子或键`);
      if (toKinds !== 1) err(tag + `箭头 ${a.id} 的终点必须是原子或键`);
      if (a.from.lp !== undefined && !(a.from.lp in C.lpIdx)) err(tag + `箭头 ${a.id} 的起点孤对 ${a.from.lp} 不存在`);
      [a.from.bond, a.to.bond].forEach((b) => {
        if (b && !(b[0] in C.idx && b[1] in C.idx)) err(tag + `箭头 ${a.id} 引用了不存在的原子`);
      });
      if (a.to.atom !== undefined && !(a.to.atom in C.idx)) err(tag + `箭头 ${a.id} 的终点原子不存在`);
      // a two-electron (full) arrow cannot start from a single electron; a fish-hook may start from a
      // single electron or move one electron of a lone pair (e.g. homolysis / SET-type steps)
      if (!a.half && a.from.lp !== undefined) {
        const lp = R.lps[C.lpIdx[a.from.lp]];
        if (lp && lp.e === 1) err(tag + `双电子箭头 ${a.id} 不能从单电子出发（应改用鱼钩箭头）`);
      }
    });
    R.orbitals.forEach((o) =>
      o.lobes.forEach((l) => {
        [l.at, l.toward, l.away, ...(l.between ?? []), ...(l.par ?? []), ...(l.perp ?? [])].forEach((id) => {
          if (id && id[0] !== '@' && !(id in C.idx)) err(tag + `轨道 ${o.id} 引用了不存在的原子 ${id}`);
        });
      }),
    );

    // stable frames: charge conservation, formal charges, octets, radicals
    K.forEach((k, ki) => {
      if (k.src.ts) return;
      const fn = `关键帧 ${ki + 1}`;
      let tot = 0;
      for (const key in k.q) tot += formalOf(k.q[key]);
      if (tot !== R.netCharge) err(tag + `${fn}：形式电荷合计 ${tot}，应为 ${R.netCharge}`);
      const exc = k.src.exceptions ?? {};
      const radDeclared = new Set(k.src.radicals ?? []);
      const radFound = new Set<string>();
      R.atoms.forEach((a) => {
        const v = VALENCE[a.el];
        let bs = 0;
        let dative = 0;
        let frac = false;
        R.bonds.forEach((b, j) => {
          if (b.a !== a.id && b.b !== a.id) return;
          const o = k.bo[j];
          if (Math.abs(o - Math.round(o)) > 1e-6) frac = true;
          if (b.dative) {
            if (b.dative === a.id && o > 0.5) dative++;
            else if (b.dative !== a.id) bs += o;
          } else bs += o;
        });
        let lp2 = 0;
        let rad = 0;
        R.lps.forEach((l, j) => {
          if (l.atom !== a.id) return;
          const o = k.lp[j];
          if (o >= 0.99) {
            if (l.e === 1) rad++;
            else lp2++;
          } else if (o > 0.01) frac = true;
        });
        if (rad) radFound.add(a.id);
        if (v === undefined) return;
        if (frac) {
          if (!centerAtoms.has(a.id)) err(tag + `${fn}：${a.id} 处于分数键/分数孤对状态，但不属于任何离域中心（centers）`);
          return;
        }
        const fc = v - 2 * (lp2 + dative) - rad - bs;
        const dec = formalOf(k.q[a.id]);
        if (fc !== dec) err(tag + `${fn}：${a.id} 计算形式电荷 ${fc}，标注 ${dec}`);
        const ne = 2 * bs + 2 * (lp2 + dative) + rad;
        if (a.el === 'H' || a.el === 'D') {
          if (ne !== 2) err(tag + `${fn}：${a.id} 价电子数 ${ne}（应为 2）`);
        } else if (SECOND_ROW.has(a.el)) {
          const e = exc[a.id];
          const ok = ne === 8 || (ne === 6 && (e === 'carbocation' || e === 'carbene' || e === 'electron-deficient')) || (ne === 7 && e === 'radical');
          if (!ok) err(tag + `${fn}：${a.id} 价电子数 ${ne}，不满足八隅体且未标注例外`);
        }
      });
      const a1 = [...radFound].sort().join(',');
      const a2 = [...radDeclared].sort().join(',');
      if (a1 !== a2) err(tag + `${fn}：未成对电子所在原子 [${a1}] 与标注的自由基 [${a2}] 不一致`);
      for (const id in exc) {
        if (exc[id] === 'radical' && !radFound.has(id)) err(tag + `${fn}：${id} 标注为自由基但没有单电子`);
      }
    });

    // energy profile: alternating minima/maxima, TS count = elementary steps, intermediates = steps - 1
    const pts = R.profile.points;
    if (pts[0]?.type !== 'R' || pts[pts.length - 1]?.type !== 'P') err(tag + '能量图应以反应物开始、产物结束');
    pts.forEach((p, i) => {
      if (i && p.x <= pts[i - 1].x) err(tag + `能量图点 ${p.id} 的 x 不递增`);
      const shouldTS = i % 2 === 1;
      if ((p.type === 'TS') !== shouldTS) err(tag + `能量图点 ${p.id} 应与相邻点交替出现极小/极大`);
      if (p.type === 'TS') {
        if (p.E <= pts[i - 1].E || p.E <= pts[i + 1]?.E) err(tag + `过渡态 ${p.id} 不高于相邻点`);
      }
    });
    const nTS = pts.filter((p) => p.type === 'TS').length;
    const nI = pts.filter((p) => p.type === 'I').length;
    const nTSframes = R.keyframes.filter((k) => k.ts).length;
    if (nI !== nTS - 1) err(tag + `能量图中间体 ${nI} 个，应为过渡态数 ${nTS} − 1`);
    if (nTS !== nTSframes) err(tag + `能量图过渡态 ${nTS} 个，但过渡态关键帧（基元步骤）有 ${nTSframes} 个`);
    const pids = new Set(pts.map((p) => p.id));
    rx.factors.forEach((F) =>
      F.options.forEach((o) => {
        for (const id in o.dE ?? {}) if (!pids.has(id)) err(tag + `因素 ${F.id} 的 dE 引用了不存在的能量点 ${id}`);
      }),
    );
    if (R.cycle) {
      if (R.cycle.steps.length !== R.cycle.nodes.length) err(tag + '催化循环的步骤数应等于节点数');
      R.cycle.nodes.forEach((n) => {
        if (n.ep < 0 || n.ep > 1) err(tag + `循环节点 ${n.id} 的 ep 超出范围`);
      });
    }
    void atomEl;
  }
  return out;
}
