// Data types for reaction mechanisms. Every file in src/data/organic/<module>/<id>.ts
// default-exports a `Reaction`. The engine interpolates between keyframes; data never
// needs engine changes to add a reaction.

export type Vec3 = [number, number, number];

export interface AtomDef {
  id: string;
  el: string;
  /** Optional label override for the 3D atom label (e.g. "Hg*", "¹⁴C"). Empty string hides it. */
  lab?: string;
}

export interface BondDef {
  a: string;
  b: string;
  /** Bond order in the first keyframe (0 = not yet formed). */
  o: number;
  /** Atom id or "@center" towards which the 2nd/3rd line of a multiple bond is drawn (rings). */
  ref?: string;
  /**
   * Dative (donor -> metal) bond: id of the donor atom. For formal-charge bookkeeping the
   * donor keeps the pair as a lone pair; the bond still renders as a stick.
   */
  dative?: string;
}

/** Ways to define a lone-pair (or single-electron) direction from the current geometry. */
export type LpMode =
  | { toward: string }
  | { away: string; ang?: number; az?: number; ref?: string; hint?: Vec3 }
  | { tet: [string, string]; k: 0 | 1 }
  | { opp: string[] }
  | { perp: [string, string] }
  | { dir: Vec3 };

export type LpDef = LpMode & {
  id: string;
  atom: string;
  /** 2 = lone pair (default), 1 = unpaired electron (radical). */
  e?: 1 | 2;
  /** Visibility in the first keyframe (default 1). */
  on?: number;
};

export interface Lobe {
  at?: string;
  dir?: Vec3;
  toward?: string;
  away?: string;
  /** direction parallel to the vector from par[0] to par[1] */
  par?: [string, string];
  /** normal of plane (at, perp[0], perp[1]) */
  perp?: [string, string];
  /** ellipsoid spanning a bond (sigma bond orbital) */
  between?: [string, string];
  len?: number;
  w: number;
  /** phase: +1 / -1 (two colours, site-wide) */
  ph: 1 | -1;
}

export interface NodePlane {
  between?: [string, string];
  f?: number;
  at?: string;
  normal?: Vec3;
  r?: number;
}

export interface OrbitalDef {
  id: string;
  lobes: Lobe[];
  nodes?: NodePlane[];
}

export interface ArrowFrom {
  lp?: string;
  bond?: [string, string];
  t?: number;
  off?: Vec3;
}
export interface ArrowTo {
  atom?: string;
  bond?: [string, string];
  t?: number;
  off?: Vec3;
}

export interface ArrowDef {
  id: string;
  /** must start from a lone pair (lp) or a bond */
  from: ArrowFrom;
  /** must end at an atom or a bond */
  to: ArrowTo;
  side?: Vec3;
  bend?: number;
  /** single-electron (fish-hook) arrow */
  half?: boolean;
}

export interface NoteDef {
  id: string;
  at: string;
  off?: Vec3;
  text: string;
}

/** Atoms allowed to break the octet rule in a stable frame; must be stated explicitly. */
export type OctetException = 'carbocation' | 'radical' | 'carbene' | 'electron-deficient' | 'metal';

export interface Keyframe {
  title: string;
  text: string;
  /** one sentence explaining why the shown orbital overlap is favourable */
  orb?: string;
  /** transition-state frame (excluded from stable-structure checks) */
  ts?: boolean;
  pos?: Record<string, Vec3>;
  bonds?: Record<string, number>;
  lp?: Record<string, number>;
  lpSpec?: Record<string, LpMode>;
  q?: Record<string, string>;
  arrows?: string[];
  orbs?: string[];
  notes?: NoteDef[];
  /** position on the energy-profile x axis (0..1), monotonic over keyframes */
  ep: number;
  dur?: number;
  exceptions?: Record<string, OctetException>;
  /** atoms carrying an unpaired electron in this frame (must match single-electron lone pairs) */
  radicals?: string[];
  /** photoexcitation badge for this frame, e.g. "hν：HOMO → LUMO" */
  photo?: string;
}

export interface ProfilePoint {
  id: string;
  x: number;
  E: number;
  type: 'R' | 'TS' | 'I' | 'P';
  label: string;
}

export interface FactorOption {
  label: string;
  dE?: Record<string, number>;
  text?: string;
  /** catalog reaction id to jump to (mechanism changes) */
  jump?: string;
  /** key into Reaction.variants (switches the animation branch) */
  variant?: string;
}

export interface Factor {
  id: string;
  label: string;
  def?: number;
  options: FactorOption[];
}

export interface CycleNode {
  id: string;
  label: string;
  /** e.g. "Pd(0)" */
  ox: string;
  /** valence electron count (omit where it is not meaningful, e.g. a metal surface) */
  e?: number;
  /** energy-profile x position at which the cycle sits in this node */
  ep: number;
}

export interface CycleDef {
  title: string;
  nodes: CycleNode[];
  /** label of the step leaving each node, same order as nodes */
  steps: string[];
}

export interface View {
  target: Vec3;
  dir: Vec3;
  dist: number;
}

export interface FactorResult {
  dE: Record<string, number>;
  lines: { f: string; t: string }[];
  jumps: string[];
}

/** Fields a variant (branch path) may override. */
export interface ReactionBody {
  equation: string;
  netCharge: number;
  view: View;
  atoms: AtomDef[];
  bonds: BondDef[];
  centers?: Record<string, string[]>;
  lps: LpDef[];
  orbitals: OrbitalDef[];
  arrows: ArrowDef[];
  keyframes: Keyframe[];
  profile: { points: ProfilePoint[] };
  caveats: string[];
  cycle?: CycleDef;
}

export interface Reaction extends ReactionBody {
  id: string;
  module: string;
  factors: Factor[];
  evalFactors?: (sel: Record<string, number>) => FactorResult;
  /** factor whose options carry `variant` keys */
  variantFactor?: string;
  variants?: Record<string, Keyframe[] | Partial<ReactionBody>>;
}
