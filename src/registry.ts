// Subject registry: all eight subjects are registered; each has a reaction part and a knowledge part.
// A part with an empty catalog is shown as "under construction". Adding content to a subject only needs
// data files plus its catalog module; nothing here is specific to one subject:
//   src/data/<subject>/catalog.generated.ts            reaction catalog (exports MODULES, CATALOG)
//   src/data/<subject>/knowledge-catalog.generated.ts  knowledge catalog (same shape; none yet)
//   src/data/<subject>/<module>/<item>.ts               one data file per item
import type { Reaction } from './engine/types.ts';
import type { CatalogEntry, ModuleMeta } from './data/organic/catalog-types.ts';
import { REVIEW, type Review } from './data/review.ts';

export type PartId = 'reactions' | 'knowledge';
export const PARTS: PartId[] = ['reactions', 'knowledge'];

export interface Part {
  modules: ModuleMeta[];
  catalog: CatalogEntry[];
  /** lazy loaders keyed by "<module>/<item id>" */
  loaders: Record<string, () => Promise<Reaction>>;
}

export interface Subject {
  /** route segment: #/<id> (never one of RESERVED) */
  id: string;
  zh: string;
  en: string;
  reactions: Part;
  knowledge: Part;
}

/** route words used by site sections; no subject may use them as its id */
export const RESERVED = ['library', 'books', 'book', 'paths', 'practice', 'synthesis', 'data', 'compute', 'glossary', 'about', 'errata'];

/** the eight subjects in building order (the order says nothing about importance) */
const META: { id: string; zh: string; en: string }[] = [
  { id: 'organic', zh: '有机化学', en: 'Organic Chemistry' },
  { id: 'inorganic', zh: '无机化学', en: 'Inorganic Chemistry' },
  { id: 'physical', zh: '物理化学', en: 'Physical Chemistry' },
  { id: 'analytical', zh: '分析化学', en: 'Analytical Chemistry' },
  { id: 'polymer', zh: '高分子与超分子化学', en: 'Polymer and Supramolecular Chemistry' },
  { id: 'biochemistry', zh: '生物化学', en: 'Biochemistry' },
  { id: 'medicinal', zh: '药物化学', en: 'Medicinal Chemistry' },
  { id: 'materials', zh: '材料化学', en: 'Materials Chemistry' },
];

type CatalogModule = { MODULES: ModuleMeta[]; CATALOG: CatalogEntry[] };
const REACTION_CATALOGS = import.meta.glob('./data/*/catalog.generated.ts', { eager: true }) as Record<string, CatalogModule>;
const KNOWLEDGE_CATALOGS = import.meta.glob('./data/*/knowledge-catalog.generated.ts', { eager: true }) as Record<string, CatalogModule>;
const DATA = import.meta.glob('./data/*/*/*.ts') as Record<string, () => Promise<{ default: Reaction }>>;

function part(subject: string, catalogs: Record<string, CatalogModule>, file: string): Part {
  const c = catalogs[`./data/${subject}/${file}`];
  const modules = c?.MODULES ?? [];
  const own = new Set(modules.map((m) => m.id));
  const loaders: Part['loaders'] = {};
  for (const path in DATA) {
    const m = path.match(/^\.\/data\/([^/]+)\/([^/]+)\/([^/]+)\.ts$/);
    if (!m || m[1] !== subject || !own.has(m[2])) continue;
    loaders[`${m[2]}/${m[3]}`] = () => DATA[path]().then((mod) => mod.default);
  }
  return { modules, catalog: c?.CATALOG ?? [], loaders };
}

export const SUBJECTS: Subject[] = META.map((m) => ({
  ...m,
  reactions: part(m.id, REACTION_CATALOGS, 'catalog.generated.ts'),
  knowledge: part(m.id, KNOWLEDGE_CATALOGS, 'knowledge-catalog.generated.ts'),
}));

export const subjectById = (id: string) => SUBJECTS.find((s) => s.id === id);

/** a part is "under construction" while its catalog is empty */
export const isEmptyPart = (p: Part) => p.catalog.length === 0;
export const isEmptySubject = (s: Subject) => PARTS.every((p) => isEmptyPart(s[p]));

/** which part a module belongs to (module ids are unique within a subject) */
export const partOfModule = (s: Subject, moduleId: string): PartId | undefined =>
  PARTS.find((p) => s[p].modules.some((m) => m.id === moduleId));

export const isImplemented = (s: Subject, e: { module: string; id: string }) => `${e.module}/${e.id}` in s.reactions.loaders;

export const reactionHref = (s: Subject, e: { module: string; id: string }) => `#/${s.id}/${e.module}/${e.id}`;

export function entryById(s: Subject, id: string) {
  return s.reactions.catalog.find((e) => e.id === id);
}

/** review status of an item; items not listed in src/data/review.ts are unreviewed */
export const reviewOf = (s: Subject, module: string, id: string): Review => REVIEW[`${s.id}/${module}/${id}`] ?? { status: 'unreviewed' };
