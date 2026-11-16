// Subject registry. A new subject only needs an entry here plus its data folder;
// pages and router are generic over subjects.
import type { Reaction } from './engine/types.ts';
import type { CatalogEntry, ModuleMeta } from './data/organic/catalog-types.ts';
import { CATALOG as ORGANIC_CATALOG, MODULES as ORGANIC_MODULES } from './data/organic/catalog.generated.ts';

export interface Subject {
  /** route segment: #/<id> */
  id: string;
  zh: string;
  en: string;
  blurb: string;
  /** planet gradient on the home page */
  colors: [string, string];
  modules: ModuleMeta[];
  catalog: CatalogEntry[];
  /** lazy loaders keyed by "<module>/<reaction id>" */
  loaders: Record<string, () => Promise<Reaction>>;
}

function loadersFrom(glob: Record<string, () => Promise<unknown>>): Record<string, () => Promise<Reaction>> {
  const out: Record<string, () => Promise<Reaction>> = {};
  for (const path in glob) {
    const m = path.match(/^\.\/data\/organic\/([^/]+)\/([^/]+)\.ts$/);
    if (!m) continue;
    out[`${m[1]}/${m[2]}`] = () => glob[path]().then((mod) => (mod as { default: Reaction }).default);
  }
  return out;
}

export const SUBJECTS: Subject[] = [
  {
    id: 'organic',
    zh: '有机化学',
    en: 'Organic Chemistry',
    blurb: '反应机理 · 轨道相互作用 · 能量剖面',
    colors: ['#7fd3ff', '#1d4f9a'],
    modules: ORGANIC_MODULES,
    catalog: ORGANIC_CATALOG,
    loaders: loadersFrom(import.meta.glob('./data/organic/*/*.ts')),
  },
];

export const subjectById = (id: string) => SUBJECTS.find((s) => s.id === id);

export const isImplemented = (s: Subject, e: { module: string; id: string }) => `${e.module}/${e.id}` in s.loaders;

export const reactionHref = (s: Subject, e: { module: string; id: string }) => `#/${s.id}/${e.module}/${e.id}`;

export function entryById(s: Subject, id: string) {
  return s.catalog.find((e) => e.id === id);
}
