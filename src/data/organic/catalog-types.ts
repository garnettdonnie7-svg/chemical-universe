export interface ModuleMeta {
  id: string;
  zh: string;
}

export interface CatalogEntry {
  /** e.g. S01 */
  code: string;
  id: string;
  module: string;
  /** full display name "中文（English）" */
  name: string;
  substrate: string;
  /** modules that show a cross-link to this reaction */
  crossLinks: string[];
  disputed: 'no' | 'yes' | 'partial';
  disputeNote: string;
}
