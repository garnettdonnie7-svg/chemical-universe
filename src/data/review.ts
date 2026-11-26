// Review status of every item (content, CC BY 4.0). Keyed by "<subject>/<module>/<item>"; items not listed
// here are unreviewed. Only the maintainer or a reviewer they appoint may set "reviewed", always with the
// reviewer and the date (YYYY-MM-DD); "questioned" needs a short note.
export type ReviewStatus = 'unreviewed' | 'reviewed' | 'questioned';

export interface Review {
  status: ReviewStatus;
  reviewer?: string;
  date?: string;
  note?: string;
}

export const REVIEW: Record<string, Review> = {};
