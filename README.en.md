# CHEMICAL UNIVERSE

English · [中文](README.md)

CHEMICAL UNIVERSE is an open-source chemistry learning website. Its aim is to break down paywalls around knowledge so that everyone has fair access to high-quality chemistry education. It cares most about chemical correctness and about making the "why" visible: why a reaction can happen at the orbital level, and how a rule follows from first principles.

The content is AI-assisted and has not all been reviewed by people yet, so it may contain errors; please report them as described under "Reporting errors".

- Source repository: https://github.com/garnettdonnie7-svg/chemical-universe
- Roadmap: `docs/ROADMAP.md`; progress: `docs/PROGRESS.md` (both in Chinese)

## Current content

- Home `#/` (temporary design) → chemistry library `#/library`: the valence molecular-orbital diagram of N₂, one subject per level (the height of a level is only layout and says nothing about the importance of a subject).
- All eight subjects are registered, each in two parts, reactions and knowledge; parts whose catalogue is still empty show "under construction".
- Organic chemistry: 149 reactions in 10 modules are complete (see `docs/catalog.md`): substitution 25, addition 20, elimination 12, rearrangement 15, pericyclic 14, oxidation 12, reduction 13, carbonyl condensation and enolate chemistry 16, radical 8, organometallic and transition-metal catalysis 14. Each has a 3D mechanism animation, orbital sketches, curved arrows, an energy profile (plus a catalytic cycle for catalysed reactions), step-by-step notes, switchable factors and PNG export. The knowledge part has not started yet.
- About `#/about`, errata `#/errata`.
- Points still to be verified or disputed are listed in `docs/UNCERTAIN.md`; corrected errors in `docs/ERRATA.md`.

## Running locally

Requires Node.js 26 or later (scripts run `.ts` files directly with `node`).

```powershell
npm install        # install the locked dependencies
npm run dev        # development server at http://localhost:5173
npm run validate   # data validation
npm run test:e2e   # Playwright end-to-end tests (builds first; screenshots in tests/screenshots/)
npm run catalog    # regenerate the catalogue data after editing docs/catalog.md
```

Before the first e2e run, install the browser: `npx playwright install chromium`.

## Building

```powershell
npm run build          # type-check and build to dist/
npm run preview        # preview the build
npm run build:single   # single-file build release/chemical-universe.html (not in git)
npm run test:single    # test the single-file build opened via file://
```

`dist/` uses relative paths and hash routing, so it runs from any static server without network access, e.g. `python -m http.server -d dist`. Opening `dist/index.html` directly (file://) blocks the lazily loaded modules; use the single-file build for that. It inlines all JS and CSS (three.js and all data included), at the cost of loading everything at once.

## Deployment

The site is deployed to GitHub Pages: `.github/workflows/pages.yml` builds `dist/` and publishes it. It only runs when triggered by hand from the repository's Actions page (workflow_dispatch). Before the first run, set the Pages source to "GitHub Actions" in the repository settings.

CI (`.github/workflows/ci.yml`) runs on every push and pull request: `npm run validate`, `npm run build`, `npm run build:single`, the site e2e tests and the e2e tests of the affected parts. Changes that fail CI are not merged.

## Languages

The interface is available in Chinese, English, Japanese and Finnish (dropdown at the top right); the first visit follows the browser language, falling back to English. The name CHEMICAL UNIVERSE is never translated. Content is written in Chinese first; content translation is paused, and the Chinese original is shown where a translation is missing. See `CONTRIBUTING.md` for the translation guidelines.

## Reporting errors and contributing

- Reporting errors: open an issue in the repository and choose the "Chemistry error" or "Website problem" template. Every item page of the site has a "Report an error" link that fills in the page location.
- Contributing: see [CONTRIBUTING.md](CONTRIBUTING.md). External contributions must pass all checks and are merged only with the maintainer's approval.

## Licences

- **Code**: MIT, see [LICENSE](LICENSE). This covers `src/` (except the content files below), `scripts/`, `tests/`, configuration files and the interface dictionary `src/i18n/index.ts`.
- **Content**: CC BY 4.0, see [LICENSE-CONTENT](LICENSE-CONTENT). This covers:
  - `src/data/**`: reaction and knowledge data, catalogues, review status, errata;
  - `src/i18n/names.ts`, `src/i18n/rx/**`: names and translations of reaction texts;
  - `docs/catalog.md`, `docs/catalog/**`, `docs/UNCERTAIN.md`, `docs/ERRATA.md`, `docs/books/**`;
  - `content/**`: book notes and their images (unless a file states otherwise);
  - the open-data exports generated from the above (JSON / CSV).
- Third-party dependencies and their licences: [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).

## Privacy

The site uses no analytics, tracking or cookies and sends no requests to outside services while running. Settings such as the language and the panel layout are stored only in the user's own browser.

## Adding content

- New reaction: add `src/data/<subject_id>/<module_id>/<item_id>.ts` whose default export matches the `Reaction` type in `src/engine/types.ts`; the item must already be in its catalogue (`docs/catalog.md` for organic chemistry). No page or engine code needs to change.
- Review status is kept in `src/data/review.ts`; only the maintainer or a reviewer they appoint may mark an item as reviewed.
