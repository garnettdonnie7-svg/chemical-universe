# Contributing

English · [中文](CONTRIBUTING.md)

Thank you for helping. CHEMICAL UNIVERSE cares most about chemical correctness, so every contribution must be checkable and must pass the checks.

## Ways to contribute

- **Report errors**: open an issue and choose a template: "Chemistry error" (mechanism, stereochemistry, orbital phases, shape of an energy profile, terminology, ...) or "Website problem" (display, interaction, performance, accessibility, ...). The "Report an error" link on each item page fills in the page location. Please give your source: the textbook's title, edition and chapter, or a reference.
- **Correct content**: edit the data files and open a pull request (PR).
- **Translate**: see "Translation guidelines" below. Content translation is currently paused; only improvements to the interface text are accepted for now.
- **Code**: improvements to the engine, pages, validation script and tests.

## Inclusion criteria

- What a subject covers is defined by its catalogue: `docs/catalog.md` for organic reactions, otherwise `docs/catalog/<subject_id>-reactions.md` and `docs/catalog/<subject_id>-knowledge.md`. Propose additions or removals in an issue first; they need the maintainer's approval.
- All eight subjects follow the same inclusion criteria and depth, up to graduate textbooks.
- Each piece of content is stored once: visualizations live in the chemistry library, and other parts link to them.

## Chemical correctness (summary)

The full rules are in `CLAUDE.md` (in Chinese), sections on chemical correctness, mechanism pages and knowledge pages.

- Atoms and charge are conserved in every frame; curved arrows go from an electron source (lone pair or bonding pair) to an electron sink (atom or bond); full arrows for two electrons, fishhook arrows for one.
- Stereochemistry, regioselectivity and chemoselectivity must be right, with the reason stated in the notes.
- Orbitals must have the right number and position of nodes, phases and symmetry; qualitative pictures are labelled "qualitative".
- Energy profiles show only qualitative relative heights, mark transition states (‡), intermediates and the rate-determining step, and give no numerical values.
- Where a mechanism is disputed, follow the mainstream textbooks, mark it "disputed" and summarize the other view; uncertain details go into `docs/UNCERTAIN.md` and are marked "to be verified" on the page.
- Never invent references. Where no reliable source is found, mark it "source to be added".

## Data format

- One file per item: `src/data/<subject_id>/<module_id>/<item_id>.ts`. Mechanism pages export by default an object matching the `Reaction` type in `src/engine/types.ts`.
- After editing the organic reaction catalogue, run `npm run catalog` to regenerate `src/data/organic/catalog.generated.ts`.
- New interface text is added to `src/i18n/index.ts` in all four languages (Chinese, English, Japanese, Finnish) at once.
- Code comments are written in English.

## Checks that must pass

```powershell
npm run validate
npm run build
npm run build:single
npm run test:e2e     # at least the site tests and the items you changed
```

e2e screenshots are saved in `tests/screenshots/`; look through them to make sure the pictures are sensible. CI runs these checks on every push and pull request, and changes that fail are not merged.

The validation script only finds structural errors. When you change a mechanism, also check by hand the mechanistic steps, stereochemistry, orbital phases and the shape of the energy profile, and state the result and your sources in the PR.

## Review process

1. The PR passes all CI checks.
2. The maintainer reviews the chemistry and the code; questions are discussed in the PR.
3. The PR is merged only with the maintainer's approval. External contributions are never merged automatically.
4. Every item has a review status (unreviewed / reviewed / in question), kept in `src/data/review.ts`. Only the maintainer or a reviewer they appoint may set "reviewed", with the reviewer and date; contributors cannot mark their own work as reviewed.
5. When an error in published content is corrected, record the date, item, original error and correction in `docs/ERRATA.md`.

## Translation guidelines

- The interface is available in Chinese, English, Japanese and Finnish. Content is written in Chinese first; in the Chinese interface, terms are written as "中文（English）".
- Content translation is paused until the content is stable, to avoid translating text that will still change; the Chinese original is shown where a translation is missing, which is expected.
- Terminology follows the glossary (once it exists); for terms not yet in the glossary, take the established English term as the reference and list new renderings in the PR.
- Files: interface dictionary `src/i18n/index.ts`; names of subjects, modules and reactions `src/i18n/names.ts`; reaction texts `src/i18n/rx/<lang>/<module>.ts` (keyed by the path of each source string).
- Find missing translations with `node scripts/i18n-extract.ts <module_id> <lang>`: it prints every Chinese source string of the module that has no translation yet, with its path.
- Keep chemical formulas, element symbols, oxidation states, electron counts and numbering unchanged. The markers "待核实" and "存在争议" must be rendered with the markers of the target language (English to be verified / disputed, Japanese 要確認 / 議論あり, Finnish tarkistettava / kiistanalainen); `npm run validate` checks this.
- Translations are reviewed by the maintainer or an appointed reviewer familiar with the chemical terminology of that language before they are merged.

## Code of conduct

Keep to the point and be respectful. Back chemical arguments with sources and never make them personal.
