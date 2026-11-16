# Contributing to jsN

Thank you for your interest in jsN. Bug reports, questions, suggestions and code contributions are all welcome.

## Reporting a problem or asking a question

Please open an [issue](https://github.com/nshi-stat/jsN/issues). For a calculation problem, include:

- the function (for example `jsn.twoSurv`) or the web app (for example `https://nshi.jp/jsn/en/twosurvhr/`);
- the input values;
- the result you obtained and the result you expected, with its source (a paper, a textbook, or another program such
  as R, SAS or PASS, including the version and options used).

Issues may be written in English or Japanese.

## Suggesting a new method

Open an issue describing the design or test, the key reference(s) and, if possible, published or independently
computed values that can be used as test cases.

## Contributing code

1. Fork the repository and create a branch from `main`.
2. Make your change in `statlib.js` (numerical routines) or `jsn.js` (sample size, power and design functions).
3. Add or update tests in `tests/` and run them:

   ```sh
   npm test          # or: node --test tests/*.test.js
   ```

   No installation is needed; the tests use only Node.js (version 18 or later).
4. Add an entry to the `[Unreleased]` section of `CHANGELOG.md`.
5. Open a pull request. The tests run automatically on GitHub Actions.

### Coding conventions

- Plain JavaScript (ES5-compatible syntax) that runs in browsers as classic scripts; no build step and no
  dependencies. `statlib.js` must be loaded before `jsn.js`.
- Everything is exported through the single global namespace `jsn`; do not create other global variables
  (`tests/api.test.js` checks this).
- Function names follow the scheme `one`/`pair`/`two` + `Cont`/`Bin`/`Surv` + `NI` (non-inferiority) +
  `Pow` (power for a given sample size). While names that do not conform to these rules are permitted, please use names that make it easy to infer the function's purpose. Sample size and power functions return labelled objects such as
  `{ n, n1, n2, power }`.
- Document each function in English with a JSDoc comment in the same format as the existing ones (`@brief`,
  `@details`, `@param` with the meaning of each code, `@returns` with the labels, `@see` for references).
- Code is formatted with Prettier (print width 120, indent 2).
- If you adapt code from another project, make sure its license is compatible with GPL-3.0-or-later and record it in
  `THIRD_PARTY_NOTICES.md`.

### Tests

- `tests/known-values.test.js`: comparisons with published or closed-form values. Please add such a test for every
  new method.
- `tests/reference.test.js`: regression tests against `tests/reference.json`, values recorded from the web apps.
  These must not change unless a change of results is intended. If it is (for example, a bug fix), update the
  expected values with `npm run update-reference`, check the diff of `reference.json`, and explain the change in
  `CHANGELOG.md` and in the pull request.
- `tests/api.test.js`: the public interface (namespace, exported functions, labelled return values).

## Releases

Releases are tagged `vYYYYMMDD`. Pages that load the library through jsDelivr (for example the embedding example at
<https://nshi.jp/jsn/embed/>) refer to a tagged version, so a tag must never be moved once published.

Each release is also published on npm as `@nshi-stat/jsn` with the version `YYYY.M.D` (for example, tag v20261116 =
npm 2026.11.16; npm versions cannot contain leading zeros). To publish a release:

1. Update `version` in `package.json`, `version`/`date-released` in `CITATION.cff`, and `CHANGELOG.md`.
2. Run `npm test` and `npm pack --dry-run` (check that only `index.js`, `statlib.js`, `jsn.js` and the license,
   notice, changelog and citation files are included).
3. Commit, tag `vYYYYMMDD`, and push the tag (the GitHub release is archived on Zenodo).
4. Run `npm publish` from the tagged commit.

## Support and governance

jsN is maintained by Kengo Nagashima. Issues are usually answered within a few weeks. Decisions about the scope of
the library and about merging contributions are made by the maintainer, taking the discussion in issues and pull
requests into account.
