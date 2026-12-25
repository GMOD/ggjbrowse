# Contributing

## Develop

- Install the dependencies in `DESCRIPTION`, then `devtools::load_all()`.
- Run the tests with `devtools::test()`. They use the data in `inst/extdata`.
  `scripts/extdata-*.sh` make the human clips.
- Run `devtools::document()` after editing a roxygen comment. `man/` and
  `NAMESPACE` are generated.
- `scripts/figures.R` redraws the README's quick-start figure.
- `scripts/gallery.R` redraws the README's JBrowse-and-R gallery and writes
  `docs/gallery.md`, the configs in `gallery/jb2export` and the README's
  table. Each entry holds a caption, the `jb2export` arguments and the
  ggjbrowse recipe, so adding an example is adding one entry.
  - Drawing needs a built jbrowse-components checkout (`JBROWSE_COMPONENTS`)
    at the version [docs/gallery.md](docs/gallery.md) names, the installed
    package and ImageMagick.
  - `--docs` rewrites the table and `docs/gallery.md` without drawing.
  - `--r` draws only the R half, which needs no jbrowse-components checkout:
    `Rscript scripts/gallery.R --r inversion`.
  - `--check` runs each R recipe, then rewrites as `--docs` does. CI runs it
    and `scripts/check-readme.R`, which runs the R blocks of the README and the
    guides in `docs/`, and fails
    if either leaves the docs changed.
- `scripts/tutorials.R` builds `docs/tutorials/` from `tutorials/*.Rmd`.
  - A source is R Markdown that holds all of its own text. Where its
    frontmatter has a `jbrowse_tutorial`, the JBrowse website has a tutorial on
    the same data, and a comment `<!-- jbrowse assign: ... -->` writes an R
    chunk from that page's track config, so `display <- list(...)` is the
    track's own `displayDefaults`.
  - [Syncing the tutorials](#syncing-the-tutorials-with-jbrowses) says how to
    carry the website's corrections over.
  - `--check`, which CI runs, knits each tutorial again from the data on
    jbrowse.org and fails if its markdown changed.

## Syncing the tutorials with JBrowse's

`tutorials/JBROWSE_COMPONENTS` is the jbrowse-components commit the R tutorials
were last compared with. The nightly canary warns when a matching website page
has changed since. To sync, by hand or as an agent:

1. Fetch the checkout beside this repo (`git -C ../jbrowse-components fetch`)
   and run `Rscript scripts/tutorials.R --changes`. It prints each website
   page's diff since the pin, and the commits behind it.
2. Read each diff against the matching `tutorials/<name>.Rmd` and carry over
   what makes the R page wrong or incomplete: numbers, column names, commands
   and flags, citations, links, file URLs, what a script needs or writes, a
   hedge added to a claim.
3. Leave out what only concerns the app (menus, clicks, figures, track JSON) and
   changes of wording alone. The R page keeps its own prose.
4. Check a changed command or number against the page's build script in
   jbrowse-components rather than trusting either page.
5. Write the commit you compared with into `tutorials/JBROWSE_COMPONENTS`, even
   when nothing needed to change.
6. Rerun `Rscript scripts/tutorials.R` and read the diff of `docs/tutorials/`: an
   R result that moved came from the data or a track config, not from your edit.

## Updating the engine

- `inst/js/jbrowse-tables.js` is `@jbrowse/tables` bundled for a bare JavaScript
  host, committed so installing needs no JavaScript toolchain.
- Its first line names the release, or the jbrowse-components commit.
- To rebuild it from a checkout beside this repo:

```console
cd ../jbrowse-components && pnpm install && cd -
scripts/build-js.sh
```

- `build-js.sh` reads `$JBROWSE_COMPONENTS`, default `../jbrowse-components`.
  It then runs `scripts/credit-bundle.mjs`, which reads the bundle's esbuild
  metafile and writes each bundled package's version, license and copyright
  to `inst/COPYRIGHTS`, which DESCRIPTION's `Copyright` field names.
- `scripts/take-release.sh [version]` takes a published release from npm
  instead, by default the newer of the `latest` and `next` tags, since
  prereleases go out under `next`. The npm release names no commit to credit
  from, so `inst/COPYRIGHTS` keeps the last `build-js.sh` list. Before a CRAN
  submission, rebuild with `build-js.sh` so one commit gives the bundle and
  its credits.
- `scripts/check-against-jbrowse.sh` rebuilds, installs and runs the tests in
  one step. jbrowse-components' downstream canary runs it against its main
  nightly.

## CI

- **R-CMD-check:** runs on push, pull request and by hand, on Linux and Windows
  with R release, and Linux with oldrel.
- **macOS:** runs weekly and by hand, with `gh workflow run macos.yaml`. GitHub is
  short of macOS machines, and a push it found none for went red.
- **Bundle:** runs nightly. It takes each new `@jbrowse/tables` release from
  npm, runs R CMD check on it, then commits the bundle to `main` and starts
  R-CMD-check on Linux and Windows. A failed check leaves `main` alone and the
  next run tries again.
- **Standalone files:** runs `scripts/check-standalone.sh` on every push, and
  with `--latest` weekly.

## Releases

A release is a git tag and a GitHub release, for reference; nothing goes to
CRAN yet. On a green `main`:

- Check macOS with `gh workflow run macos.yaml`.
- Set DESCRIPTION's `Version` to the release, and head `NEWS.md`'s top section
  `# ggjbrowse <version>`, naming the bundled `@jbrowse/tables` from the first
  line of `inst/js/jbrowse-tables.js`.
- Commit, then `git tag v<version>`, `git push origin main v<version>`, and
  `gh release create v<version> --notes-file <that section>`.
- Bump `Version` to `<version>.9000` with a `# ggjbrowse (development version)`
  section above the release's.

## Code from ggbandage

`R/import-standalone-v8-host.R` holds `is_url`, `beside`, `bare_name` and the
fork guard, copied from [ggbandage](https://github.com/GMOD/ggbandage), which
shares them with ggtubemap. The file's header names the ggbandage commit it
came from.

- `scripts/check-standalone.sh` fails where the copy differs from that commit,
  and with `--latest`, where ggbandage's main has changed the file since
- `scripts/check-standalone.sh --update <sha>` copies it again from that
  ggbandage commit

## Where decisions live

- R draws and the engine decides. See
  [docs/faq.md](docs/faq.md#who-decides-what).
- [agent-docs/engine-owns-display-decisions.md](agent-docs/engine-owns-display-decisions.md)
  lists the rules R still copies.
