# Idea: a Python package on the same engine

- **Status:** idea (2026-12-01). A spike showed the bundle runs from Python
  with no Node. Nothing is built.
- **Goal:** reach pipeline authors and Jupyter users, who are mostly in
  Python and whom an R package does not reach.
- **Payoff:** `pip install` with wheels and no Node or Chrome, which
  `jb2export` cannot offer a pipeline container.

## What carries over

- `@jbrowse/tables` is on npm, and each release carries the prebuilt
  `dist/jbrowse-tables.js`. A Python repo can copy `scripts/take-release.sh`
  and pin a version.
- The engine-owns-display-decisions rule already puts rows, colors and fades
  in the tables' columns, so a second host draws what the columns hold.
- The host contract is one synchronous function,
  `jbrowseHost.readRange(url, start, end)`, returning `status`, `size` and
  base64 `bytes`. The engine uses the result without awaiting it.
- The drawing code does not carry over: about 5,000 of R's 7,000 lines are
  geoms, stacking, guides and synteny.

## The runtime spike

Replayed the calls R makes for `jbrowse_wiggle()` on
`gapdh_phylop100way.bw` and `jbrowse_alignments()` on
`gapdh_direct_rna.cram` (`fileRegions`, `wiggle`, `fileRegions`,
`alignments`) against `inst/js/jbrowse-tables.js` at 5.0.0-beta.23, under
Python 3.12 on Linux x86_64.

| Runtime | Engine | Result | Wheels |
|---|---|---|---|
| PythonMonkey 1.5.1 | SpiderMonkey | works unmodified | Linux x86_64 and aarch64, macOS both, Windows x64 |
| STPyV8 13.1 | V8 | works with one shim | no Linux aarch64, last release 2025-01-09 |
| mini-racer 0.14.1 | V8 | fails | widest |
| quickjs 1.19.4 | QuickJS | fails loading the bundle | not checked |

- **PythonMonkey:** a plain Python function serves `readRange`, and the
  engine's promises resolve under asyncio. The bundle loads in 0.13 s and
  the CRAM read took 0.38 s.
- **STPyV8:** stalls on `WebAssembly.instantiate` until it is replaced with a
  synchronous `new WebAssembly.Module` and `new WebAssembly.Instance`. With
  that, the CRAM read took 0.15 s.
- **mini-racer:** its Python callbacks are async-only, so every read fails
  with `HTTP undefined`. It would need the engine to await the host.
- **quickjs:** throws `TypeError: not a function` loading the bundle, and has
  no WebAssembly, which the bundle calls.

The PythonMonkey host, whole:

```python
import asyncio, base64, json, os, urllib.parse
import pythonmonkey as pm

def read_range(url, start, end):
    path = urllib.parse.unquote(url[len("file://"):].split("?")[0])
    size = os.path.getsize(path)
    start, end = int(start), int(end)
    last = size - 1 if end < 0 else min(end, size - 1)
    with open(path, "rb") as f:
        f.seek(start)
        data = f.read(max(0, last - start + 1))
    return json.dumps({
        "status": 200 if end < 0 and start == 0 else 206,
        "size": size,
        "bytes": base64.b64encode(data).decode(),
    })

async def call(table, args_json):
    return await pm.eval("(t, a) => jbrowse[t](a)")(table, args_json)

pm.globalThis.pyRead = read_range
pm.eval("globalThis.jbrowseHost = { readRange: (u, s, e) =>"
        " JSON.parse(pyRead(u, s, e)) }")
pm.eval(open("jbrowse-tables.js").read())
```

## What the spike did not show

- **Table contents:** both working runtimes returned JSON of the same length
  with the expected tables, but nothing compared it with R's, and nothing
  decoded the binary side channel, `jbrowseBytes`.
- **Remote files:** only `file://` was read. HTTP range reads need the
  equivalent of `read_range`'s curl path.
- **Scale and platforms:** no large regions, no macOS or Windows, and no
  check of forked or threaded workers, which `engine.R` refuses in R.

## Shape

- **Tables:** the same bundle, returning pandas frames with R's column
  names.
- **Drawing:** matplotlib. Each track draws onto an `Axes` the caller
  passes, and one function stacks tracks into a figure. plotnine would
  mirror the ggplot grammar, but the gtable and patchwork work in
  `stack.R`, `guides.R` and `synteny.R` has no checked equivalent there.
- **CLI:** a region and files in, a PNG, SVG or PDF out, so a Snakemake or
  Nextflow rule needs no script.
- **Packaging:** its own repo, on PyPI and bioconda, pinning a published
  `@jbrowse/tables`.
- **Runtime behind one module:** PythonMonkey is a small project, and STPyV8
  is the fallback, so nothing outside that module names either.

## Order

- **Tables only, first.** The host, remote range reads and the frames, a
  few hundred lines, useful to a pipeline as it stands and a test of demand
  before any drawing.
- **Its first test compares its tables with R's** for the same calls, which
  then guards each bundle update.
- **Then the common tracks:** coverage, reads, genes, wiggle.
- **Synteny, multiway and the genotype matrix** when someone asks.
- **A third gallery column** beside JBrowse and R once tracks draw.

## Risks

- **Two drawing codebases** to keep in step while R's API still moves, so
  the Python drawing API waits for R's to settle.
- **A bundle built from a checkout** (`scripts/build-js.sh`, first line
  `(unreleased)`) can differ from the npm release of the same version, so
  the two packages match only when both take a published release.
