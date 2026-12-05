# Handoff: the engine owns the display's decisions

- **Status:** done (2026-10-15), with three engine fixes found since listed
  under "Waiting on the engine". Since 2026-10-19 the engine's
  `alignmentMarkAlpha` sizes and fades the pileup's marks, so R copies two
  small rules, listed below, and still draws some insertion details
  differently.
  jbrowse-components 42060cf6cf returns the colors, keys, junction flags and
  read pitch; ggjbrowse's step-2 branch reads them and deletes its copies.
- **Payoff:** R stops copying rules JBrowse writes once, so a change there
  reaches ggjbrowse through the bundle, and JBrowse's parity tests cover it.

## The rule

- The engine decides anything JBrowse decides from the track's config and
  palette: a mark's color, a constant of the display's geometry.
- R decides anything that depends on the figure: pixels per base, inches,
  label sizes, which ggplot layer draws what.
- A geom draws the decision a column holds (`shown`, `fade`, `opacity`)
  and takes no argument to re-decide it. A caller overrides one by editing
  the column, which needs no read.
- A value that needs both comes from an engine call that takes the
  figure's side as an argument. `variantDensityAlpha` takes bp per px.
  `alignmentMarkAlpha` takes px per bp and each mark's `fade`, `length` and
  `quality` columns, and R's `mark_alpha()` calls it once per geom build, so
  a caller who edits `fade` changes the draw.

## What the file's fields are: nobody's decision

> A table is the region's records in tidy form: every per-record field the
> file states is a column, every per-base field the display decodes is its
> own long table, and the display's decisions (row, color, section, fade)
> ride along as extra columns. JBrowse chooses what it adds, never which of
> the file's fields R sees, and R never re-parses a string the engine
> already parsed.

What follows from it, settled 2026-10-15:

- **No `fields =` argument.** No reader projects the file's fields. CIGAR,
  `seq`, `qual`, MD, MM and ML stay out, since they are per-base: the engine
  already decodes them into `gaps`, `mismatches`, `modifications` and
  `qualities`.
- **BAM and CRAM tags are the one exception, for now.** They arrive once
  binary transport makes them free, or when someone asks for one.
- **A GFF has no header**, so its attribute columns are the keys the
  region's records use. Binding regions fills a missing column with `NA`, as
  INFO does.
- **A whole file is the same reader with no region**, under `byte_limit` and
  a cap of 5 million rows in any one table (genotype cells above all). Past
  the cap it refuses, asking for a region.
- **A name collision takes the flat prefix INFO uses:** `info_type`,
  `attr_type`.
- **VEP's `CSQ` and SnpEff's `ANN` parse into `annotations`**, a row per
  record and consequence, its columns the header's `Format:` field list. The
  raw strings no longer reach R.

How each piece reaches R:

- `features` and `subfeatures` carry a column per field the file states,
  keyed as written: a GFF3's `ID` and `Name` sit beside the engine's own `id`
  and `name`. `fields$attributes` declares each one's type.
- `reads$id` is the record's own id, the same in every call, where `read` is
  the read's key within one call, shared by its copies in several regions.
- A gene's marks name their transcript by its `subfeature` key, so an exon
  joins to its transcript.
- The engine sends numbers as bytes and repeated text as codes
  (`from_wire()` in `R/engine.R`), so a column's shape is the engine's, never
  jsonlite's guess.

## What the engine now decides

- **Colors:** every alignments table's `color`, base colors resolved
  through `effectiveBaseColors()`, so the muted bases under a modifications
  or bisulfite layer come along.
- **Keys:** the base key (empty while muted), the junction key and the
  interbase key, in the browser's own wording.
- **Junctions:** `shown` under `filter.junctions`, and false for a junction
  with a foot on no displayed region, which the band leaves out; `arc_height`
  from `junctionArcHeightFraction()` and `stroke_width` from
  `junctionStrokeWidth()`, in px, which R draws at 96 px an inch, as the
  browser does; the rows in the band's paint order; and `region`, the one
  each row is filed under, as the arcs table files an arc.
- **Breakend feet:** `start_foot` and `end_foot` on `junctions`, the
  way each foot runs, and `glyph$footPx`, its length. R draws a foot to the
  edge of its region, as the link mark stops one.
- **Joins between contigs:** a split read joining two contigs is one
  `junctions` row ending on `end_chrom`, `shown` only where regions hold
  both ends, with an `arc_height` of 0. R sizes its dome from the figure, as
  it does a read connection between contigs: half its feet's distance apart
  in px, held at the band's reach less half its stroke.
- **Interchromosomal ticks:** `foot` on `arc_ticks`, the way each tick's
  foot runs, and `glyph$tickFootPx`, its length. R draws the stem the band's
  height and stops the foot at its region's edge, as the display does.
- **Alleles:** `shown` under `coverage.alleles.filter`.
- **Read pitch:** `pileup.mark.height` and its spacing, which R's read inset
  takes.
- **Defaults:** each track's resolved config, as the result's `display`,
  and for the synteny, dotplot and multi-way views their resolved settings.
- **Sizes:** a variant track's `height`, the whole track, and its genotype
  rows' `rowHeight`.
- **Rules:** a wiggle's `rules`, only those the display draws (none under
  density); R draws them in every row of a row layout, as the display does.
- **Missing contigs:** each comparative axis's `missingContigs` message.
- **Contig colors:** a comparative axis's by-contig palette, in the order of
  the `assembly` R sends. R lays a whole-genome axis in that order too
  (`axis_order()`), in natural order with no assembly.

R keeps `base_colors()`, the engine's palette, for the sequence band's
reference bases.

## Rules R still copies

- **A one-pixel floor.** `geom_jbrowse_deletions()` widens a deletion to a
  pixel, as gap.slang does, and `position_rects()` draws a one-base mark a
  pixel wide at least.
- **The genotype matrix and the wiggle score matrix.** `as.matrix()` builds
  each from the result's own tables, so it follows rows and cells a caller
  edits. The engine's `genotypeMatrix` and `scoreMatrix` reads return the
  display's own, the score matrix on a log or symlog axis's scale, but
  re-read the file.

## Where R still draws differently from JBrowse

- **Insertion details.** R draws no serifs (on an insertion under 10 bp at
  3 px per bp or more), and `geom_jbrowse_letters()` writes every insertion's
  length beside it, where JBrowse writes `(N)` beside a small one and `N`
  inside a boxed one.
- **A multi-row wiggle's range.** JBrowse writes the rows' shared domain,
  `[0, 200]`, at the top right; R's rows show no scale. This is R's to draw,
  from `y_scale$domain`.
- **Arcs over the coverage band.** Under `readConnections$placement` "up"
  with coverage shown, JBrowse draws the arcs inside the coverage band
  (`arcScale$band` is `"coverage"`); R draws them in a band of their own,
  `readConnections$height` tall.
- **A transcript past the view's edge.** JBrowse marks it with `≫` at the
  edge (the `amino_acids` gallery figure); R does not. Not yet traced to
  where JBrowse decides it.

## Waiting on the engine

Nothing, as of jbrowse-components c40fbdc6ba (2026-11-05). The four items
found comparing the gallery halves on 2026-11-02 were fixed there:

- Synteny ribbons run to the view's edges: the tables frame each axis in its
  contig (from the assembly, or the lengths the PAF or chain states), fetch
  the view's margin, and clip ribbons at the window.
- A dotplot or synteny result with no color field keys nothing, as the views
  do.
- A wiggle bar its axis clips carries `clip_side`, and the result
  `clip_strip`; `geom_jbrowse_wiggle()` draws the strip.
- A deletion's fade no longer depends on where the window starts: one
  starting before it is measured with its carriers added back.

The parity suites in jbrowse-components (`packages/tables/src/parity/`) now
display a locus as the app does, so a window-dependent difference like these
shows there rather than by eye in the gallery.
