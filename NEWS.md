# ggjbrowse (development version)

- `jbrowse_wiggle()` warns where JBrowse's own track does: a `rows` field no
  subtrack carries, which leaves every subtrack on one row, and a heatmap whose
  rows hold several sources, where the last covers the rest

- `jbrowse_features()` and `jbrowse_wiggle()` take features held in R, a
  GRanges or a data frame of `chrom`, `start` and `end`, and hand its other
  columns back as they are, a number a number and a factor a factor. The new
  `jbrowse_granges()` gives any table with coordinates back as a GRanges,
  1-based, its strand `+`, `-` or `*`
- `as.data.frame()` of a GRanges in a layer over several regions draws in the
  region it falls in. It drew at its own coordinates, which over
  `c("ctgA:1,001-9,000", "ctgB:1-6,000")` put a range on ctgB inside ctgA; over
  one region it was a base off
- `jbrowse_wiggle()` of a whole bedGraph ends each contig at its last score. No
  file states the contig's length, and the axis ran to 9e15 bp

- A `MultiPairwiseSyntenyAdapter` lists its files under `subadapters`, as a
  `MultiWiggleAdapter` does, following jbrowse-components. A config that still
  says `adapters` is refused

- `jbrowse_multiway()` takes `genes`, a gene file for each lane by its
  assembly, and draws each genome's own genes on its own lane, as JBrowse's
  multi-way display does. The new `geom_jbrowse_lane_genes()` draws them, and
  `autoplot()` adds it. The result has two new tables, `genes` and
  `gene_parts`. A lane whose file lacks its contig warns
- The name of a gene at the edge of a multi-way plot is drawn whole, moved in
  from the edge. It was cut off there, and `TKTL1` read as `1`. A lane's
  position label that could be cut off is left out, where `21.54 Mbp` read as
  `1.54 Mbp` in a small figure
- A multi-way plot that colors its genes by a field, as
  `display = list(encoding = list(color = list(field = "name")))`, has a key
  for them, `keys$genes`
- A forked worker, such as `parallel::mclapply()`'s, refuses to read with a
  `ggjbrowse_forked` error where the parent had already read too. It used the
  parent's engine, and could hang for good
- The ribbon key of a multi-way plot colored by a field names a value found only
  between two lower lanes. It left that color out
- A hard-clipped read whose methylation tags come with no `MN` tag, as
  `minimap2 -y` writes a supplementary alignment, has no `modifications`: its
  calls are of another part of the read, and stood at the wrong bases
- The anchor lane of a multi-way plot whose `rows$spans` fixes its stretch
  ends its line there, where it ran on to the view's edge

- A remote FASTA the server fails to send, with a 503 or a 404, stops the read
  with that status. It read as a reference with no bases, so a CRAM's reads
  came back mismatched at nearly every base and bisulfite calls came back
  empty, and later reads repeated that until `jbrowse_reset()`. A BAM, CRAM or
  VCF that fails partway names the status too, where it said the file changed
  on the server.
- Docs, examples and tests spell `display` settings as jbrowse-components'
  v5 config does, once the engine bundle follows it: `compactness` and
  `collapsed` for `displayMode`, `transcripts = list(mode = )` for
  `geneGlyphMode`.
- A multi-way plot's ribbon key draws each ribbon chip faded to the ribbons'
  opacity over the band, as JBrowse's key does, once the engine bundle
  follows jbrowse-components 22c114f37c; a chip's color no longer equals
  its ribbons' raw ink.
- The config slots one string or number reads as a list of are those
  jbrowse-components' config schema types as lists, where a hand-written
  list had drifted. `display = list(sort = "length")` on alignments sorts
  by length; it stopped with "AlignmentsSort takes field, pos, refName and
  within, not ["length"]".
- One predicate written as a named list in `display`'s `filter`, such as
  `filter = list(field = "type", oneOf = "gene")`, reads as the list of one
  the config types it, as does one entry in any slot the schema types as a
  list of objects, a rule in `encoding$y$rules` given as a number included.
  They stopped with "TypeError: r.forEach is not a function".
- An adapter config passed as `file` writes its lists as `display` does, so
  one name in a `BedAdapter`'s `columnNames` reads as a list of one. It
  stopped with "TypeError: r.forEach is not a function".
- One value in `display$transcripts$sort` reads as a list of one, as a facet's
  or `rows`' `sort` does. It stopped with "TypeError: r.forEach is not a
  function".
- A row named like a config slot, such as a bigWig source called `values`,
  keeps the label and color `jbrowse_rows()` gives it. It fell back to its
  name with a warning that the map could not take the value.
- The labels geom sizes each label from its row's `font_size`.
- A `filter` entry the alignments cannot apply, such as `strand` (which
  `flags.REVERSE` asks) or a field no read carries, warns and names it. The
  reads came back unfiltered without a word.

- `junctions` and `arcs` name the region each end lies in as `start_region`
  and `end_region`, counted from 1 as `region` is and `NA` for an end in no
  region. They were `startRegion` and `endRegion`, counted from 0 with -1 for
  none.
- A junction whose start lies in no region lists its own contig as `chrom`.
  It listed the contig of the region it draws in, its end's.
- The `junctions` table's `arcHeight`, `strokeWidth` and `motifStrand` are
  `arc_height`, `stroke_width` and `motif_strand`, and the `labels` table's
  `fontSize` is `font_size`, so no table spells a column the engine draws
  from in camelCase.
- The bytes the engine reads cross from R as a raw vector, where they crossed
  as base64 text for the engine to decode. The tables are the same.
- `autoplot()` draws a quantitative track whose region holds no bins, alone
  or in a `jbrowse_stack()`. It stopped with "replacement has 1 row, data has
  0".
- One string or number in `display`'s `containers$types`,
  `transcripts$types` or a filter's `noneOf` reads as the list the config
  types it, as two values did. One value stopped the read.
- `x[[i]] <- table` with `i` a position drops the children's rows, as
  `x[["reads"]] <- table` does.
- `x[[NA]] <- value` on a result fails as it does on a list, where it
  stopped with "missing value where TRUE/FALSE needed".
- A `file` of `""`, which `system.file()` gives for a file that is not there,
  is refused as `ggjbrowse_missing_file`. It read "cannot tell the format of".
- A variant matrix whose rows band and color by one field lists its row key in
  the bands' order, from jbrowse-components 10c6daaf61, where it listed the
  values in the order the samples file first gives them. The colors are
  unchanged.
- `geom_jbrowse_lanes()` draws each lane's sequence as the multi-way display
  does, from jbrowse-components df6d743287: a lane of alignments as a bar
  `glyph$sequenceBarPx` tall in the key's "Lane sequence" grey, with a
  darker "Not in lane" box across each hole, and any other lane as a hairline.
  It drew every lane as a dark grey line and no hole. `segments` carries each
  stretch's `color` and `bar`, and the new `holes` table each box. The key's
  two lane chips are those greys, where both were black.
- The `modifications` table names each call's cytosine context as
  `context`, `"CG"`, `"CHG"` or `"CHH"`, from jbrowse-components 8f39f19cd3:
  for bisulfite calls, and for 5mC or 5hmC calls under `"modifications"` with
  `unmodified`. It is `""` for other types, the by-type view, and a cytosine
  the sequence leaves unsettled, which only `list(field = "context")` calls.
  Reading once there and grouping by `context` gives each level's calls a
  single-context read gives.
- Under `"bisulfite"`, the `mismatches` table no longer lists a read's own
  C→T or G→A conversions, which the layer reads as methylation calls. Engines
  before jbrowse-components v5.0.0-beta.24 listed them.
- `geom_jbrowse_arc_ticks()` draws each interchromosomal tick as JBrowse
  does, from jbrowse-components 3f407c3593: a stem the read-connection band's
  height standing on its baseline, with a foot `glyph$tickFootPx` pixels long
  along that baseline, the side its junction keeps, stopped at its region's
  edge. It drew a bare line. The `arc_ticks` table states the foot's way as
  `foot`, 1 forward and -1 back.
- `autoplot(x, "arcs")` draws a read-connection band holding ticks but no
  arcs, where it stopped with "object 'y' not found".
- A split read joining two contigs draws in the junctions band where the
  regions hold both its ends, as JBrowse draws it from jbrowse-components
  ff818c2eec: one junction counted from either end, its feet the way its
  pieces run, in the inter-chromosomal color, under a dome half as high as its
  feet lie apart in the figure, up to the band's top. The `junctions` table
  names the contig its end is on as `end_chrom`, and
  `geom_jbrowse_junction_counts()` takes `width`, as the dome's height
  depends on it.
- `geom_jbrowse_junctions()` draws a split junction's breakend feet, as
  JBrowse does: a short tick from each end of the arc, outward for a
  deletion, inward for a duplication and both the same way for an inversion.
  The `junctions` table states them as `start_foot` and `end_foot`, and
  `geom_jbrowse_junctions()` takes `width`. A junction's arc ends square, as
  its feet do, where it ended round. The read-connection band's arcs draw
  none, as JBrowse's Per-read arcs draw none.
- `junctions` comes in the order the display paints it, the fewest reads
  first, where it came by position: of two junctions on one pair of feet, an
  inversion's LL and RR, the better supported now draws on top, as in JBrowse.
- A junction with an end in no region of several is not `shown`, as the
  display leaves it out, where its arc was drawn to the edge of its region
  and read as joining the next.
- A pileup stacking past the display's row limit stops with
  `ggjbrowse_too_large`, its `limit` `"pileup_rows"`, where its error had no
  class. Each limit's error is read from what the engine measured rather than
  from its wording.
- `jbrowse_variants()` and `jbrowse_features()` take a VariantAnnotation `VCF`
  or a `vcfR` object as `file`, so records filtered in R draw without a file
  to write. VariantAnnotation names a record with no ID by its position and
  alleles. An object no reader takes stops with an error naming its class.
- A whole VCF whose header states no contig lengths reads with
  `jbrowse_variants()` where its samples pass 5 million rows, which refused it,
  or for TCGA's 87,574 records of 979 tumors ended R. `jbrowse_features()`
  refuses that file with `ggjbrowse_too_large`, where it ended R too.
- A bgzipped VCF whose records would fill the engine's heap is refused with
  `ggjbrowse_too_large`, its `limit` `"heap"`, where it ended R: at about 1.4
  million records with no INFO, or 1.1 GB of genotypes. A plain VCF of that
  size can still end R.
- A local file that is not there, or a BAM's, CRAM's or VCF's index, a
  FASTA's `.fai` or a bgzipped FASTA's `.gzi`, stops with a
  `ggjbrowse_missing_file` error naming it, where `normalizePath()` raised
  its own. An index's error says to pass `index =` or to make it with
  `samtools index` or `tabix`. An index named as Picard names it, `x.bai`
  beside `x.bam` or `x.crai` beside `x.cram`, is found.
- A region string of several loci apart by spaces, as JBrowse's location box
  takes them, reads as those loci, where it read as one contig of that name.
  An empty region, or a frame row with no start or chrom, stops with
  `ggjbrowse_bad_region` before it reaches the engine, and a single position
  such as `"chr12:6,534,201"` stops saying a locus needs a start and an end.
- A geom that draws a record's marks takes any column of the record in its
  mapping, where it took only the columns it draws with:
  `geom_jbrowse_glyphs(aes(fill = gene_type))` maps a GFF3 attribute, or a
  column added to `features` or `subfeatures`, `geom_jbrowse_genotypes()` an
  INFO column of `variants` or a column of `rows`, a read's marks a column of
  `reads`, and a ribbon or dotplot segment a column of `alignments`. A
  transcript's mark takes its transcript's value, or its gene's where the
  transcript states none. A layer joins only the columns its mapping names,
  and such a name reads the column where a variable of the same name is in
  scope too, as ggplot2 masks data; `.env$name` reads the variable.
- `jbrowse_wiggle()` draws a track grouped by a source attribute,
  `display = list(rows = list(field = "group"))`, as the display does: a row
  per value, the sources sharing it overlaid in their own colors, where it
  drew a row per source. The result gains `rows` (`index`, `name`, `label`),
  the rows drawn top to bottom, and `rows_field`, and `marks$row` names a row
  by `rows$index`. Under a grouping field, reorder, relabel or filter `rows`
  to rearrange them. A `tree` needs a row per source and is an error under
  any other `rows$field`, the one shared box among them, where it was left
  undrawn.
- A `jbrowse_synteny()` or `jbrowse_dotplot()` axis given a
  `jbrowse_assembly()` takes its contigs and their lengths from the assembly
  where the file states none, so two genomes of a multi-genome PAF read whole
  with `assemblies = list(a, b)`, and a `jbrowse_contigs()` frame of either
  gives its axis its rows. A gzipped `.delta`, `.chain` or MashMap `.out`
  reads by its name, as a `.bgz` PAF or PIF does.
- `jbrowse_contigs()` reads an `MCScanBlocksAdapter` or
  `MultiPairwiseSyntenyAdapter` config as a pairwise file, listing two of its
  assemblies' contigs, where it listed none.
- `jbrowse_wiggle()` reads a `.bedGraph`, or a `.bedGraph.gz` with its tabix
  index, by its name, where a bare path read only as a BigWig; `index =` names
  an index elsewhere.
- A genotype row thinner than a pixel draws its cells at least a pixel tall,
  nearer two at genomic positions, as the display does, where a cell could
  fall between pixels and go undrawn.
- `geom_jbrowse_chains()`, the deprecated name of
  `geom_jbrowse_connectors()`, is removed.
- The engine is jbrowse-components b114b6f2f2. A feature's parts, such as a
  gene's transcripts, are named by the new `labels$subfeatures$field`, where
  they read `labels$name`, so a gene named by `gene_name` no longer names
  each isoform by it; the field defaults to the name, else the ID, and names
  a part in `labels` and in `subfeatures$name` alike. A repeat's parts label
  into one shared row, and a part's label that would run over a sibling's is
  left out of `labels`. A spliced read's exon keeps at least 3 px when zoomed
  out, an indicator triangle needs 4 insertions and clips at least and its
  own type's events to pass the fraction, and a junction count stands clear
  of the band chips.
- The engine is jbrowse-components 1d8bf387cd. The junction arcs stand in a
  60 px strip above the coverage by default (`junctions$placement` `"above"`,
  where they drew over it), and `autoplot()` stacks that strip at the height
  the engine gives it in the new `band_stack`, so on a short track it takes
  what the coverage leaves. A junction's stroke runs 1 to 6 px on a log10
  scale of its reads, and `geom_jbrowse_junctions()` paints it at the new
  `junctions$opacity`, a wider arc more see-through. A split junction draws
  only where its reads are 1% or more of the depth at its feet
  (`junction.splitFraction`). Under `unit = "chain"` a paired read split by
  an inversion paints a light tint of its LL green or RR blue
  (`"splitInversionLL"`, `"splitInversionRR"`), keyed under that pair color,
  where it was purple, and one-row molecules are placed by the SV evidence
  their reads carry, then widest first, so every chain's rows move. In the
  read-connection band thin arcs draw over thick ones.
- The engine is jbrowse-components 2c1cbc2929. `unit = "chain"` with no
  color field set colors the reads by `"insertSizeAndOrientation"`, where it
  left them grey, so a folded read's two rows take their strands' colors
  without `encoding = list(color = ...)` beside it; a color field you do set
  is kept. Folded reads are laid out first, those with the forward strand on
  the upper row before those with the reverse, so a pile of them is two
  blocks of one color order each, where the colors alternated row by row.
- The engine is jbrowse-components 4da3611bec. Under `unit = "chain"`, a read
  whose segments fold back over each other, overlapping by 50 bp or more on
  one contig on opposite strands, takes two rows, one strand each, where it
  took one: its two arms no longer come back in `overlaps`, and the joins
  between the two rows are elbows, `connectors$kind` `"elbowAlongRow"` (along
  `row`, turning at `end`) or `"elbowAlongEndRow"` (turning at `start`, along
  `end_row`), which `geom_jbrowse_connectors()` draws, where they were curves
  under the one row. A same-strand overlap, such as a tandem duplication's
  split read, keeps one row and its overlap span.
  `inst/extdata/volvox-tandem-dup.bam` holds two such reads. With color by
  `insertSizeAndOrientation`, a split read counts as split from its `SA` tag,
  so a piece whose other pieces lie outside the regions paints its split
  strand color, where it painted `"normal"`. A secondary alignment paints a
  pale blue-grey, keyed "Secondary alignment", on rows below the other reads,
  and `coverage` gains `secondary`, the secondary alignments counted in
  `depth`.
- The engine is jbrowse-components 634452e492. The junction key's title is
  "Aggregate arcs", where it was "Junctions"; the `junctions` band and its
  `display` settings keep their names. Under `unit = "chain"` with color by
  `insertSizeAndOrientation`, an unpaired split segment paints its own
  mapping strand, light red forward and blue reverse, where it painted its
  strand against the molecule's: its `level` is `"unpairedSplitForward"` or
  `"unpairedSplitReverse"`, where it was `"unpairedSplitSameStrand"` or
  `"unpairedSplitInverted"`, and the read key says "Split segment (forward
  strand)" and "Split segment (reverse strand)". A `scale$domain` that named
  the old levels names the new ones instead.
- The engine is jbrowse-components 32f11eccc6. A gene's description falls
  back to the `product` of its only child, so a RefSeq gene converted by UCSC
  draws a second label line such as "uncharacterized protein"; write
  `display = list(labels = list(description = list(show = FALSE)))` for names
  alone. A label that would start left of the window is left out of `$labels`,
  and a feature in the margin is no longer listed for its label. A VCF region
  holding no records gives empty tables instead of an error.
- The engine is jbrowse-components a8b49ba7a9. The alignments display's
  `pileup.softClips` is `pileup.softclips`: write
  `display = list(pileup = list(softclips = list(show = TRUE)))`. A feature,
  variant-cell or multi-way gene color takes `scale = list(type = "symlog")`.
- The engine is jbrowse-components de444a7f2b. `jbrowse_synteny()` leaves
  each CIGAR indel a gap unless `display` paints indels, so `$ribbons` holds
  match tiles alone; write `display = list(indels = list(encoding =
  list(opacity = 1)))` for the insertion and deletion ribbons. A tile of a
  reverse-strand block may list either row's span backward, and still
  crosses. `jbrowse_dotplot()` keeps each indel's line.
- The engine is jbrowse-components 5a9e899f10. A VCF whose samples carry no
  called genotype (a Strelka2 or Manta somatic VCF with no `GT`, or a LUMPY
  one with every `GT` `./.`) keeps its records in `$variants` when `display`
  shows the genotype rows, where it listed none.
- The engine is jbrowse-components 559559b2db. The alignments display's
  `sashimi` band is `junctions`: write `display = list(junctions = list(...))`
  where you wrote `sashimi`, and jb2export's `sashimi:` modifier is
  `junctions:`. The junction key's title is "Junctions", where it was
  "Sashimi arcs".
- The engine is jbrowse-components d03d34b32c. A variant result's `height` is
  the display's whole track, 390 px unset, where it was the genotype rows'
  px: the records band and its 20 px chip strip come out of it and the rows
  take the rest. `row_height` is still the px each row draws at, and a matrix
  still stacks at its rows' height, which is 200 px by default as before. A
  written `height` gives the rows less than it did: `display = list(height =
  300)` draws them 151 px tall, not 300. Raise `height` by the band and its
  chips, or set `rows$step`, to keep the old rows.
- The engine is jbrowse-components 48ab79c589. A track whose `display` hides
  the pileup and sets no `height` draws 100 px tall, where it drew 250, and
  with the pileup hidden a downward sashimi or read-connection strip keeps its
  own height while the coverage band takes the rest, where the bands split the
  track in proportion. Pass `height` to keep the old size.
- A pileup keys the connectors it draws, as the browser's "Connector colors"
  key does, where the pileup was keyed for its reads and bases alone: a
  chain-unit figure, or any pileup with connectors and no read-connection
  band, no longer draws coloured connectors with no key, the grey "Split read
  (segment not in view)" among them. The key lists the rows of `a$keys$arcs`
  whose colors the connectors draw, and a track whose read-connection band is
  shown keys them there, once, as before.
- The engine is jbrowse-components 4cf2846620. A split read's connector whose
  junction passes through a segment the view never fetched is the new
  `readThroughHidden` grey (#2e2e2e on a light theme, #ffffff on a dark one)
  in place of its class color, and the arc colors key lists it as "Split read
  (segment not in view)". The `connectors` table's `color` carries the grey
  with no R change.
- The engine is jbrowse-components 0981854f9b. A curved read connector is
  1.5 px wide, as a straight one is, where it was 1, so the curves draw half
  again as thick as before. The `connectors` table lists a connector between
  two displayed regions whenever its span reaches into a window on screen, so
  a split read's junction from a segment overhanging its region's edge is
  drawn as the browser draws it.
- Every connector draws solid, a junction over segments not in view too,
  as do the read cloud's split-read bars and a wiggle track's rules. The
  geoms read no `dashed` column, and the documentation of the `connectors`
  table drops it.
- A stroke the engine sizes in px draws that many px at the figure's 96 px
  an inch, where it drew three quarters of them: ggplot's `linewidth` counts
  about 0.75 mm, not 1 mm. Connectors, splice gaps, sashimi and
  read-connection arcs, synteny lines and dotplot segments draw a third
  wider, as the browser strokes them.
- The last section's connector curves end above its rows: the engine floors
  each `dip` to half the room between the curve's lower row and the bottom
  of the sections, as the display draws it scrolled to its end, so the
  curves on the lowest rows run flatter. An earlier section's curves run
  down over the sections below it, as the browser draws them, and a track,
  `autoplot(a)` or `jbrowse_stack()`, draws them over the later sections'
  coverage and reads, as the browser paints them last. A connector
  rising over its rows is `kind = "bow"`, where it was a `"curve"` with
  `dip` 0, and a curve floored to `dip` 0 runs along its rows. The engine is
  jbrowse-components 9132fec1fa. A result saved with `saveRDS()` under an
  earlier engine draws its bows flat and its unfloored dips clipped: rerun
  `jbrowse_alignments()`.
- A faceted pileup, `autoplot(a, "pileup")` or `facet_grid(section ~ .)`,
  draws each section's connectors in its own panel, where it drew every
  section's in each, and a panel's y axis spans its own rows.
- An alignments result's `sections` table drops `dip_reserve`, which the
  engine stopped sending: the display keeps no room under a section's rows
  for its connectors' dips, and neither does the pileup band.
- Intron chevrons sit on the display's genome grid, so a gene's isoforms
  stack theirs in columns, and flatten to fit their row: `chevrons` gains
  `half_height`, which the arms are drawn at, and a superCompact row no
  longer spills its chevrons into its neighbours. The engine is
  jbrowse-components eee39904bc.

# ggjbrowse 0.12.0

- `geom_jbrowse_wiggle()` draws abutting bars of one color as one area,
  where it drew a rectangle per bin: a PDF or SVG viewer, or RStudio's pane,
  showed a light seam between bars narrower than a device pixel and washed
  out the track's color. Where a bar widened to a pixel overlaps the next,
  the area takes the taller, as the display paints it.
- Density cells each reach under the next cell of their row, which paints
  over them, so a zoomed-out density track keeps its colors in a PDF or SVG
  viewer rather than washing toward white at every cell's edge.
- `jbrowse_width()` and `jbrowse_height()` size a figure at 96 display
  pixels an inch, the browser's own, where they took 150: a saved figure's
  feature labels print at 8 pt beside the theme's 9 pt titles, as the
  browser draws them, rather than at 5 pt. Panels come out 1.56 times wider,
  whole figures 1.3 to 1.6 times; read the tracks at a smaller `width` (672
  for a 7 inch panel) for a narrower figure.
- `geom_jbrowse_labels()` and `geom_jbrowse_amino_acids()` take
  `geom_text()`'s `check_overlap`, `parse` and `na.rm`, which they dropped.
- `jbrowse_synteny()` and `jbrowse_dotplot()` take a `jbrowse_assembly()`
  or assembly config in `assemblies` for either axis. A whole-genome axis then
  lays its contigs in the assembly's order, and a color by contig deals its
  palette in that order, aliases included, as the view does; with none, the
  axis stays in natural order. A file guessed from its extension takes the
  assemblies' names for its query and target.
- A synteny or dotplot region on a contig the file lacks warns, and
  `regions$missing` says why, in the engine's words: `"ctgZ is not a contig
  of this file, whose contigs are ctgA"`.
- `geom_jbrowse_rules()` draws each of a row layout's rules in every row,
  as the multi-row display does, where it drew none, and draws whatever
  `rules` the engine lists, which is none under density.
- A variants result's `display$height` is the config as written, `NULL`
  where unset, and the result holds the display's own `height` and
  `row_height`, which `jbrowse_stack()` sizes the genotype band by.
- A variants result's `rows$color` is `#rrggbb` whatever CSS form the
  display's `rows$colors` wrote, as `keys$rows` is.
- `jbrowse_synteny()` and `jbrowse_dotplot()` alignments list only the blocks
  a drawn ribbon or segment shows: a block the `filter` drops, or every block
  under an `encoding$opacity` of 0, has no row.
- A synteny or dotplot `display` holding a key the view does not take is an
  error naming the keys it does, where the engine dropped it; a multi-way
  `display` likewise, where it printed a message.
- `jbrowse_features()` refuses a read past `byte_limit` over all its regions,
  as the alignments and variants readers do.

- The engine decides what R copied: the read-connection band's scale
  (`arc_scale`, so an arc's apex keeps clear of the band's edge by half its
  widest stroke and the read cloud's axis reaches 1,000 bp at least), a
  deletion label's and a mismatch letter's opacity, a comparative key's chip
  alpha, the genotype rows' background (drawn under a picked cell color too)
  and height, and the anchor region a multi-way block lies in.
- A feature listed for a label that reaches in from the margin keeps its
  file's fields, and a VCF record there reads, where it errored.
- A record two regions list has its `samples` and `annotations` once.

- The read-connection band hangs from its top under `readConnections`'
  default placement, `"down"`, the read cloud included, and rises from its
  bottom under `"up"`, as the display draws it; the cloud drew upside down.
- `geom_jbrowse_letters()` fades each mismatch letter as its box fades under
  the base-quality encoding, and writes none under 5% opacity; it takes
  `width`, as the box geoms do.
- A multi-way key's chips are opaque, as the display draws them.
- `jbrowse_dotplot()`'s `skipped` is `count`, `total`, `x_chroms` and
  `y_chroms`, each contig list a character vector.

- A locus past its contig's end stops at the end the file or assembly
  states, as the location box cuts it, and one starting past the end is a
  `ggjbrowse_bad_region` error.
- The ruler ticks base N at its left edge, 0-based N - 1, as the view does,
  where the tick sat a base to the right.
- A deletion's length label fades and centres on the part of it in view,
  so one running off the panel keeps its label and a sliver of one in a
  second region loses it.
- `jbrowse_wiggle()` keys the engine's categorical colors, such as a
  threshold scale's bands, in `keys$scores`, and the one-pixel floor of a
  mark is a pixel of the width the track draws at.
- `as.matrix()` of a wiggle result is `NA` in a pixel no bin covers, as the
  display's clustering script writes it, snaps a column count a few ulps
  short of a whole number, and of a result with no bins, or a variants
  result with no cells, returns the matrix where it errored. A record with
  no ALT takes one column, as the display's matrix gives it.
- The genotype rows' grey background draws only while reference calls draw
  no cell, and survives a key two stacked tracks share.
- A VCF record two regions list has its `samples` listed once.
- `geom_jbrowse_ribbons()` and its multi-way kin map any ribbon column, and
  `kind` and `alignment` when no ribbon is thin.
- `jbrowse_multiway()`'s `lanes` keep the row `labels` in `display`, and its
  new `genomes` takes the lanes' assemblies.
- A `MultiWiggleAdapter`'s `bigWigs` may name local files.
- `jbrowse_rows()` loses `groups`, which no reader's display accepts.

- `jbrowse_variants()` on a one-sample VCF lists its records as the display
  draws them, with no genotype row: every record the filters keep, as on a
  sites-only VCF, so a calls VCF with no GT lists its records where it
  listed none. `rows` and `cells` stay empty unless `genotypes$show` is
  `TRUE`, and while no genotype row draws, `minorAlleleFrequency` and
  `missingness` filters test nothing.

- `jbrowse_features()` warns when the layout's rows cannot hold every
  feature in view and some are left out of its tables, with the count; a
  dense track read whole under `heightMode = "grow"` dropped them silently.
- A table the engine always returns that comes back missing is an error
  naming it, where it read as an empty table.

- A multi-way read frames its anchor locus in its contig as the display
  does: it fetches the view's blocks around the window, so `blocks` and
  `ribbons` can run past 0 and `width` for the plot to clip, an alignment's
  `id` and `group` name the fetched block, and the legend and lane order
  cover what was fetched. `jbrowse_multiway(genomes = )` takes the lanes'
  assemblies, which give the anchor's contig its length and stop each lane's
  line at its contig's ends.
- A synteny read drops the ribbons the band culls past its overdraw, and
  `offscreen`, `offscreenContigs` and `offscreenStrip` mark a ribbon whose
  mate lies past the facing row's view, as the band's strip does.

- A locus reads as JBrowse frames it: a window into its whole contig, with
  the view's margin fetched around it, so rows lay out as the display lays
  them out. The tables list what the window shows, plus what a listed row
  draws from just outside it (a read a connector joins, a feature whose
  label reaches in, the bins a line runs in from), and every index between
  tables names a listed row.
- Synteny and dotplot ribbons run to the window's edges, clipped there as
  the band clips them, where they stopped at the requested loci; a ribbon's
  px may fall outside `[0, width]`. The contig comes from the assembly, or
  from the lengths the PAF or chain file states.
- `jbrowse_wiggle()`'s `marks$clip_side` flags a bar its axis clips (1 at
  the top, -1 the bottom) and `clip_strip` gives the strip JBrowse paints
  there; `geom_jbrowse_wiggle()` draws it.
- A deletion that starts before the window fades as it does inside it,
  where it was drawn opaque.
- Alignments rows, connectors and dip reserve come from the display's own
  layout code; a faceted, collapsed pileup puts every read on one row.
- A malformed region (no end, an end before its start) is an error, and a
  refusal over `byte_limit` names the region asked for.

- `jbrowse_variants()`'s `variants$color` is what the records band paints:
  the record's structural-variant class color, or goldenrod (`"#daa520"`)
  for a record with none, where it was the full-dosage genotype color.
  `cells$color` keeps the genotype colors `keys$genotypes` lists.
- A synteny or dotplot result with no color field keys nothing, as the view
  shows no key there; `keys$ribbons` is empty.
- With `coverage = list(show = FALSE)`, `jbrowse_alignments()`'s coverage
  scale is `[0, 0]` with no ticks, as the hidden band draws no axis.
- Rows given as a tree (`rows$tree`) come in the tree's leaf order, as the
  display draws them, where they came in the file's order.
- A multi-way result labels its lanes by `rows$labels` and keeps a chosen
  lane with no alignments in the window.

- Under `unit = "chain"` the `chains` table gives way to `connectors`, every
  connector the pileup draws, and `geom_jbrowse_connectors()` draws each as
  the display does: straight, a curve dipping under its rows or bowing over
  them, or a loop with its arrowhead, placed by the engine at the figure's
  pixels per base, across regions too. `geom_jbrowse_chains()` is its
  deprecated name.
- `jbrowse_alignments()`'s `reads` table drops `category` for `level`, the
  read's value as the color's `scale$domain` names it (`"1"`, `"-1"`,
  `"RL"`, `"short"`, a MAPQ, a tag's value, or `""`). The `arcs` table
  drops `category` for `level`, the `insertSizeAndOrientation` level whose
  color it paints, and `class`, a split read's junction class
  (`"deletion"`, `"duplication"`, `"inversion"`).
- `insertSizeAndOrientation` is the one paired-end read color, ordinal over
  its levels: the `insertSize` and `pairOrientation` color fields are gone,
  and `display = list(normalInsertSize = list(min = 200, max = 600))` pins the
  insert sizes it colors normal.
- `jbrowse_variants()` reads its `display` as a `LinearVariantDisplay`'s,
  the one variant display, and its result's `display$type` says so.
- A variant display's row settings live under `rows`: `unit` is
  `rows$field` (`"sample"` or `"haplotype"`), `rowColor` is `rows$color` for
  a samples file column and `rows$colors` for a color by row name, and
  `rowHeight` is `rows$step`. A haplotype row is named `"<sample> HP1"`,
  `"HP2"`, from 1, and a sample's label or color reaches its haplotypes.
- `jbrowse_rows()` writes a display's `rows`, a named vector of `labels` or
  `colors` as the map the display reads.
- A named vector anywhere in `display` is written as a JSON object, where it
  had lost its names, and a `TRUE` or `FALSE` in a slot named like an array
  slot, such as `rows$axis$labels`, stays a boolean.
- `geom_jbrowse_ribbons()` and `geom_jbrowse_lane_ribbons()` draw a thin
  ribbon one pixel wide, as the band does, where they drew it nearly two;
  `linewidth` widens it.
- A multi-way lane's ruler leaves out a tick label that would run past the
  view's edge, where it drew it cut in half, and a lane names the other
  contigs placing a comparable share (`lanes$also_on`), as the display's
  header does.
- `autoplot()` of a synteny or multi-way result titles each track a named
  list passes as `above` or `below`, as `jbrowse_stack()` titles a named
  track, where it dropped the names.
- The engine is `@jbrowse/tables` 5.0.0-beta.21 at jbrowse-components
  3e7631461b, bundled in `inst/js/jbrowse-tables.js`.

# ggjbrowse 0.11.0

- A CRAM read again in the same session under another assembly decodes its
  bases against that assembly's sequence. A first read against a FASTA that
  spells the contig differently, with no alias table, had left every
  substituted base as N for the rest of the session.
- A CRAM read against a sequence that has no name for its contig warns that
  its bases decode as N, and names the sequence's contigs.
- The engine is `@jbrowse/tables` 5.0.0-beta.18 at jbrowse-components
  d5a0299d00, bundled in `inst/js/jbrowse-tables.js`.

# ggjbrowse 0.10.0

The first tagged release, for reference on GitHub; it is not on CRAN. Install
it with `pak::pak("GMOD/ggjbrowse@v0.10.0")`.

- Readers for BAM and CRAM (`jbrowse_alignments()`), GFF3, GTF, BED and BigBed
  (`jbrowse_features()`), BigWig (`jbrowse_wiggle()`), VCF
  (`jbrowse_variants()`), and PAF, PIF, delta, chain and MashMap
  (`jbrowse_synteny()`), each returning the tables JBrowse draws from.
- A geom per table, `autoplot()` for a whole track, and `jbrowse_stack()` for
  several tracks over one region.
- Display settings in JBrowse 2 v5's spellings, the wiggle display's
  `mark = list(extent = )` included.
- The engine is `@jbrowse/tables` 5.0.0-beta.18, bundled in
  `inst/js/jbrowse-tables.js`.
