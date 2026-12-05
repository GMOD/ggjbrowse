# Alignments

`jbrowse_alignments(file, region, display, width, assembly)` reads a BAM or
CRAM region through JBrowse's alignments display.

- **Files:** a path or a URL, which `curl` reads in byte ranges. CRAM needs
  `assembly`: a FASTA with its `.fai`, a bgzipped one with its `.fai` and
  `.gzi`, a 2bit, or a `jbrowse_assembly()` naming one.
- **Bands:** the track stacks the display's splice-junction arcs, its
  coverage band with each mismatch position's alleles, and its pileup, each
  read's mismatches, indels and clips faded where the browser fades them.
  `autoplot(a, "pileup")` draws one band alone, as do `"coverage"`,
  `"junctions"` and `"arcs"`. A pileup that draws connectors keys their
  colors under "Connector colors" unless the read-connection band, which
  keys them, is in the track.

## Display settings

`display` is the display's config, written as a JBrowse track config writes
it, so `jbrowse_alignments()` colors, filters, sorts and splits reads as
JBrowse does:

- `encoding = list(color = list(field = "mapq"))`, or
  `list(color = list(field = "insertSizeAndOrientation", scale = list(domain = c("RL"), range = c("teal"))))`,
  which recolors one level. `list(color = list(value = "purple"))` is one
  constant color.
- `normalInsertSize = list(min = 200, max = 600)` pins the insert sizes
  `insertSizeAndOrientation` colors normal; unset, each region samples the
  band from its own pairs.
- `filter = list(list(field = "flags.SECONDARY", equal = FALSE), list(field = "tags.HP", equal = "1"))`
  keeps reads by their flags and tags; its `junctions` and `connections`
  pick the splice junctions and read connections drawn:
  `filter = list(list(field = "junction.reads", gte = 5), list(field = "junction.canonical", equal = TRUE))`.
- `sort = list(field = "base", pos = 122836300)` sorts by the base at a
  position ([a somatic deletion](gallery.md#deletion)).
- `pileup = list(mark = list(height = 3))` packs reads compact
  ([compact reads](gallery.md#compact_reads)).
- `pileup = list(bases = list(show = TRUE, encoding = list(color = "modifications")))` paints MM/ML modification calls
  ([CpG methylation](gallery.md#methylation)).
- `pileup = list(bases = list(show = TRUE, encoding = list(color = "bisulfite")))` paints the methylation bisulfite or
  EM-seq reads show against `assembly`, in the context its
  `filter = list(list(field = "context", oneOf = "CHH"))` names
  ([CHH methylation](gallery.md#bisulfite)). The same `filter` keeps
  modification calls by `probability`, from 0 to 1, and type `code`.
- `readConnections = list(show = TRUE)` adds the read-pair band, an arc per
  mate pair and split read colored by insert size and pair orientation.
  `mark = "rule"` plots each abnormal pair at its insert size instead.
- `unit = "chain"` puts a read's mate or split segments on one row, joined by
  connectors in the connection's color
  ([COLO829 split reads](gallery.md#long_reads_sv)). Where two segments of
  a read overlap on one strand, as at a tandem duplication, `overlaps` holds
  the span both align over. A read that folds back over itself, two segments
  overlapping by 50 bp or more on opposite strands, takes two rows, one
  strand each, joined by elbows: `connectors$kind` is `"elbowAlongRow"`
  (along `row`, turning at `end`) or `"elbowAlongEndRow"` (turning at
  `start`, along `end_row`).
- `facet = list(field = "split")` splits the reads into the display's stacked
  sections, each packed separately
  ([an inversion](gallery.md#inversion)).
- `coverage`, `pileup`, `junctions` and `readConnections` each take the
  band's own `show` and height, as a track config writes them:
  `coverage = list(show = FALSE)`,
  `junctions = list(placement = "below")`,
  `readConnections = list(show = TRUE, ordinaryPairs = list(show = FALSE))`.

Each read comes back on the row the display lays it on, with the fill the
display paints it, and `a$keys$reads` is the display's key. A mismatch,
gap, insertion or clip names its read by `read`, so
`a$reads <- subset(a$reads, mapq >= 20)` drops the filtered reads' marks
too. The coverage band and the junctions keep counting every read; read
again with `display = list(filter = ...)` to recompute them.

The engine decides what each band shows, and `a$display` holds the
resolved config it decided from:

- Every mark comes back with the `color` the display paints it, and
  `a$keys` with the browser's keys and titles, such as "Aggregate arcs".
- `junctions$shown` marks the arcs the junctions band draws, by
  `filter$junctions`, and false for a junction with an end in no region of
  several, which the band leaves out; narrow it with `&` rather than replace
  it. Each arc rises to its `arcHeight` share of the band and
  strokes `strokeWidth` px, which R draws at 96 px an inch, as the browser does.
  The rows come in the order the band paints them, the fewest reads first.
- A split junction's arc ends in two breakend feet, short ticks that run the
  way `startFoot` and `endFoot` say: outward for a deletion, inward for a
  duplication, and both the same way for an inversion.
- A split read joining two contigs is one junction whose end is on
  `endRefName`, the contig as the file spells it; on every other row it names
  the junction's own contig, in the file's spelling where `chrom` follows the
  region's. It is shown only
  where the regions hold both its ends: `start_region` and `end_region` name
  the region each end lies in, counted as `region` is, and are `NA` for an
  end in none. A junction's `chrom` is the contig its `start` is on, also
  where no region holds that start and it is listed in its end's region. It
  has no span, so its `arcHeight`
  is 0 and its dome rises half as high as its feet lie apart in the figure,
  up to the band's top, as JBrowse draws it.
- `allele_coverage$shown` marks the alleles the coverage band stacks, by
  `coverage$alleles$filter`, such as
  `list(list(field = "fraction", gte = 0.2))`.
- `autoplot()` and the geoms draw what these columns say, so editing them
  draws otherwise: `a$junctions$shown <- a$junctions$shown & a$junctions$count >= 5`, or
  `a$mismatches$fade <- 1` to stop a sub-pixel mismatch fading.
