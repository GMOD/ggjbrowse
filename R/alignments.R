alignments_adapter <- function(file, index) {
  a <- guess_adapter(file, index, list(
    list(pattern = "\\.cram$", type = "CramAdapter", slot = "cramLocation"),
    list(pattern = "", type = "BamAdapter", slot = "bamLocation",
      index = "BAI")))
  if (a$type == "CramAdapter") {
    a$craiLocation <- index_location(file, index, "CRAI")
  }
  a
}

#' Read a region of a BAM or CRAM file as JBrowse draws it
#'
#' Runs JBrowse's own alignments engine in V8: the reads it fetches, the
#' pileup rows its display packs them into, their mismatches against the
#' reference, their deletions and splice gaps, and the coverage. Coordinates
#' are 0-based, half-open, on the reference.
#'
#' @param file a BAM or CRAM file, a path or a URL; or a JBrowse track's
#'   `adapter` config, as a list
#' @param region the regions to read, read as one view and drawn end to end
#'   on one axis as a JBrowse view lays them out: loci as JBrowse's location
#'   box writes them (`"ctgA:1,001-9,000"`, 1-based and inclusive), contig
#'   names alone for whole contigs, a data frame of `chrom`, `start` and `end`
#'   (0-based, half-open, as BED writes them), or a GRanges. With `NULL`, the
#'   default, the reader reads the whole file: each contig it lists but those
#'   its index shows empty, to the length the file or `assembly` states. A whole
#'   file or contig is refused past 5 million rows in any one table or past
#'   `span_limit`
#' @param assembly the reference: a [jbrowse_assembly()], an assembly as a
#'   JBrowse config's `assemblies` entry writes it, or an indexed FASTA,
#'   plain or bgzipped, or a 2bit alone, path or URL. A CRAM and the
#'   bisulfite layer need its sequence, and a BAM read without an MD tag is
#'   compared against it. `region` may name a contig by any alias it lists,
#'   the engine reads each file under the file's own, and the reader names
#'   the contig in its tables as `region` does
#' @param index the BAI, CSI or CRAI, if not beside `file` under its usual name
#' @param display the display's config, as a track's `displays` entry
#'   writes it for a `LinearAlignmentsDisplay`, which is what JBrowse's
#'   "Export R script" passes. Its main slots:
#'   * `encoding`: what fills each read, its `color`:
#'     `list(color = list(field = "strand"))` (or `"mapq"`,
#'     `"insertSizeAndOrientation"`, `"firstOfPairStrand"`, `"tags.XS"`),
#'     with an optional `scale` (`domain`, `range`) and `legend` (`title`),
#'     e.g. `list(color = list(field = "insertSizeAndOrientation",
#'     scale = list(domain = c("RL"), range = c("teal"))))` to recolor one
#'     level; `list(color = list(value = "purple"))` is one constant color;
#'     unset fills every read plain
#'   * `normalInsertSize`: the insert sizes `"insertSizeAndOrientation"`
#'     colors normal, between short and long, as `list(min = 200, max = 600)`;
#'     unset, each region samples the band from its own pairs
#'   * `filter`: a list of field tests every read, junction or connection
#'     drawn passes, merged with the defaults by field: a SAM flag by
#'     samtools' name, `list(field = "flags.DUP", equal = FALSE)` (unmapped,
#'     QC-failed and duplicate reads are dropped by default),
#'     `list(field = "mapq", gte = 20)`, `list(field = "name", equal = )`,
#'     `list(field = "tags.HP", equal = "1")`, and the read categories
#'     `spliced`, `svSignal` (SV evidence: a split read, an insertion or
#'     deletion of 50 bp or more, or a discordant pair), `alone` and `split`
#'     (`equal = TRUE` keeps only them, `FALSE` drops them); and which
#'     junctions and connections draw: `junction.reads` (`gte`, 2 by
#'     default), `junction.canonical`, `connection.interchrom`,
#'     `connection.offscreen` and `breakpoint.reads`
#'   * `pileup$bases`: the per-base layer painted over the reads,
#'     `list(show = TRUE, encoding = list(color = ))` with `"modifications"`
#'     for the reads' MM/ML base modifications, `"bisulfite"` for the
#'     methylation a bisulfite or EM-seq read shows against `assembly` (a
#'     retained C is methylated, a C read as T is not), or `"baseQuality"` for
#'     each base's Phred score; unset paints none. Under `"modifications"` or
#'     `"bisulfite"` the display greys every mismatched base so the calls
#'     stand out
#'   * `pileup$bases$filter`: which calls that layer draws, a list of field
#'     predicates on `probability` (0 to 1, `gte` or `gt`; 0.1 unwritten),
#'     `context` (`oneOf` any of `"CG"`, `"CHG"` and `"CHH"`, such as
#'     `oneOf = c("CHG", "CHH")` for non-CpG; `"CG"` unwritten, and
#'     `list(field = "context")` takes all three) and `code` (`oneOf` the
#'     type codes drawn; every one unwritten), such as
#'     `list(list(field = "context", oneOf = "CHH"))`
#'   * `pileup$bases$unmodified`: `list(show = TRUE)` adds the unmodified
#'     side in blue: under `"modifications"` every cytosine in context, the
#'     ones the MM tag left implicit included, and under `"bisulfite"` the
#'     unmethylated calls
#'   * `sort`: how the rows are laid out, by one `field`:
#'     `list(field = "position")` (or `"length"`, `"spliced"`, `"split"`,
#'     `"svSignal"`: SV evidence first, split reads above SV-size indels above
#'     discordant pairs), or a column sort, `field` (`"strand"`, `"base"`,
#'     `"mapq"`, `"pairOrientation"`, a tag such as `"tags.HP"`,
#'     `"insertion"`, `"softclip"`, `"hardclip"`) with `pos`, the 0-based
#'     column ranked over
#'   * `facet`: what splits the reads into stacked sections, each laid out on
#'     its own: `list(field = "strand")` (or `"pairOrientation"`,
#'     `"tags.HP"`, ...), with optional `sort` (section keys in stacking
#'     order) and `hidden` (keys left out)
#'   * `unit`: what one row stands for, `"read"`, or `"chain"` for a read
#'     with its mate and split segments on one row joined by connectors.
#'     With no color field set, a chain's reads are colored by
#'     `"insertSizeAndOrientation"`, a split segment by its own strand. A
#'     read whose segments fold back over each other (by 50 bp or more, on
#'     opposite strands) takes two rows, one strand each, joined by elbows,
#'     and such reads are laid out first, those with the forward strand on
#'     the upper row before those with the reverse
#'   * the four bands, each a list with its own `show`:
#'     `coverage` (`height`; `interbase`, whose `filter` on `depth` and
#'     `fraction` picks the positions that get an indicator; `alleles`, whose
#'     `filter` on `fraction`, the share of the depth, picks the alleles
#'     colored, such as `list(list(field = "fraction", gte = 0.2))`);
#'     `pileup` (`mark = list(height = )`, 7, or 3 and 1 for compact and
#'     super-compact,
#'     `mismatches`, `softclips`, `fadeLowFrequency`, ...);
#'     `junctions` (`height`, `placement`, `labels`);
#'     `readConnections` (`show = TRUE` for each mate pair's and split
#'     read's arc, `mark = "rule"` for the read cloud, `height`,
#'     `ordinaryPairs = list(show = FALSE)` to leave out the ordinary pairs,
#'     `encoding = list(color = list(field = ))`),
#'     e.g. `list(coverage = list(show = FALSE),
#'     pileup = list(mark = list(height = 3)))`.
#'     A band or layer set not to show (`coverage`, `pileup` or `junctions`'
#'     `show`, `coverage$interbase$show`, `coverage$alleles$show`) reads as
#'     empty tables.
#'     `pileup$mismatches$show = FALSE` empties `mismatches` and `insertions`
#'     and leaves only the skips in `gaps`, as the display drops those marks
#' @param byte_limit the most compressed bytes the regions may need, refused
#'   off the index before any read is fetched; the whole table is held in
#'   memory
#' @param span_limit the most bp the regions may span in all, refused before
#'   anything is fetched, since the coverage band holds every base of them
#' @param width the pixels the figure spans across the regions, which the
#'   sub-pixel fade and the read-connection band's reach read
#' @return a `jbrowse_alignments` list of data frames, beside the slots
#'   [jbrowse_result] lists:
#'   * `reads`: `read` (the read's key, from 1, which the marks below name
#'     it by), `id` (the record's own id, the same in every call, where its
#'     mates and supplementary segments share its `name`), `start`, `end`,
#'     `row`, `strand`, `mapq`, `flags`, `name`, `insert_size`,
#'     `pair_orientation`, `color` (the fill the display paints, as
#'     `#rrggbb`), `level` (the read's value as the color's `scale$domain`
#'     names it: a level of the colored field such as `"1"`, `"-1"`,
#'     `"short"`, `"RL"` or `"mateUnmapped"`, a MAPQ as a string, a tag's
#'     value, or `""` where the field gives the read none, as under a plain
#'     fill or a modifications tint) and `section`. Over several regions a
#'     read is listed once in each region it
#'     reaches, its copies sharing `read` and `row`
#'   * `mismatches`: `position`, `base`, `read`, `frequency` (how many reads
#'     carry that base there, over the depth), `quality`, `fade`
#'   * `gaps`: `start`, `end`, `length`, `type` (`"deletion"` or `"skip"`),
#'     `read`, `fade`
#'   * `connectors`: each connector the pileup draws, always under
#'     `unit = "chain"` and otherwise under `pileup$connectors$show`: `start`
#'     and `end` (the two ends), `row` and `end_row`, `end_region`, `color`
#'     (the connection's arc color) at `opacity`, `width` (the stroke in px),
#'     `kind` (`"straight"`, `"curve"`, `"bow"`, `"loop"`, or between the two
#'     rows of a folded read an elbow: `"elbowAlongRow"` runs along `row` and
#'     turns at `end`, `"elbowAlongEndRow"` turns at `start` and runs along
#'     `end_row`), `dip` (the px
#'     a curve or loop dips, at most half the room between its lower row and
#'     the bottom of the sections, so a curve in the last section ends above
#'     its last row; 0 for a bow, which rises over its rows, and for a curve floored
#'     flat, which runs along them; the display flattens a curve further
#'     where its ends sit close on screen), `strand`, `end_strand` and
#'     `leading` (which way each end's curve leaves its read), `arrow` (a
#'     loop's arrowhead), and `read` and `mate`; empty otherwise
#'   * `overlaps`: under `unit = "chain"` and a read height of 3 or more,
#'     each span where two reads of one row both align, such as a tandem
#'     duplication's split segments on one strand (a fold's arms sit on two
#'     rows and give none): `start`, `end`, `row`
#'     and the `color` the display fills it with, which is neither
#'     read's color, and the reads' key ends with the display's row for each
#'     kind of overlap drawn; empty otherwise, as the display draws none
#'   * `insertions`: `position`, `length`, `sequence`, `read`, `fade`
#'   * `clips`: `position`, `length`, `type` (`"soft"` or `"hard"`), `read`,
#'     `fade`
#'   * `modifications`: each base modification call the layer paints:
#'     `position`, `read`, `type` (the code, `m` for 5mC), `name`,
#'     `probability` (1 for a bisulfite call), `unmodified` (whether the
#'     call is that the base is not modified), `context` (the cytosine
#'     context, `"CG"`, `"CHG"` or `"CHH"`, of a bisulfite call and of a
#'     5mC or 5hmC call under `"modifications"` with `unmodified`; `""` for
#'     another type's call such as 6mA, for every call under
#'     `"modifications"` without `unmodified`, and for a cytosine whose
#'     context the reference leaves unsettled), and the
#'     `color` and `opacity` the display paints it at; empty without
#'     `display$pileup$bases`
#'   * `qualities`: under `pileup$bases` `"baseQuality"`, each aligned base:
#'     `position`, `read`, `score` (Phred) and the `color` the display
#'     paints it
#'   * `coverage`: `start`, `end`, `depth`, `forward`, `reverse` and
#'     `secondary` (the secondary alignments counted in `depth`), over the
#'     region alone, where the reads reach past it
#'   * `allele_coverage`: the coverage band's stack at each mismatch position,
#'     as the display stacks it: `position`, `base`, `from` and `to` (the
#'     allele's share of the bar, from the bottom) and the `depth` there
#'   * `modification_coverage`: the band's stack of modification states under
#'     `display$pileup$bases`: `position`, `from`, `to`, `depth`, `color`,
#'     `opacity`
#'   * `interbase_coverage`: the band's histogram of the reads' insertions,
#'     soft clips and hard clips at each position, stacked in that order:
#'     `position`, `type` (`"insertion"`, `"softclip"` or `"hardclip"`),
#'     `from` and `to` (in reads, from the band's top), `color`
#'   * `indicators`: the positions the display marks with a triangle, where
#'     those events number over 30% of a depth of 8 reads or more:
#'     `position`, `type` (the most common there), `color`
#'   * `junctions`: the reads' splice gaps merged, each once over every
#'     region, in the order the display paints them, the fewest reads first:
#'     `start`, `end`, `start_region` and `end_region` (the region each end
#'     lies in, counted as `region` is, `NA` for an end in no region; `region`
#'     is the one the junction draws in, its start's, else its end's, else
#'     the first it crosses; `chrom` is the contig its `start` is on, which
#'     is not that region's where the junction draws in its end's, and is
#'     spelled as the file spells it where no region names it),
#'     `count` (the reads supporting it), `strand` (1, -1, or 0 where neither
#'     the reads' tags nor the splice motif says) and `motif` (`"GT-AG
#'     (canonical)"`, `"non-canonical"`, or `""` where the region's sequence
#'     does not cover both ends), `shown` (whether the display draws it:
#'     false under the display's junction filters, and for a junction with an
#'     end in no region of several), `stroke_width` (the stroke in px),
#'     `opacity`, the stroke's alpha, and `start_foot` and `end_foot` (the way
#'     a split junction's breakend foot runs from each end, 1 forward and -1
#'     back: outward for a deletion, inward for a duplication, both the same
#'     way for an inversion; 0 for a splice or a gapped deletion, which draw
#'     none), and `end_chrom`, the contig its `end` is on, spelled as
#'     `chrom` is: `chrom` on every row but a split read joining two contigs,
#'     where it is the other contig, the lesser name taking `start`. Such a
#'     join is shown
#'     only where regions hold both its ends, and has no span, so its
#'     `arc_height` is 0 and its dome rises half as high as its feet lie apart
#'   * `arcs`: under `display$readConnections`, each connection the band draws:
#'     `start` and `end` (its feet), `start_region` and `end_region` (the
#'     region each foot lies in, as a junction's), `shape` (`"arc"`, or the
#'     read cloud's
#'     `"flat"`, `"flatSplit"` for a split read, and `"unplaced"` for one whose
#'     partner is outside the region), `level` (the
#'     `"insertSizeAndOrientation"` level whose color it paints: `"normal"`,
#'     `"long"`, `"short"`, `"RL"`, `"RR"`, `"LL"`, `"interchrom"` or
#'     `"splitSameStrand"`, a split read's arc taking the level of a pair of
#'     its shape, so a deletion's is `"splitSameStrand"`, a duplication's `"RL"` and an
#'     inversion's `"LL"` or `"RR"`), `class` (a split read's junction class
#'     as the `junction.class` filter field names it, `"deletion"`,
#'     `"duplication"` or `"inversion"`; `""` for a pair's arc), `color`,
#'     `opacity`, `y`
#'     (where the band plots it in bp: an arc's radius, or the read cloud's
#'     insert size, jittered as the display jitters it), `span` (the distance
#'     itself), `support` (the reads behind it) and `width` (the stroke in px)
#'   * `arc_ticks`: the interchromosomal ticks: `position`, `support`,
#'     `partners` (the contigs reached), `color`, `width` and `foot` (the way
#'     its breakend foot runs along the band's baseline, 1 forward and -1
#'     back, the side its junction keeps, as `start_foot` does)
#'   * `sections`: under `display$facet`, each section's `key` and `label` in stacking
#'     order; ungrouped, one section labelled `""`
#'
#'   `keys` holds `reads`, `bases` (empty while a modifications or bisulfite
#'   layer greys the bases), `junctions`, `interbase` and `arcs`, and
#'   `y_scale` the coverage band's depth axis, shared by every section.
#'   `band_stack` names the bands the display stacks above the pileup, top to
#'   bottom, by the px each reserves: 0 where a band is hidden, has nothing to
#'   draw or draws over the coverage band.
#'   A read's marks (`mismatches`, `gaps`, `insertions`, `clips`,
#'   `modifications`, `qualities`) name it by `read` and their `region`, and
#'   take its `row` and `section` from `reads` when drawn, so reassigning
#'   `reads$row` moves them; assigning `reads` drops the marks of the reads it
#'   leaves out. The other tables have `section`, a factor in stacking
#'   order, each section's rows starting at 0. Every table has the 1-based
#'   `region` each row was read in, with its `chrom` (a junction's is its
#'   start's), and every mark table
#'   `color`, the color the display paints the mark. The coverage band's
#'   tables, the junctions and the arcs count every read the engine read and
#'   stay as they were when `reads` is filtered: filter with `display =
#'   list(filter = ...)` to recompute them. `fade` is the share of the depth a mark's site holds, zeroed
#'   under the display's depth-dependent threshold, which the pileup fades a
#'   sub-pixel mark by.
#'   `read_pitch` gives the `featureHeight` a read draws at and the
#'   `featureSpacing` under it.
#' @export
#' @examples
#' bam <- system.file("extdata", "gapdh_direct_rna.bam",
#'   package = "ggjbrowse")
#' a <- jbrowse_alignments(bam, "chr12:6,534,201-6,538,700",
#'   display = list(encoding = list(color = list(field = "strand"))))
#' head(a$reads)
#' a$keys$reads
jbrowse_alignments <- function(file, region = NULL, display = NULL,
                               width = DEFAULT_WIDTH, assembly = NULL,
                               index = NULL,
                               byte_limit = 2e8, span_limit = 1e7) {
  adapter <- adapter_of(file, function() alignments_adapter(file, index))
  assembly <- assembly_config(assembly)
  if (adapter$type == "CramAdapter" && !has_sequence(assembly)) {
    stop("a CRAM stores its reads against the reference it was encoded with: ",
      "pass that FASTA or 2bit as `assembly =`", call. = FALSE)
  }
  if (paints_bisulfite(display) && !has_sequence(assembly)) {
    stop("bisulfite calls compare each read's cytosines to the reference: ",
      "pass that FASTA or 2bit as `assembly =`", call. = FALSE)
  }
  regions <- reader_regions(adapter, region, assembly)
  span <- sum(regions$end - regions$start)
  if (is.null(region) && span > span_limit) {
    rlang::abort(sprintf(paste("the whole file spans %s bp over %d contigs,",
      "past `span_limit` (%s bp): pass a region, or raise `span_limit`"),
      format(span, big.mark = ",", scientific = FALSE), nrow(regions),
      format(span_limit, big.mark = ",", scientific = FALSE)),
      class = "ggjbrowse_too_large", limit = "span_limit", call = NULL)
  }
  t <- read_regions("alignments", adapter, regions, assembly, display,
    row_limit = max(WHOLE_FILE_ROWS, span_limit),
    byteLimit = byte_limit, spanLimit = span_limit)
  x <- alignments_result(t, assembly)
  contigs <- unlist(t$readAs$refName)
  x$junctions$region <- junction_region(x$junctions, contigs, regions)
  start_chrom <- in_regions_spelling(x$junctions$ref_name, contigs, regions)
  x$junctions$end_chrom <- in_regions_spelling(x$junctions$end_ref_name,
    contigs, regions)
  x$junctions <- x$junctions[!names(x$junctions) %in% c("ref_name",
    "end_ref_name")]
  x <- in_one_call(x, regions, t, width)
  x$junctions$chrom <- start_chrom
  x$sequence <- if (has_sequence(assembly)) region_bases(assembly, regions)
  x
}

# Each region's reference bases, so the sequence band draws from the result
# alone: NA for a region the assembly cannot read, which warns, as does one
# it holds no bases of
region_bases <- function(assembly, regions) {
  bases <- vapply(seq_len(nrow(regions)), function(i) tryCatch(
    suppressWarnings(jbrowse_sequence(assembly,
      regions[i, c("chrom", "start", "end")])),
    error = function(e) NA_character_), "")
  blank <- is.na(bases) | !nzchar(bases)
  if (any(blank)) {
    warning("the assembly holds no bases of ", loci_text(
      regions[blank, , drop = FALSE]), ", which the ",
      "sequence band leaves blank", call. = FALSE)
  }
  bases
}

alignments_result <- function(t, assembly) {
  sections <- table_of(t, "sections")
  frame <- function(name) {
    d <- table_of(t, name)
    d$section <- factor(d$section, levels = sections$label)
    d
  }
  reads <- frame("reads")
  reads <- cbind(read = reads$key + 1L, reads[names(reads) != "key"])
  names(reads)[names(reads) == "insertSize"] <- "insert_size"
  names(reads)[names(reads) == "pairOrientation"] <- "pair_orientation"
  on_read <- function(name) {
    d <- table_of(t, name)
    d$read <- reads$read[d$read + 1L]
    d$section <- NULL
    d
  }
  mismatches <- on_read("mismatches")
  connectors <- frame("connectors")
  connectors$read <- connectors$key + 1L
  connectors$mate <- connectors$mateKey + 1L
  names(connectors)[names(connectors) == "endRow"] <- "end_row"
  names(connectors)[names(connectors) == "endStrand"] <- "end_strand"
  connectors$end_region <- connectors$endRegion + 1L
  connectors <- connectors[!names(connectors) %in% c("key", "mateKey",
    "endRegion")]
  overlaps <- frame("overlaps")
  gaps <- on_read("gaps")
  gaps$length <- gaps$end - gaps$start
  insertions <- on_read("insertions")
  clips <- on_read("clips")
  modifications <- on_read("modifications")
  qualities <- on_read("qualities")
  coverage <- frame("coverage")
  alleles <- frame("alleleCoverage")
  modification_coverage <- frame("modificationCoverage")
  interbase_coverage <- frame("interbaseCoverage")
  indicators <- frame("indicators")
  junctions <- snake(end_regions(frame("junctions")))
  arcs <- end_regions(frame("arcs"))
  arc_ticks <- frame("arcTicks")
  read_key <- engine_key(t$legend, t$legendTitle)
  arc_key <- engine_key(t$arcLegend, t$arcLegendTitle)
  base_key <- engine_key(t$baseLegend, t$baseLegendTitle)
  interbase_key <- engine_key(t$interbaseLegend, t$interbaseLegendTitle)
  junction_key <- engine_key(t$junctionLegend, t$junctionLegendTitle)
  structure(
    list(reads = reads, mismatches = mismatches, gaps = gaps,
      connectors = connectors,
      overlaps = overlaps,
      insertions = insertions, clips = clips, modifications = modifications,
      qualities = qualities,
      coverage = coverage, allele_coverage = alleles,
      modification_coverage = modification_coverage,
      interbase_coverage = interbase_coverage, indicators = indicators,
      junctions = junctions, arcs = arcs, arc_ticks = arc_ticks,
      sections = sections, display = t$config,
      keys = list(reads = read_key, bases = base_key, arcs = arc_key,
        junctions = junction_key, interbase = interbase_key),
      ramps = ramp_frames(t$ramps), y_scale = y_scale(t$coverageScale),
      fields = list(),
      read_pitch = t$readPitch, glyph = t$glyph, arc_span_max = t$arcSpanMax,
      arc_scale = t$arcScale,
      band_stack = stats::setNames(unlist(t$bandStack$heightPx),
        unlist(t$bandStack$key))),
    primary = "reads",
    class = c("jbrowse_alignments", "jbrowse_result"))
}

#' Read a region of the reference
#'
#' The bases of each region, read through JBrowse's own FASTA or 2bit
#' reader.
#' @param assembly an indexed FASTA, plain or bgzipped, or a 2bit, path or
#'   URL; or a [jbrowse_assembly()], whose aliases a region may then name a
#'   contig by
#' @param region the regions, as a reader's `region` takes them: loci such as
#'   `"chr12:6,534,501-6,534,520"`, contig names for whole contigs, a data
#'   frame of `chrom`, `start` and `end` (0-based, half-open), or a GRanges
#' @return a string of each region's bases, `end - start` of them, or fewer
#'   where the region runs past its contig's end or names a contig the
#'   assembly lacks, which warns
#' @export
#' @examples
#' fa <- system.file("extdata", "gapdh_hg38.fa.gz", package = "ggjbrowse")
#' jbrowse_sequence(fa, "chr12:6,534,501-6,534,520")
jbrowse_sequence <- function(assembly, region) {
  assembly <- assembly_config(assembly)
  regions <- regions_of(region, function() assembly_contigs(assembly),
    canonical_of(assembly))
  bases <- vapply(seq_len(nrow(regions)), function(i) {
    args <- list(region = list(refName = regions$chrom[i],
      start = regions$start[i], end = regions$end[i]), assembly = assembly)
    in_engine(function(ctx) ctx$call("jbrowse.sequence",
      as_engine_json(args), await = TRUE))
  }, "")
  span <- regions$end - regions$start
  short <- which(nchar(bases) < span)
  if (length(short)) {
    warning(paste(sprintf("the assembly holds %s of the %s bases of %s",
      format(nchar(bases[short]), big.mark = ",", trim = TRUE),
      format(span[short], big.mark = ",", trim = TRUE, scientific = FALSE),
      loci_of_layout(regions[short, , drop = FALSE])), collapse = "; "),
      call. = FALSE)
  }
  bases
}

# The region each end of an arc or junction lies in, counted from 1 as
# `region` is, NA for an end in none, where the engine counts from 0 and
# writes -1
end_regions <- function(d) {
  held <- function(region) {
    i <- as.integer(region) + 1L
    replace(i, i < 1L, NA)
  }
  d$startRegion <- held(d$startRegion)
  d$endRegion <- held(d$endRegion)
  names(d)[match(c("startRegion", "endRegion"), names(d))] <-
    c("start_region", "end_region")
  d
}

# Each contig the file names as the regions spell it, where one of them is on
# it, and as the file does where none is
in_regions_spelling <- function(named, contigs, regions) {
  spelled <- regions$chrom[match(named, contigs)]
  as.character(ifelse(is.na(spelled), named, spelled))
}

# The 0-based region a junction draws in: the one holding its start, else its
# end, else the first on its contig that it crosses
junction_region <- function(j, contigs, regions) {
  region <- ifelse(is.na(j$start_region), j$end_region, j$start_region)
  for (k in which(is.na(region))) {
    region[k] <- c(which(contigs == j$ref_name[k] & j$start[k] < regions$end &
      j$end[k] > regions$start), 1L)[1]
  }
  as.integer(region) - 1L
}

# A band's y axis as the display autoscales it: its domain, its type
# (`"linear"`, `"log"` or `"symlog"`), the symlog's constant, its ticks and,
# for the coverage band, the px the display draws it at
y_scale <- function(s) {
  list(domain = unlist(s$domain), type = s$type,
    symlog_constant = s$symlogConstant, ticks = unlist(s$ticks),
    height_px = s$heightPx)
}

# `pileup$bases` paints bisulfite, its color written bare or as `list(field = )`
paints_bisulfite <- function(display) {
  bases <- display$pileup$bases
  color <- if (is.list(bases)) bases$encoding$color
  field <- if (is.list(color)) color$field else color
  is.list(bases) && isTRUE(bases$show) && identical(field, "bisulfite")
}

#' @export
print.jbrowse_alignments <- function(x, ...) {
  cat(sprintf(
    "<jbrowse_alignments> %s, %d reads in %d sections, %d mismatches, %d gaps, %d insertions, %d clips, %d indicators, %d modifications, %d junctions, %d arcs\n",
    loci_text(x$regions), nrow(x$reads),
    nrow(x$sections), nrow(x$mismatches), nrow(x$gaps),
    nrow(x$insertions), nrow(x$clips), nrow(x$indicators),
    nrow(x$modifications), nrow(x$junctions), nrow(x$arcs)))
  invisible(x)
}
