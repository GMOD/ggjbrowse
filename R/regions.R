LOCUS <- "^(.+):([0-9,]+)(-|\\.\\.)([0-9,]+)$"

# A read with no region reads the whole file: each contig the file lists, to
# its length where the file or `assembly` states one, refused past
# WHOLE_FILE_ROWS rows in any one table, which a region read has no need of;
# alignments' coverage holds a row per base, so they cap at `span_limit` too.
# A contig the index shows empty is left out; one it cannot tell about stays.
WHOLE_FILE_ROWS <- 5e6

# The most of the engine's heap a VCF's records may fill, as it estimates
# them. V8 ends R at about 1.4e9 bytes.
HEAP_LIMIT <- 1.2e9

# Each contig a file lists, from 0 to the length the file or `assembly`
# states, its `canonical` name in the assembly, and whether the file's index
# shows records there: `NA` where it cannot tell
file_contigs <- function(adapter, assembly = NULL) {
  args <- list(adapterConfig = adapter)
  args$assembly <- assembly
  r <- call_engine("fileRegions", args)
  d <- region_frame(r)
  d$canonical <- as.character(r$canonical)
  d$has_data <- as.logical(unlist(r$hasData))
  d$length_known <- as.logical(unlist(r$lengthKnown))
  d$end[!d$length_known] <- WHOLE_CONTIG_END
  d
}

# The end read for a contig whose length neither the file nor the assembly
# states: the largest exact double, past any contig's records
WHOLE_CONTIG_END <- 2^53

# A file's regions read to WHOLE_CONTIG_END cut where their records end, so a
# contig of unknown length lays out over what it holds. The engine finds the
# ends without decoding a sample
to_record_ends <- function(regions, adapter, assembly, byte_limit) {
  open <- which(regions$end >= WHOLE_CONTIG_END)
  if (!length(open)) return(regions)
  args <- list(adapterConfig = adapter,
    regions = engine_regions(regions[open, , drop = FALSE]),
    byteLimit = byte_limit)
  args$assembly <- assembly
  ends <- vapply(call_engine("recordEnds", args)$end,
    function(end) as.numeric(end %||% NA), 0)
  regions$end[open] <- pmax(regions$start[open] + 1, ends, na.rm = TRUE)
  regions
}

# The engine's regions as `chrom`, `start` and `end`
region_frame <- function(r) {
  data.frame(chrom = as.character(r$refName), start = as.numeric(r$start),
    end = as.numeric(r$end))
}

# Each contig an assembly config's sequence names, from 0 to its length, and
# its `canonical` name
assembly_contigs <- function(config) {
  r <- call_engine("regions", list(assembly = config))
  d <- region_frame(r)
  d$canonical <- as.character(r$canonical)
  d
}

# Each of `names` as the assembly's canonical name for its contig, through
# its alias file and in any case, as the location box reads it; a name the
# assembly does not know as given
canonical_names <- function(assembly, names) {
  as.character(call_engine("canonicalNames", list(assembly = assembly,
    refNames = names))$canonical)
}

# The canonical_names() of `assembly`, NULL for none
canonical_of <- function(assembly) {
  if (!is.null(assembly)) function(names) canonical_names(assembly, names)
}

# The regions a reader reads, 0-based half-open: those `region` names, or
# each contig the file lists but those its index shows empty where it names
# none. A whole contig, or the whole file, is marked `whole`, which the
# engine caps at WHOLE_FILE_ROWS rows. An end a frame leaves `NA` is the
# contig's end, WHOLE_CONTIG_END where no file or assembly states it.
reader_regions <- function(adapter, region, assembly = NULL) {
  contigs <- memo(function() file_contigs(adapter, assembly))
  regions <- if (is.null(region)) {
    all <- contigs()
    all <- all[!all$has_data %in% FALSE, c("chrom", "start", "end")]
    if (!nrow(all)) {
      rlang::abort("the file holds no records: pass a region to read it empty",
        class = "ggjbrowse_bad_region", call = NULL)
    }
    rownames(all) <- NULL
    structure(all, whole = TRUE)
  } else {
    regions_of(region, function() {
      file <- contigs()[c("chrom", "start", "end", "canonical")]
      if (is.null(assembly)) return(file)
      rbind(file, assembly_contigs(assembly))
    }, canonical_of(assembly))
  }
  open <- is.na(regions$end)
  if (any(open)) {
    file <- contigs()
    regions$end[open] <- file$end[contig_index(regions$chrom[open], file,
      canonical_of(assembly))]
    regions$end[is.na(regions$end)] <- WHOLE_CONTIG_END
  }
  if (is.null(region)) regions
  else within_contigs(regions, contigs(), canonical_of(assembly))
}

# Regions cut at the end of a contig whose length the file or assembly
# states, as the location box cuts a locus past it; refused where one starts
# past that end
within_contigs <- function(regions, file, canonical = NULL) {
  size <- file$end[contig_index(regions$chrom, file, canonical)]
  known <- !is.na(size) & size < WHOLE_CONTIG_END
  past <- which(known & regions$start >= size)
  if (length(past)) {
    rlang::abort(sprintf("the region %s starts past the end of %s, %s bp long",
      loci_of_layout(regions[past[1], ]), regions$chrom[past[1]],
      format(size[past[1]], big.mark = ",", scientific = FALSE)),
      class = "ggjbrowse_bad_region", call = NULL)
  }
  regions$end[known] <- pmin(regions$end[known], size[known])
  regions
}

# Regions as the engine's `regions` argument names them
engine_regions <- function(regions) {
  data.frame(refName = regions$chrom, start = regions$start, end = regions$end)
}

# The engine's `table` read of `regions`, as reader_regions() gives them,
# named in `assembly` and drawn under `display`, with the reader's own args
# in `...`; a whole file's read caps its rows at `row_limit`
read_regions <- function(table, adapter, regions, assembly, display = NULL,
                         row_limit = WHOLE_FILE_ROWS, ...) {
  args <- list(adapterConfig = adapter, regions = engine_regions(regions),
    ...)
  args$assembly <- assembly
  if (isTRUE(attr(regions, "whole"))) args$rowLimit <- row_limit
  args$display <- display_config(display)
  call_engine(table, args)
}

# Regions as 0-based half-open `chrom`, `start` and `end`, from loci as
# JBrowse's location box writes them ("ctgA:1,001-9,000", 1-based and
# inclusive), contig names alone for the whole contig at the length
# `contigs()` lists, a data frame of `chrom`, `start` and `end`, or a GRanges;
# loci in one string are split at whitespace, as the location box splits
# them; refused where none is given, or one lacks its chrom or start, or is
# empty, reversed or starts before the contig. A contig name `contigs()`
# lacks matches its `canonical` column through `canonical()`, so "12" reads a
# file's chr12 under an assembly aliasing them, and keeps the name it was
# given. An end left `NA` is its reader's to resolve or refuse.
regions_of <- function(region, contigs = NULL, canonical = NULL) {
  regions <- parsed_regions(region, contigs, canonical)
  unnamed <- is.na(regions$chrom) | is.na(regions$start)
  bad <- which(unnamed | regions$start < 0 |
    (!is.na(regions$end) & regions$end <= regions$start))
  if (!nrow(regions) || length(bad)) {
    first <- regions[bad[1], ]
    rlang::abort(if (!nrow(regions)) "the region frame has no rows"
      else if (unnamed[bad[1]]) sprintf("row %d of the region frame has no %s",
        bad[1], if (is.na(first$chrom)) "chrom" else "start")
      else sprintf("the region %s is %s", loci_of_layout(first),
        if (first$start < 0) "before the contig's first base, 1"
        else if (first$end == first$start) paste(
          "empty: its 0-based start and end are both",
          format(first$start, big.mark = ",", scientific = FALSE))
        else "reversed"), class = "ggjbrowse_bad_region",
      call = NULL)
  }
  regions
}

parsed_regions <- function(region, contigs = NULL, canonical = NULL) {
  if (inherits(region, "GRanges")) {
    d <- as.data.frame(region)
    return(data.frame(chrom = as.character(d$seqnames), start = d$start - 1,
      end = as.numeric(d$end)))
  }
  if (is.data.frame(region)) return(region_table(region))
  if (is.factor(region)) region <- as.character(region)
  if (is.character(region)) region <- unlist(strsplit(trimws(region), "\\s+"))
  if (!is.character(region) || !length(region)) {
    rlang::abort(paste("a region is a locus such as \"ctgA:1,001-9,000\", a",
      "contig name, a data frame of chrom, start and end (0-based,",
      "half-open), or a GRanges"), class = "ggjbrowse_bad_region",
      call = NULL)
  }
  m <- regmatches(region, regexec(LOCUS, region))
  locus <- lengths(m) > 0
  number <- function(i) as.numeric(gsub(",", "", vapply(m[locus], `[`, "", i)))
  out <- data.frame(chrom = region, start = NA_real_, end = NA_real_)
  out$chrom[locus] <- vapply(m[locus], `[`, "", 2)
  out$start[locus] <- number(3) - 1
  out$end[locus] <- number(5)
  if (all(locus)) return(out)
  known <- if (is.null(contigs)) NULL else contigs()
  at <- contig_index(region[!locus], known, canonical)
  if (anyNA(at)) {
    unknown <- region[!locus][is.na(at)][1]
    rlang::abort(if (grepl("^.+:[0-9,]+$", unknown)) sprintf(paste("\"%s\"",
      "names one position, but a locus needs a start and an end, such as",
      "\"ctgA:1,001-9,000\""), unknown)
      else sprintf(paste("\"%s\" is neither a locus such as",
      "\"ctgA:1,001-9,000\" nor a contig of the file%s"),
      unknown, if (length(known$chrom)) paste0(
        ", whose contigs are ", paste(utils::head(unique(known$chrom), 20),
          collapse = ", ")) else ""), class = "ggjbrowse_bad_region",
      call = NULL)
  }
  out$start[!locus] <- known$start[at]
  out$end[!locus] <- known$end[at]
  structure(out, whole = TRUE)
}

# Each of `names` as its row in `known`, a frame of `chrom` and
# `canonical`: by its own name, else by `canonical`'s name for it; NA for a
# contig `known` lacks
contig_index <- function(names, known, canonical = NULL) {
  at <- match(names, known$chrom)
  if (anyNA(at) && !is.null(canonical)) {
    alias <- is.na(at)
    at[alias] <- match(canonical(names[alias]), known$canonical)
  }
  at
}

# A data frame of regions as `chrom`, `start` and `end`, refused where it
# reads as 1-based: a GRanges' `seqnames`, or a `width` of end - start + 1
region_table <- function(region) {
  width <- if ("width" %in% names(region)) region[["width"]]
  closed <- !is.null(width) && nrow(region) &&
    isTRUE(all(width == region[["end"]] - region[["start"]] + 1))
  if ("seqnames" %in% names(region) || closed) {
    rlang::abort(paste0("a region frame is 0-based and half-open, chrom, ",
      "start and end, as BED writes it, but this one reads as 1-based (",
      if (closed) "its width is end - start + 1" else "it has seqnames",
      "): pass the GRanges itself, or subtract 1 from start"),
      class = "ggjbrowse_bad_region",
      call = NULL)
  }
  missing <- setdiff(c("chrom", "start", "end"), names(region))
  if (length(missing)) {
    rlang::abort(paste0("a region frame names chrom, start and end, ",
      "0-based and half-open; this one lacks ", paste(missing,
        collapse = ", ")), class = "ggjbrowse_bad_region",
      call = NULL)
  }
  data.frame(chrom = as.character(region[["chrom"]]),
    start = as.numeric(region[["start"]]), end = as.numeric(region[["end"]]))
}

# Several regions end to end on one axis: each spans its width in bp, a gap
# of `gap_frac` of the axis between them; the first keeps its own
# coordinates, so one region is drawn at its genomic position. JBrowse's
# views lay regions out with no gap and paint a 3 px bar over each seam; a
# stack keeps a gap, so labels either side of it stay apart, and paints the
# bar in it (genomic_x()), while a comparative axis lays its regions as the
# synteny and dotplot workers do, with none.
region_layout <- function(regions, gap_frac = 0.012) {
  w <- regions$end - regions$start
  gap <- if (gap_frac > 0) max(1, round(sum(w) * gap_frac)) else 0
  regions$offset <- regions$start[1] + utils::head(cumsum(c(0, w + gap)),
    length(w))
  regions$cum_start <- regions$offset
  regions$cum_end <- regions$offset + w
  regions
}

# Each region's missing-contig message, "" or NULL where the file has the
# region's contig: an error where no region's contig is the file's, and else
# one warning naming the contigs that read empty
check_missing <- function(messages, chrom) {
  missing <- vapply(messages, function(m) m %||% "", "")
  if (length(missing) && all(missing != "")) {
    rlang::abort(missing[1], class = "ggjbrowse_missing_contig", call = NULL)
  }
  lacking <- unique(chrom[missing != ""])
  said <- if (length(lacking) == 1) missing[missing != ""][1]
    else if (length(lacking) > 1) {
      sprintf(paste("%d contigs are not the file's and read empty: %s;",
        "regions$missing says why"), length(lacking), paste(c(
          utils::head(lacking, 5), if (length(lacking) > 5)
            sprintf("and %d more", length(lacking) - 5)), collapse = ", "))
    }
  if (length(said)) warning(said, call. = FALSE)
  structure(missing, warning = said)
}

# A result the engine `t` read over every region in one call, laid out for
# `width` px: each row of a table the engine numbers by its 0-based `region`
# gets its 1-based `region`, and its contig where the row has coordinates of
# its own, `regions` lays the regions on one axis, each with its
# missing-contig message, and `warnings` holds what the engine warned of
in_one_call <- function(x, regions, t, width) {
  missing <- check_missing(lapply(seq_len(nrow(regions)), function(i)
    t$missingContigs[[i]]), regions$chrom)
  cls <- class(x)
  x <- unclass(x)
  for (name in names(x)) {
    d <- x[[name]]
    if (!is.data.frame(d) || is.null(d$region)) next
    i <- as.integer(d$region) + 1L
    d$region <- NULL
    if (!is.null(d$start) || !is.null(d$position)) {
      d$chrom <- regions$chrom[i]
    }
    d$region <- i
    x[[name]] <- d
  }
  layout <- region_layout(regions[c("chrom", "start", "end")])
  layout$missing <- as.vector(missing)
  x$regions <- layout
  x$width <- width
  x$warnings <- unique(c(character(0), unlist(t$warnings),
    attr(missing, "warning")))
  structure(x, class = cls)
}

# The x range a result's regions span on its axis
xlim_of <- function(x) c(min(x$regions$cum_start), max(x$regions$cum_end))

# A result's tables as its geoms draw them, on the axis that lays several
# regions end to end, each table marked so it moves once. One region's
# tables draw where they are.
on_axis <- function(x) {
  if (inherits(x, "jbrowse_synteny")) return(synteny_on_axis(x))
  if (inherits(x, "jbrowse_dotplot")) return(dotplot_on_axis(x))
  if (inherits(x, "jbrowse_multiway")) return(multiway_on_axis(x))
  if (inherits(x, "jbrowse_variants")) x <- in_row_order(x)
  if (inherits(x, "jbrowse_wiggle")) x <- in_source_order(x)
  cls <- class(x)
  families <- families_of(x)
  x <- unclass(x)
  r <- x$regions
  for (name in names(x)) {
    if (!is.data.frame(x[[name]]) || name == "regions") next
    x[[name]] <- if (name %in% c("arcs", "junctions"))
      arcs_on_axis(x[[name]], r)
    else if (name == "connectors") connectors_on_axis(x[[name]], r)
    else frame_on_axis(x[[name]], r)
  }
  structure(joined(x, families), class = cls, on_axis = TRUE)
}

is_on_axis <- function(d) isTRUE(attr(d, "on_axis"))

# A contig's name without a chr prefix, with UCSC's M as Ensembl's MT, so
# chr1 and 1 compare equal, as do chrM and MT
bare_contig <- function(x) {
  x <- sub("^chr", "", as.character(x), ignore.case = TRUE)
  ifelse(toupper(x) == "M", "MT", x)
}

in_regions <- function(d, regions) {
  lo <- d[["start"]] %||% d[["position"]]
  hi <- d[["end"]] %||% (lo + 1)
  at <- lapply(seq_len(nrow(regions)), function(i) which(
    bare_contig(d[["chrom"]]) == bare_contig(regions$chrom[i]) & hi > regions$start[i] &
      lo < regions$end[i]))
  rows <- unlist(at)
  out <- d[rows, , drop = FALSE]
  out$region <- rep(seq_len(nrow(regions)), lengths(at))
  rownames(out) <- NULL
  out
}

# Whether `d` names its rows' regions of `regions` in a `region` column
has_regions <- function(d, regions) {
  is.numeric(d[["region"]]) && all(d[["region"]] %in% seq_len(nrow(regions)))
}

# A read connection or splice junction with each foot on the axis in the
# region the engine names it by (`startRegion`, `endRegion`), so one across
# two regions arcs over the gap between them, and a foot outside every region
# at the edge of the connection's own region. A connection between two
# contigs has no genomic radius, so its dome rises half as high as its feet
# lie apart on the axis, as the display draws it.
arcs_on_axis <- function(d, regions) {
  if (is_on_axis(d) || !has_regions(d, regions)) return(d)
  if (nrow(regions) == 1) return(structure(d, on_axis = TRUE))
  r <- regions
  place <- function(pos, foot) {
    i <- ifelse(foot >= 0, foot + 1L, d$region)
    on_offsets(r, i, pmin(pmax(pos, r$start[i]), r$end[i]))
  }
  d$start <- place(d$start, d$startRegion)
  d$end <- place(d$end, d$endRegion)
  if (!is.null(d$y)) {
    across <- across_contigs(d, r)
    d$y[across] <- abs(d$end[across] - d$start[across]) / 2
  }
  structure(d, on_axis = TRUE)
}

# Whether each of `d`'s arcs has its feet in regions of two contigs
across_contigs <- function(d, regions) {
  chrom <- function(region) regions$chrom[pmax(region, 0) + 1L]
  d$startRegion >= 0 & d$endRegion >= 0 &
    chrom(d$startRegion) != chrom(d$endRegion)
}

# The connectors on that axis: each end moved by its own region's offset and
# never cut, as the engine places each end inside its region, so a connector
# whose ends sit in two regions spans the gap between them
connectors_on_axis <- function(d, regions) {
  if (is_on_axis(d) || !has_regions(d, regions)) return(d)
  if (nrow(regions) == 1) return(structure(d, on_axis = TRUE))
  r <- regions
  d$start <- on_offsets(r, d$region, d$start)
  d$end <- on_offsets(r, d$end_region, d$end)
  structure(d, on_axis = TRUE)
}

# A position in a region on the axis that lays the regions at their offsets
on_offsets <- function(r, i, at) at - r$start[i] + r$offset[i]

# A table's rows on the axis `regions` lays end to end: each moved by its
# region's offset, a span cut to its region and a mark outside it dropped, so
# nothing draws over the gap into the next region. A frame naming no region
# but a `chrom` takes each region its rows overlap.
frame_on_axis <- function(d, regions) {
  if (is_on_axis(d)) return(d)
  if (!has_regions(d, regions)) {
    if (is.null(d[["chrom"]]) || is.null(d[["start"]] %||% d[["position"]])) {
      return(d)
    }
    d <- in_regions(d, regions)
  }
  if (nrow(regions) == 1) return(structure(d, on_axis = TRUE))
  r <- regions
  span <- !is.null(d[["start"]]) && !is.null(d[["end"]])
  if (span) {
    d <- d[d$end > r$start[d$region] & d$start < r$end[d$region], ,
      drop = FALSE]
    d$start <- pmax(d$start, r$start[d$region])
    d$end <- pmin(d$end, r$end[d$region])
  }
  for (point in c(if (!span) "start", "position")) {
    if (is.null(d[[point]])) next
    d <- d[d[[point]] >= r$start[d$region] &
      d[[point]] < r$end[d$region], , drop = FALSE]
  }
  for (column in intersect(c("start", "end", "position"), names(d))) {
    d[[column]] <- on_offsets(r, d$region, d[[column]])
  }
  structure(d, on_axis = TRUE)
}
