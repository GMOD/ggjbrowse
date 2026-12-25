# Features held in R going in, a GRanges or a data frame, and a reader's
# tables coming out as a GRanges. Bioconductor counts from 1 and writes a
# strand + or -, where every table here is 0-based with a strand of 1 or -1.

# The most features held in R a reader takes. All of them cross into V8
# whatever the region, which takes seconds at this many and minutes at a
# million, and R cannot interrupt it.
HELD_ROWS <- 2e5

# A GRanges or a data frame as features a reader draws: `spans`, their
# `chrom`, `start` and `end` (0-based, half-open) and `strand` (1, -1 or 0),
# and `own`, the caller's other columns; NULL for anything else
held_features <- function(x) {
  if (inherits(x, "GRanges")) {
    d <- as.data.frame(unname(methods::as(x, "GRanges")), optional = TRUE)
    if (is.null(d[["name"]])) d$name <- names(x)
    spans <- granges_spans(x)
    placing <- c("seqnames", "start", "end", "width", "strand")
  } else if (is.data.frame(x)) {
    d <- as.data.frame(x)
    spans <- region_table(d, "a frame of features")
    placing <- c("chrom", "start", "end", "strand")
  } else {
    return(NULL)
  }
  if (is.null(d[["name"]])) d$name <- d[["Name"]]
  if (nrow(d) > HELD_ROWS) {
    rlang::abort(sprintf(paste("%s features held in R, past the %s a reader",
      "takes: keep those near the region, as `subsetByOverlaps(x, region)`",
      "does for a GRanges, or read them from a file"),
      format(nrow(d), big.mark = ","), format(HELD_ROWS, big.mark = ",",
        scientific = FALSE)), class = "ggjbrowse_too_large", limit = "rows",
      call = NULL)
  }
  bad <- which(is.na(spans$chrom) | is.na(spans$start) | is.na(spans$end) |
    spans$end < spans$start)
  if (length(bad)) {
    rlang::abort(sprintf(paste("row %d of the features lacks its chrom, start",
      "or end, or ends before it starts"), bad[1]),
      class = "ggjbrowse_bad_region", call = NULL)
  }
  strand <- as.character(d[["strand"]] %||% rep("*", nrow(d)))
  spans$strand <- (strand %in% c("+", "1")) - (strand %in% c("-", "-1"))
  list(spans = spans, own = d[setdiff(names(d), placing)])
}

# A GRanges' ranges, or a GPos' positions, as 0-based half-open `chrom`,
# `start` and `end`
granges_spans <- function(x) {
  d <- as.data.frame(unname(methods::as(x, "GRanges")))
  data.frame(chrom = as.character(d$seqnames), start = d$start - 1,
    end = as.numeric(d$end))
}

# The adapter config listing `held`'s features inline, each keyed by its row.
# They are JSON already, written a column at a time: jsonlite takes ten times
# as long over a list per feature
held_adapter <- function(held) {
  sendable <- function(column) !is.list(column) ||
    all(vapply(column, function(v) is.atomic(v) || is.null(v), NA))
  d <- held$own[vapply(held$own, sendable, NA)]
  d[] <- lapply(d, function(column) {
    if (is.numeric(column)) as.numeric(column)
    else if (is.logical(column) || is.list(column)) column
    else as.character(column)
  })
  d$subfeatures <- NULL
  d$uniqueId <- as.character(seq_len(nrow(d)))
  d$refName <- held$spans$chrom
  d[c("start", "end", "strand")] <- held$spans[c("start", "end", "strand")]
  list(type = "FromConfigAdapter", features = jsonlite::toJSON(d,
    dataframe = "rows", auto_unbox = TRUE, digits = I(17)))
}

# The caller's own columns for the features whose `id`s the engine returned,
# as the caller holds them, since a factor, a date or a list would come back
# from the engine as text; one of `taken`'s names takes `attr_<name>`
held_columns <- function(held, id, taken) {
  own <- held$own[as.integer(id), setdiff(names(held$own),
    c("name", "type")), drop = FALSE]
  clash <- names(own) %in% c(taken, ADDED_COLUMNS)
  names(own)[clash] <- paste0("attr_", names(own)[clash])
  rownames(own) <- NULL
  own
}

# A data frame made from a GRanges, as a plot's layer holds one, with the
# `chrom` and 0-based `start` every table here has, and no `region`, which
# would name one of the plot's; any other as it is
from_granges_frame <- function(d) {
  if (is.null(d[["seqnames"]]) || !is.null(d[["chrom"]]) ||
    is.null(d[["start"]])) return(d)
  d$chrom <- as.character(d$seqnames)
  d$start <- d$start - 1
  d$region <- NULL
  d
}

# The names GRanges keeps for itself, which no metadata column takes
GRANGES_NAMES <- c("seqnames", "ranges", "strand", "seqlevels", "seqlengths",
  "isCircular", "start", "end", "width", "element")

#' A table as a GRanges
#'
#' Any table of a reader's result with coordinates, as the GRanges
#' Bioconductor's functions take: counted from 1, its strand `+`, `-` or `*`,
#' and its other columns as metadata columns, one GRanges keeps for itself,
#' such as `width`, as `attr_width`. A table of bases with a `position`, such
#' as `mismatches`, gives the one base there, which for an insertion or a clip
#' is the base after it.
#'
#' A row joining two places spans no range, so `arcs`, `connectors` and a
#' junction between two contigs are refused: keep the junctions within one
#' contig with `subset(a$junctions, end_chrom == chrom)`.
#' @param table a data frame of a result, such as `a$reads`, with `chrom` and
#'   `start` and `end`, or `position`
#' @return a GRanges, which needs the GenomicRanges package
#' @export
#' @examplesIf requireNamespace("GenomicRanges", quietly = TRUE)
#' bam <- system.file("extdata", "gapdh_direct_rna.bam",
#'   package = "ggjbrowse")
#' a <- jbrowse_alignments(bam, "chr12:6,534,201-6,538,700")
#' jbrowse_granges(a$reads)
jbrowse_granges <- function(table) {
  rlang::check_installed("GenomicRanges")
  if (!is.data.frame(table)) {
    stop("jbrowse_granges() takes one of a result's tables, such as ",
      "`a$reads`, not a ", class(table)[1], call. = FALSE)
  }
  d <- as.data.frame(table)
  start <- d[["start"]] %||% d[["position"]]
  end <- if (is.null(d[["start"]])) start + 1 else d[["end"]]
  if (is.null(d[["chrom"]]) || is.null(start) || is.null(end)) {
    stop("a GRanges needs `chrom` and `start` and `end`, or `position`, ",
      "which this table lacks", call. = FALSE)
  }
  # `arcs`, `connectors` and `junctions` name the region of each end
  joins <- !is.null(d[["end_region"]])
  if (joins && (is.null(d[["end_chrom"]]) || any(d$end_chrom != d$chrom))) {
    stop("a row joining two places spans no range: keep junctions with ",
      "`end_chrom == chrom`", call. = FALSE)
  }
  strand <- d[["strand"]] %||% rep(0, nrow(d))
  if (is.numeric(strand)) strand <- c("-", "*", "+")[strand + 2]
  own <- d[setdiff(names(d), c("chrom", "start", "end", "strand"))]
  # an empty column of no known type
  own[] <- lapply(own, function(column) {
    if (inherits(column, "vctrs_unspecified")) logical(0) else column
  })
  taken <- names(own) %in% GRANGES_NAMES
  names(own)[taken] <- paste0("attr_", names(own)[taken])
  GenomicRanges::GRanges(as.character(d$chrom),
    IRanges::IRanges(as.numeric(start) + 1, as.numeric(end)),
    as.character(strand), own)
}
