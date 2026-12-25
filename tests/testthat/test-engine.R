extdata <- function(f) system.file("extdata", f, package = "ggjbrowse")
bam <- system.file("extdata", "volvox-sorted.bam", package = "ggjbrowse")

test_that("a handler that catches an engine warning leaves the engine working", {
  caught <- tryCatch(
    jbrowse_alignments(bam, "ctgA:1,001-9,000", display = list(colour = "red")),
    warning = function(w) conditionMessage(w))
  expect_match(caught, "does not declare colour")
  expect_gt(nrow(jbrowse_alignments(bam, "ctgA:1,001-9,000")$reads), 0)
})

test_that("an adapter guess ignores a URL's query", {
  expect_equal(alignments_adapter("https://host/x.cram?token=abc", NULL)$type,
    "CramAdapter")
  expect_equal(alignments_adapter("https://host/x.bam?token=abc", NULL)$type,
    "BamAdapter")
  expect_equal(sequence_adapter("https://host/x.2bit?x=1")$type,
    "TwoBitAdapter")
  expect_equal(sequence_adapter("https://host/x.fa.gz?x=1")$type,
    "BgzipFastaAdapter")
})

test_that("an index beside a URL takes the URL's query after its extension", {
  bam <- alignments_adapter("https://host/x.bam?token=abc", NULL)
  expect_equal(bam$index$location$uri, "https://host/x.bam.bai?token=abc")
  cram <- alignments_adapter("https://host/x.cram?token=abc", NULL)
  expect_equal(cram$craiLocation$uri, "https://host/x.cram.crai?token=abc")
  fasta <- sequence_adapter("https://host/x.fa.gz?x=1")
  expect_equal(c(fasta$faiLocation$uri, fasta$gziLocation$uri),
    c("https://host/x.fa.gz.fai?x=1", "https://host/x.fa.gz.gzi?x=1"))
  vcf <- features_adapter("https://host/x.vcf.gz?x=1",
    "https://host/x.vcf.gz.csi?x=1")
  expect_equal(vcf$index$indexType, "CSI")
  expect_equal(beside("https://host/x.bam#part", ".bai"),
    "https://host/x.bam.bai#part")
  expect_equal(features_adapter("https://host/x.vcf.gz#part", NULL)$type,
    "VcfTabixAdapter")
  expect_equal(bare_name("/data/a?b.vcf.gz"), "/data/a?b.vcf.gz")
})

test_that("a local file with only a .csi beside it reads through that index", {
  dir <- withr::local_tempdir()
  vcf <- file.path(dir, "x.vcf.gz")
  file.create(c(vcf, paste0(vcf, ".csi")))
  index <- features_adapter(vcf, NULL)$index
  expect_equal(index$indexType, "CSI")
  expect_match(index$location$uri, "x\\.vcf\\.gz\\.csi\\?")
  file.create(paste0(vcf, ".tbi"))
  expect_equal(features_adapter(vcf, NULL)$index$indexType, "TBI")
})

test_that("a file or index that is not there stops naming it", {
  dir <- withr::local_tempdir()
  file.copy(bam, dir)
  copy <- file.path(dir, basename(bam))
  expect_error(jbrowse_alignments(copy, "ctgA:1-1000"), paste0(
    "has no BAI index beside it, as volvox-sorted.bam.bai, volvox-sorted.bai ",
    "or volvox-sorted.bam.csi: pass its index as `index =`"),
    class = "ggjbrowse_missing_file")
  vcf <- file.path(dir, "x.vcf.gz")
  file.copy(extdata("1000g_dcst2.vcf.gz"), vcf)
  expect_error(jbrowse_variants(vcf, "chr1:1-1000"),
    "x.vcf.gz has no TBI index beside it.*`tabix`",
    class = "ggjbrowse_missing_file")
  expect_error(jbrowse_alignments(file.path(dir, "nope.bam"), "ctgA:1-1000"),
    "there is no file .*nope.bam", class = "ggjbrowse_missing_file")
  expect_error(jbrowse_features(extdata("nope.gff3.gz"), "ctgA:1-1000"),
    "system.file\\(\\) gives for a file that is not there",
    class = "ggjbrowse_missing_file")
  expect_error(jbrowse_alignments(bam, "ctgA:1-1000",
    index = file.path(dir, "nope.bai")), "passed as `index =`, is not there",
    class = "ggjbrowse_missing_file")
})

test_that("a BAM's index named as Picard names it, x.bai, is found", {
  dir <- withr::local_tempdir()
  copy <- file.path(dir, "x.bam")
  file.copy(bam, copy)
  file.copy(paste0(bam, ".bai"), file.path(dir, "x.bai"))
  expect_match(alignments_adapter(copy, NULL)$index$location$uri,
    "/x\\.bai\\?")
  expect_equal(nrow(jbrowse_alignments(copy, "ctgA:1-1000")$reads),
    nrow(jbrowse_alignments(bam, "ctgA:1-1000")$reads))
})

test_that("a file whose name has no extension is not its own index", {
  copy <- file.path(withr::local_tempdir(), "reads")
  file.copy(bam, copy)
  expect_error(jbrowse_alignments(copy, "ctgA:1-1000"),
    "reads has no BAI index beside it", class = "ggjbrowse_missing_file")
  file.create(paste0(copy, ".csi"))
  expect_match(alignments_adapter(copy, NULL)$index$location$uri,
    "/reads\\.csi\\?")
})

test_that("the engine holds no range's bytes once a read returns", {
  jbrowse_alignments(bam, "ctgA:1-1000")
  expect_null(engine()$get("ggjbrowseRange"))
  expect_error(jbrowse_alignments(file.path(withr::local_tempdir(),
    "nope.bam"), "ctgA:1-1000"), class = "ggjbrowse_missing_file")
  expect_null(engine()$get("ggjbrowseRange"))
})

test_that("a nested column reads as a list column, a missing row NA", {
  wire <- jsonlite::fromJSON(paste0('{"t": {"n": [1, 2, 3], "x": {"$list": ',
    '{"lengths": [2, -1, 1], "values": [4, 5, 6]}}}}'), simplifyVector = TRUE,
    simplifyDataFrame = FALSE)
  d <- as_frame(from_wire(wire, NULL)$t)
  expect_equal(nrow(d), 3)
  expect_identical(d$x, list(c(4L, 5L), NA_integer_, 6L))
  same <- from_wire(list(x = list("$list" = list(lengths = c(2L, 2L),
    values = c("a", "b", "c", "d")))), NULL)
  expect_identical(same$x, list(c("a", "b"), c("c", "d")))
})

test_that("numbers read off the engine's bytes, NA where it wrote none", {
  bytes <- c(
    writeBin(c(7L, NA, -3L), raw(), size = 4, endian = "little"),
    writeBin(c(0.5, NA), raw(), size = 8, endian = "little"),
    writeBin(c(1L, 0L, NA), raw(), size = 4, endian = "little"),
    writeBin(c(1L, -1L, 0L), raw(), size = 4, endian = "little"))
  con <- rawConnection(bytes)
  on.exit(close(con))
  wire <- jsonlite::fromJSON(paste0('{"i": {"$i32": [0, 3]}, ',
    '"f": {"$f64": [12, 2]}, "l": {"$lgl": [28, 3]}, ',
    '"d": {"$dict": {"levels": ["red", "blue"], "codes": {"$i32": [40, 3]}}}}'),
    simplifyVector = TRUE, simplifyDataFrame = FALSE)
  x <- from_wire(wire, con)
  expect_identical(x$i, c(7L, NA, -3L))
  expect_identical(x$f, c(0.5, NA))
  expect_identical(x$l, c(TRUE, FALSE, NA))
  expect_identical(x$d, c("blue", NA, "red"))
})

test_that("a column keeps the type it had when the tables crossed as JSON", {
  bam <- jbrowse_alignments(system.file("extdata", "volvox-sorted.bam",
    package = "ggjbrowse"), "ctgA:1,001-2,000")
  expect_type(bam$reads$start, "integer")
  expect_type(bam$reads$strand, "integer")
  expect_type(bam$mismatches$frequency, "double")
  expect_type(bam$reads$level, "character")
  expect_type(bam$reads$name, "character")
})

test_that("the main process is no fork, on every platform", {
  expect_false(forked())
})

test_that("a forked worker refuses the engine, started or not", {
  skip_on_os("windows")
  bam <- system.file("extdata", "volvox-sorted.bam", package = "ggjbrowse")
  read <- function() nrow(jbrowse_alignments(bam, "ctgA:1-5,000")$reads)
  in_fork <- function(f) parallel::mccollect(parallel::mcparallel(f()))[[1]]
  refusal <- function(f) {
    in_fork(function() tryCatch(f(), ggjbrowse_forked = function(e) "refused"))
  }
  expect_gt(read(), 0)
  expect_equal(refusal(read), "refused")
  expect_equal(refusal(jbrowse_reset), "refused")
  expect_equal(refusal(function() {
    drop_engine()
    read()
  }), "refused")
})

test_that("an engine error reads once, without JavaScript's prefix", {
  vcf <- system.file("extdata", "1000g_dcst2.vcf.gz", package = "ggjbrowse")
  e <- tryCatch(jbrowse_variants(vcf, "1:1-1000",
    display = list(rows = list(field = "allele"))), error = conditionMessage)
  expect_match(e, "^`display\\$rows\\$field` is \"allele\"")
})

test_that("the engine's warnings warn once a call", {
  bam <- system.file("extdata", "volvox-sorted.bam", package = "ggjbrowse")
  w <- character(0)
  withCallingHandlers(jbrowse_alignments(bam,
    c("ctgA:1-1,000", "ctgA:2,001-3,000"),
    display = list(sort = list(field = "base"))),
    warning = function(c) {
      w <<- c(w, conditionMessage(c))
      invokeRestart("muffleWarning")
    })
  expect_equal(w, "the sort by base names no pos, so it is dropped")
})

# Copies of one BAM under new names, each a file the engine has not read
bam_copies <- function(n) {
  dir <- tempfile()
  dir.create(dir)
  paths <- file.path(dir, sprintf("copy%03d.bam", seq_len(n)))
  file.copy(bam, paths)
  file.copy(paste0(bam, ".bai"), paste0(paths, ".bai"))
  paths
}

# The URLs the engine reads whole while `code` runs, each as often as read
whole_reads <- function(code) {
  reads <- character(0)
  real <- read_range
  local_mocked_bindings(read_range = function(url, start, end) {
    if (start == 0 && end < 0) reads <<- c(reads, url)
    real(url, start, end)
  }, .env = asNamespace("ggjbrowse"))
  force(code)
  table(sub("\\?.*$", "", basename(reads)))
}

test_that("a read through an assembly opens each file once", {
  fa <- extdata("gapdh_hg38.fa.gz")
  for (file in extdata(c("gapdh_direct_rna.bam", "gapdh_direct_rna.cram"))) {
    jbrowse_reset()
    reads <- whole_reads(jbrowse_alignments(file, "chr12:6,534,201-6,538,700",
      assembly = fa))
    expect_gt(length(reads), 1)
    expect_true(all(reads == 1))
    expect_equal(jbrowse_cache()$adapters, 2)
  }
})

test_that("the engine keeps decoded records and chunks under the limit, and the files read last open", {
  limit <- jbrowse_cache()$limit
  on.exit(jbrowse_cache(limit = limit))
  jbrowse_reset()
  jbrowse_cache(limit = 4 * 2^20)
  paths <- bam_copies(12)
  for (path in paths) {
    jbrowse_alignments(path, "ctgA:1-2,000")
    held <- jbrowse_cache()
    expect_lte(held$decoded, 4 * 2^20)
    expect_lte(held$chunks, 4 * 2^20)
  }
  expect_lt(held$adapters, length(paths))
  indexes <- function(path) whole_reads(jbrowse_alignments(path,
    "ctgA:1-2,000"))[paste0(basename(path), ".bai")]
  expect_true(is.na(indexes(paths[11])))
  expect_equal(unname(indexes(paths[1])), 1)
  expect_error(jbrowse_cache(limit = -1), "number of bytes")
})

test_that("a lower limit keeps the files the last call read open", {
  limit <- jbrowse_cache()$limit
  on.exit(jbrowse_cache(limit = limit))
  jbrowse_reset()
  jbrowse_alignments(bam, "ctgA:1-2,000")
  expect_equal(jbrowse_cache(limit = 0)$adapters, 1)
})

test_that("a limit of 0 keeps no chunks, and a higher one keeps them", {
  limit <- jbrowse_cache()$limit
  on.exit(jbrowse_cache(limit = limit))
  jbrowse_reset()
  jbrowse_cache(limit = 0)
  jbrowse_alignments(bam, "ctgA:1-2,000")
  expect_equal(jbrowse_cache()$chunks, 0)
  jbrowse_reset()
  jbrowse_cache(limit = 2^30)
  jbrowse_alignments(bam, "ctgA:1-2,000")
  expect_gt(jbrowse_cache()$chunks, 0)
})

test_that("a limit of Inf is none, and a restarted engine takes it again", {
  limit <- jbrowse_cache()$limit
  on.exit(jbrowse_cache(limit = limit))
  expect_equal(jbrowse_cache(limit = Inf)$limit, Inf)
  drop_engine()
  expect_equal(jbrowse_cache()$limit, Inf)
})

test_that("an engine that cannot empty its caches restarts, and says so", {
  jbrowse_alignments(bam, "ctgA:1-2,000")
  local_mocked_bindings(in_engine = function(...) stop("unreachable"))
  expect_warning(jbrowse_reset(),
    "could not empty its caches, so it restarts: unreachable")
  expect_null(session$ctx)
})

test_that("jbrowse_reset() empties the caches and keeps the limit", {
  limit <- jbrowse_cache()$limit
  on.exit(jbrowse_cache(limit = limit))
  jbrowse_cache(limit = 2^30)
  jbrowse_alignments(bam, "ctgA:1-5,000")
  expect_gt(jbrowse_cache()$decoded, 0)
  jbrowse_reset()
  expect_equal(jbrowse_cache(), list(limit = 2^30, decoded = 0, chunks = 0,
    parsed = 0, adapters = 0, assemblies = 0))
  expect_gt(nrow(jbrowse_alignments(bam, "ctgA:1-5,000")$reads), 0)
})

test_that("memory stays bounded over many files, and a reset frees it for reuse", {
  skip_on_cran()
  skip_if_not(file.exists("/proc/self/status"))
  rss <- function() {
    s <- readLines("/proc/self/status")
    as.numeric(sub("\\D+(\\d+).*", "\\1", grep("^VmRSS", s, value = TRUE))) /
      1024
  }
  limit <- jbrowse_cache()$limit
  on.exit(jbrowse_cache(limit = limit))
  jbrowse_cache(limit = 32 * 2^20)
  paths <- bam_copies(160)
  pass <- function() {
    for (i in seq_along(paths)) {
      jbrowse_alignments(paths[i], "ctgA:1-2,000")
      if (i == 20) warm <<- rss()
    }
    rss()
  }
  warm <- NA
  first <- pass()
  expect_lt(first - warm, 128)
  jbrowse_reset()
  expect_lt(pass() - first, 64)
})

test_that("a region with no records binds to one with records", {
  bam <- extdata("gapdh_direct_rna.bam")
  empty <- jbrowse_alignments(bam, "chr12:1-1,000")
  reads <- jbrowse_alignments(bam, "chr12:6,534,201-6,538,700")
  expect_equal(nrow(empty$reads), 0)
  both <- vctrs::vec_rbind(empty$reads, reads$reads)
  expect_equal(nrow(both), nrow(reads$reads))
  expect_type(both$id, typeof(reads$reads$id))
})

test_that("a list column of arrays keeps each row's arrays", {
  rows <- list_column(c(2, 1), list(c(1, 2), 3, 4))
  expect_equal(rows, list(list(c(1, 2), 3), list(4)))
})

test_that("a CRAM with no .crai beside it stops naming the index", {
  dir <- withr::local_tempdir()
  cram <- file.path(dir, "x.cram")
  file.copy(extdata("volvox-sorted.cram"), cram)
  expect_error(alignments_adapter(cram, NULL), "has no CRAI index beside it",
    class = "ggjbrowse_missing_file")
  file.copy(extdata("volvox-sorted.cram.crai"), file.path(dir, "x.crai"))
  expect_match(alignments_adapter(cram, NULL)$craiLocation$uri, "/x\\.crai\\?")
})

test_that("a refusal raises from the engine's measures, not its wording", {
  locus <- data.frame(refName = "ctgA", start = c(999, 29999),
    end = c(6000, 40000))
  e <- expect_error(engine_error("worded otherwise", refusal = list(
    code = "pileupRows", regions = locus[1, ], limit = 5)), "worded otherwise",
    class = "ggjbrowse_too_large")
  expect_equal(e$limit, "pileup_rows")
  expect_error(engine_error("worded otherwise", refusal = list(
    code = "byteLimit", regions = locus, amount = 12345,
    limit = 1000, what = "alignments")), paste("^ctgA:1,000-6,000,",
    "ctgA:30,000-40,000 need 12,345 bytes of alignments in total, past",
    "`byte_limit` \\(1,000 bytes\\)"), class = "ggjbrowse_too_large")
})

# Serves the package's data as https://host/<file>, but for what `fails()` names
local_host <- function(fails, env = parent.frame()) {
  range <- NULL
  local_mocked_bindings(
    handle_setheaders = function(handle, ...) range <<- list(...)$Range,
    curl_fetch_memory = function(url, handle) {
      asked <- range
      range <<- NULL
      reply <- function(status, content, headers = "") list(
        status_code = status, content = content, headers = charToRaw(paste0(
          "HTTP/1.1 ", status, "\r\n", headers, "\r\n")))
      if (fails(url)) return(reply(503L, charToRaw("busy")))
      path <- extdata(basename(url))
      bytes <- readBin(path, "raw", file.size(path))
      if (is.null(asked)) return(reply(200L, bytes))
      at <- as.numeric(strsplit(sub("bytes=", "", asked), "-")[[1]])
      last <- min(at[2], length(bytes) - 1, na.rm = TRUE)
      reply(206L, bytes[(at[1] + 1):(last + 1)], sprintf(
        "Content-Range: bytes %.0f-%.0f/%d\r\n", at[1], last, length(bytes)))
    }, .package = "curl", .env = env)
}

test_that("a failed read of a range does not state the error page's length as the file's size", {
  local_host(function(url) TRUE)
  read <- read_range("https://host/gapdh_hg38.fa.gz", 24249, 89784)
  expect_equal(read$status, 503L)
  expect_gt(read$size, 89784)
})

test_that("a reference the server fails stops the read, and reads once it recovers", {
  down <- TRUE
  local_host(function(url) down && grepl("\\.fa\\.gz$", url))
  withr::defer(jbrowse_reset())
  fasta <- "https://host/gapdh_hg38.fa.gz"
  locus <- "chr12:6,534,501-6,534,520"
  cram <- function() jbrowse_alignments(extdata("gapdh_direct_rna.cram"),
    "chr12:6,534,201-6,538,700", assembly = fasta)
  expect_error(jbrowse_sequence(fasta, locus), "HTTP 503")
  expect_error(cram(), "HTTP 503")
  down <- FALSE
  expect_equal(jbrowse_sequence(fasta, locus),
    jbrowse_sequence(extdata("gapdh_hg38.fa.gz"), locus))
  expect_equal(nrow(cram()$mismatches),
    nrow(jbrowse_alignments(extdata("gapdh_direct_rna.cram"),
      "chr12:6,534,201-6,538,700",
      assembly = extdata("gapdh_hg38.fa.gz"))$mismatches))
})
