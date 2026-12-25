# The engine is @jbrowse/tables' bare-host bundle, run in one V8 context per
# session. Every byte it reads comes through read_range(), which JavaScript
# calls synchronously; the body crosses as a raw vector, a Uint8Array there.

read_range <- function(url, start, end) {
  if (startsWith(url, "file://")) {
    path <- utils::URLdecode(sub("\\?.*$", "", sub("^file://", "", url)))
    path <- sub("^/([A-Za-z]:)", "\\1", path)
    if (!file.exists(path)) stop("cannot read ", path, ": no such file")
    size <- file.size(path)
    last <- if (end < 0) size - 1 else min(end, size - 1)
    con <- file(path, "rb")
    on.exit(close(con))
    seek(con, start)
    bytes <- readBin(con, "raw", max(0, last - start + 1))
    return(list(status = if (end < 0 && start == 0) 200L else 206L,
      size = size, bytes = bytes))
  }
  h <- curl::new_handle()
  if (end >= 0 || start > 0) {
    curl::handle_setheaders(h, Range = sprintf("bytes=%.0f-%s", start,
      if (end < 0) "" else sprintf("%.0f", end)))
  }
  r <- curl::curl_fetch_memory(url, handle = h)
  range <- curl::parse_headers_list(r$headers)[["content-range"]]
  # The body of a failed read is an error page, whose length says nothing of the
  # file's size, and the engine reads a range starting past `size` as the
  # file's end, so a failure with no range is given a size no read is past
  size <- if (!is.null(range)) as.numeric(sub(".*/", "", range))
    else if (r$status_code >= 400) 2^53
    else length(r$content)
  list(status = r$status_code, size = size, bytes = r$content)
}

# A forked worker is refused a started engine too: V8's garbage collector waits
# for its background threads, which a fork does not copy, so the worker hangs at
# the first collection that needs them
engine <- function() {
  if (engine_forked(session$pid)) {
    rlang::abort(paste("the engine cannot run in a forked worker",
      "(parallel::mclapply(), future's multicore, BiocParallel's",
      "MulticoreParam), where V8 hangs: read in a socket cluster, such",
      "as parallel::makeCluster() or future's multisession, whose",
      "workers load ggjbrowse afresh"), class = "ggjbrowse_forked",
      call = NULL)
  }
  if (is.null(session$ctx)) session$ctx <- start_engine()
  session$ctx
}

drop_engine <- function() {
  session$ctx <- NULL
  invisible()
}

start_engine <- function() {
  ctx <- V8::v8()
  ctx$eval(paste(
    "var ggjbrowseRange = null;",
    "var jbrowseHost = { readRange: function(url, start, end) {",
    "var read = console.r.call('ggjbrowse:::read_range_deferring',",
    "{ url: url, start: start, end: end });",
    "var bytes = ggjbrowseRange;",
    "ggjbrowseRange = null;",
    "return { status: read.status, size: read.size, bytes: bytes } } };",
    "var ggjbrowseQueued = { warnings: [], errors: [] };",
    "function ggjbrowseQueue(kind) { return function() {",
    "ggjbrowseQueued[kind].push(Array.prototype.join.call(arguments, ' '))",
    "} }",
    "console.warn = ggjbrowseQueue('warnings');",
    "console.error = ggjbrowseQueue('errors')"))
  ctx$source(system.file("js", "jbrowse-tables.js", package = "ggjbrowse"))
  if (!is.null(session$limit)) {
    ctx$call("jbrowse.cache", limit_json(session$limit), await = TRUE)
  }
  ctx
}

#' Empty the engine's caches
#'
#' The engine caches what it reads, keyed by each file's URL. A local file's
#' URL carries its modification time and size, so an overwritten file is read
#' again; a remote file changed on its server is not, until this is called.
#' The engine keeps its limit, which [jbrowse_cache()] sets. An engine that
#' fails to empty its caches restarts, with a warning.
#' @return `NULL`, invisibly.
#' @export
jbrowse_reset <- function() {
  if (!is.null(session$ctx)) {
    # Outside the tryCatch, so a forked worker's refusal is raised
    engine()
    tryCatch(in_engine(function(ctx) ctx$call("jbrowse.clearCache",
      await = TRUE)), error = function(e) {
        drop_engine()
        warning("the engine could not empty its caches, so it restarts: ",
          conditionMessage(e), call. = FALSE)
      })
  }
  invisible()
}

#' The engine's cache limit
#'
#' Sets or reports `limit`, which bounds each of the three caches the engine
#' keeps between calls.
#'
#' Between calls the engine keeps three caches, each bounded by `limit` bytes,
#' 256 MiB unless set:
#'
#' - The records it decoded.
#' - The file bytes it read in ranges.
#' - The files the last call read stay open. Then each other open file, most
#'   recently read first, stays if its weight still fits under `limit` beside
#'   those kept.
#'
#' A file weighs at least 1 MiB, or an estimate of what the engine parsed from
#' the files it read whole, which is four times an index's uncompressed size
#' and ten times any other file's, such as a plain or gzipped VCF, which the
#' engine parses whole.
#'
#' A call whose reads exceed `limit` can read a chunk again inside itself, and
#' `Inf` leaves the chunk cache unbounded.
#'
#' A call's own reads and tables come on top, which a wide region of a deep
#' file takes to gigabytes, as do R's copies of the tables. So does the memory
#' of the engine's decompressor, about 20 MiB. R's process keeps the memory the
#' engine frees for its next reads.
#'
#' The engine's V8 stops at a heap of about 1.4 GB, which files parsed whole
#' reach first, since a 24 MB plain VCF parses to about 220 MiB. A bgzipped
#' VCF's records are refused on an estimate of what they fill. A plain VCF is parsed first,
#' and one that reaches it ends R: bgzip and index a large one.
#' @param limit The bound in bytes, `Inf` for none. A smaller one evicts at
#'   once. `NULL` leaves it as it is.
#' @return A list: `limit`; `decoded`, the bytes of decoded records held;
#'   `chunks`, the file bytes the chunk cache holds; `parsed`, the
#'   estimated weight of the open files; `adapters`, the files and sequences
#'   held open; `assemblies`, the assemblies resolved.
#' @examples
#' jbrowse_cache()
#' jbrowse_cache(limit = 512 * 2^20)
#' @export
jbrowse_cache <- function(limit = NULL) {
  json <- in_engine(function(ctx) ctx$call("jbrowse.cache",
    if (is.null(limit)) "{}" else limit_json(limit), await = TRUE))
  if (!is.null(limit)) session$limit <- limit
  held <- jsonlite::fromJSON(json)
  held$limit <- held$limit %||% Inf
  lapply(held, as.numeric)
}

# JSON has no Inf, so the engine reads a null limit as none
limit_json <- function(limit) {
  as_engine_json(list(limit = if (identical(limit, Inf)) NA else limit))
}

# V8 raises console.warn as an R warning and console.error as an R error from
# inside its own frames, and a handler that unwinds through them (tryCatch,
# options(warn = 2)) leaves the context broken, so the next call aborts R.
# The engine's warnings and errors, and read_range()'s warnings, wait in a
# queue that in_engine() raises once its call has returned: an error stops
# the call, as it did when V8 raised it.
#
# The session holds the engine's V8 context, `ctx`, the cache `limit` a
# restarted engine takes again, the `pid` it may run in, that queue's R
# side, `warnings`, and the engine's palette, `base_colors`.
session <- new.env()
session$warnings <- character(0)

# The process that loaded ggjbrowse, the only one the engine runs in
.onLoad <- function(libname, pkgname) {
  session$pid <- Sys.getpid()
}

read_range_deferring <- function(url, start, end) {
  read <- withCallingHandlers(read_range(url, start, end),
    warning = function(w) {
      session$warnings <- c(session$warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  session$ctx$assign("ggjbrowseRange", read$bytes)
  read[c("status", "size")]
}

# Runs use(<the engine's context>) and raises what the engine queued meanwhile,
# a rejected call's own error before any it queued, with the refusal the engine
# left beside it. V8 raises a rejected call's error with JavaScript's own
# "Error: " prefix, which R would print after its own. `display` is the config
# the call passed, which an error about it names.
in_engine <- function(use, display = NULL) {
  ctx <- engine()
  result <- tryCatch(use(ctx), "C++Error" = function(e) e,
    finally = queued <- drain_queue(ctx))
  if (inherits(result, "C++Error")) {
    engine_error(sub("^Error: ", "", conditionMessage(result)), display,
      ctx$get("jbrowseRefusal"))
  }
  if (length(queued)) engine_error(paste(queued, collapse = "\n"), display)
  result
}

# Raises the warnings the engine and read_range() queued, and returns the
# errors the engine queued, emptying both queues
drain_queue <- function(ctx) {
  queued <- ctx$get("ggjbrowseQueued")
  ctx$eval("ggjbrowseQueued = { warnings: [], errors: [] }")
  warnings <- unique(c(session$warnings, unlist(queued$warnings)))
  session$warnings <- character(0)
  for (w in warnings) warning(w, call. = FALSE)
  unique(as.character(unlist(queued$errors)))
}

# The engine's error as R raises it: a read refused past a limit, which the
# engine describes in `refusal` (its `TablesRefusal`), as `ggjbrowse_too_large`,
# naming R's argument and the loci as the location box writes them, and a
# display slot the config schema rejects as `ggjbrowse_bad_display`, naming the
# slot
engine_error <- function(message, display = NULL, refusal = NULL) {
  if (!is.null(refusal)) too_large(message, refusal)
  union <- regmatches(message, regexec("No matching type for union (\\S+)",
    message))[[1]]
  if (length(union)) {
    path <- union_path(display, tolower(union[2]))
    value <- if (length(path)) unlist(display[[path]])
    rlang::abort(if (length(path)) {
      sprintf(paste("`display$%s` is %s, which the display's config schema",
        "does not accept (no type of its union %s matches)"),
        paste(path, collapse = "$"),
        paste(if (is.character(value)) encodeString(value, quote = "\"")
          else format(value), collapse = ", "), union[2])
    } else {
      sprintf(paste("the display config holds a value its schema does not",
        "accept (no type of its union %s matches)"), union[2])
    }, class = "ggjbrowse_bad_display", call = NULL)
  }
  rlang::abort(message, call = NULL)
}

# A refusal past `byteLimit` or `spanLimit` in R's words, naming R's argument;
# any other in the engine's
too_large <- function(message, refusal) {
  big <- function(x) formatC(as.numeric(x), format = "f", digits = 0,
    big.mark = ",")
  argument <- c(byteLimit = "byte_limit", spanLimit = "span_limit",
    rowLimit = "rows", heapLimit = "heap", pileupRows = "pileup_rows")[[
      refusal$code]]
  if (refusal$code %in% c("byteLimit", "spanLimit")) {
    at <- refusal$regions
    several <- nrow(at) > 1
    span <- refusal$code == "spanLimit"
    unit <- if (span) "bp" else "bytes"
    message <- sprintf(paste("%s %s %s %s of %s%s, past `%s` (%s %s): read a",
      "smaller region or raise `%s`"),
      paste(sprintf("%s:%s-%s", at$refName, big(at$start + 1), big(at$end)),
        collapse = ", "),
      if (span) if (several) "span" else "spans" else if (several) "need"
        else "needs",
      big(refusal$amount), unit, refusal$what, if (several) " in total" else "",
      argument, big(refusal$limit), unit, argument)
  }
  rlang::abort(message, class = "ggjbrowse_too_large", limit = argument,
    call = NULL)
}

# The deepest path through a display config whose every name the refused
# union's type name holds, as `rows`, `field` in VariantRowsField
union_path <- function(x, type) {
  best <- character()
  for (name in names(x)) {
    if (nzchar(name) && grepl(tolower(name), type, fixed = TRUE)) {
      path <- c(name, if (is.list(x[[name]])) union_path(x[[name]], type))
      if (length(path) > length(best)) best <- path
    }
  }
  best
}

as_engine_json <- function(args) {
  objects <- function(x) {
    if (!is.list(x) || inherits(x, "AsIs")) return(x)
    if (!length(x)) return(structure(list(), names = character()))
    x[] <- lapply(x, objects)
    x
  }
  as.character(jsonlite::toJSON(objects(args), auto_unbox = TRUE,
    digits = I(17), json_verbatim = TRUE))
}

# The config slots that are arrays, at any depth: those the config schema
# types as arrays that take strings or numbers, and a field predicate's `oneOf`,
# `noneOf` and `range`, which it leaves untyped since they are frozen. None
# holds booleans, so a logical in one is another slot of the same name
ARRAY_SLOTS <- union(SCHEMA_ARRAY_SLOTS, c("oneOf", "noneOf", "range"))

# A config with each unnamed vector but a logical in an ARRAY_SLOTS slot a JSON
# array however many values it holds, where jsonlite would write one as a
# scalar, each named list in a SCHEMA_OBJECT_ARRAY_SLOTS slot a list of one,
# so a lone `filter = list(field = "type", oneOf = "gene")` is the one entry
# of the list the slot takes, and each named vector a JSON object, where
# jsonlite would drop its names, so `rows$colors = c(HG002 = "red")` is a map
json_arrays <- function(x) {
  if (inherits(x, "AsIs")) return(x)
  if (is.atomic(x) && !is.null(names(x))) return(as.list(x))
  if (!is.list(x)) return(x)
  x[] <- lapply(x, json_arrays)
  for (slot in intersect(names(x), ARRAY_SLOTS)) {
    value <- x[[slot]]
    if (is.atomic(value) && !is.logical(value) && length(value) &&
      is.null(names(value))) {
      x[[slot]] <- I(value)
    }
  }
  for (slot in intersect(names(x), SCHEMA_OBJECT_ARRAY_SLOTS)) {
    value <- x[[slot]]
    if (is.list(value) && !inherits(value, "AsIs") && length(value) &&
      !is.null(names(value))) {
      x[[slot]] <- list(value)
    }
  }
  x
}

# A display config as the engine reads it; NULL for an empty one
display_config <- function(display) {
  if (!length(display)) return(NULL)
  json_arrays(display)
}

call_engine <- function(table, args) {
  wire <- in_engine(function(ctx) {
    json <- ctx$call(sprintf("jbrowse.%s", table), as_engine_json(args),
      await = TRUE)
    bytes <- ctx$get("jbrowseBytes")
    ctx$eval("jbrowseBytes = null")
    list(json = json, bytes = bytes)
  }, args$display %||% args$view)
  bytes <- rawConnection(wire$bytes)
  on.exit(close(bytes))
  x <- from_wire(jsonlite::fromJSON(wire$json, simplifyVector = TRUE,
    simplifyDataFrame = FALSE), bytes)
  for (w in unique(unlist(if (is.list(x)) x$warnings))) {
    warning(w, call. = FALSE)
  }
  x
}

# The engine's tables as R values. The engine writes the numbers of a column
# as bytes, which `bytes`, a connection, holds: `$i32`, `$f64` and `$lgl`
# name where in it a column's values start and how many there are, and NA
# crosses as R's own NA. Repeated text comes as `$dict`, each row's code in
# its `levels`, and a nested column as `$list`, its rows' `lengths` (-1 for a
# missing row) and their `values` end to end, which reads as a list column, a
# missing row NA.
from_wire <- function(x, bytes) {
  if (!is.list(x)) return(x)
  kind <- names(x)
  if (length(kind) == 1 && startsWith(kind, "$")) {
    spec <- x[[1]]
    return(switch(kind,
      "$i32" = read_column(bytes, spec, "integer", 4L),
      "$f64" = read_column(bytes, spec, "double", 8L),
      "$lgl" = as.logical(read_column(bytes, spec, "integer", 4L)),
      "$dict" = dict_column(spec$levels, from_wire(spec$codes, bytes)),
      "$list" = list_column(from_wire(spec$lengths, bytes),
        from_wire(spec$values, bytes)),
      stop("the engine sent a column as ", kind, ", which this ggjbrowse ",
        "cannot read", call. = FALSE)))
  }
  x[] <- lapply(x, from_wire, bytes)
  x
}

read_column <- function(bytes, at, what, size) {
  seek(bytes, at[[1]])
  readBin(bytes, what, n = at[[2]], size = size, endian = "little")
}

dict_column <- function(levels, codes) {
  codes[codes < 0L] <- NA_integer_
  as.character(unlist(levels))[codes + 1L]
}

list_column <- function(lengths, values) {
  lengths <- as.integer(unlist(lengths))
  if (is.list(values) && all(lengths(values) == 1L)) {
    values <- unlist(values) %||% logical(0)
  }
  rows <- split(values, factor(rep(seq_along(lengths), pmax(lengths, 0L)),
    levels = seq_along(lengths)))
  names(rows) <- NULL
  rows[lengths < 0] <- list(values[NA_integer_])
  rows
}

# A file's location for the engine: a URL as given, and a local path as a
# file:// URL, each segment percent-encoded so a %, ? or # in a name stays in
# the name, with the file's modification time and size as a query, which
# read_range() drops, so a file overwritten in place is a new cache key.
# A local path with no file there is refused with `missing`, the message.
location <- function(path, missing = sprintf("there is no file %s", path)) {
  uri <- if (is_url(path)) path else if (!file.exists(path)) {
    rlang::abort(missing, class = "ggjbrowse_missing_file", path = path,
      call = NULL)
  } else {
    full <- normalizePath(path, winslash = "/", mustWork = TRUE)
    info <- file.info(full)
    encoded <- paste(vapply(strsplit(full, "/", fixed = TRUE)[[1]],
      utils::URLencode, "", reserved = TRUE, repeated = TRUE), collapse = "/")
    sprintf("file://%s%s?v=%s-%.0f", if (startsWith(encoded, "/")) "" else "/",
      encoded, format(as.numeric(info$mtime), digits = 17), info$size)
  }
  list(uri = uri, locationType = "UriLocation")
}

# The adapter config of the first of `formats` whose `pattern` matches
# `file`'s name, any URL query aside: its `type`, the file's location in its
# `slot`, and where it names an `index` type, the index (`index`, else the
# first of index_beside() there), CSI where its name says so
guess_adapter <- function(file, index, formats, expected = NULL) {
  name <- tolower(bare_name(file))
  for (format in formats) {
    if (!grepl(format$pattern, name)) next
    adapter <- list(type = format$type)
    adapter[[format$slot]] <- location(file)
    if (!is.null(format$index)) {
      at <- index_location(file, index, format$index)
      adapter$index <- list(location = at,
        indexType = if (grepl("\\.csi$", tolower(bare_name(at$uri)))) "CSI"
          else format$index)
    }
    return(adapter)
  }
  stop("cannot tell the format of ", file, ": expected ", expected,
    call. = FALSE)
}

# The location of `file`'s index of `type` (BAI, CRAI or TBI): `index`, else
# the first of index_beside() there, refused where it is not there
index_location <- function(file, index, type) {
  tried <- index_beside(file, tolower(type))
  names <- basename(tried)
  location(index %||% tried[1], if (is.null(index)) {
    sprintf(paste("%s has no %s index beside it, as %s: pass its index as",
      "`index =`, or create it with `%s`"), file, type,
      if (length(names) > 1) paste(paste(utils::head(names, -1),
        collapse = ", "), "or", utils::tail(names, 1)) else names,
      if (type == "TBI") "tabix" else "samtools index")
  } else sprintf("the index %s, passed as `index =`, is not there", index))
}

# The names `file`'s index of `type` goes by beside it: its name and the
# type's extension, and for a local file also its name with its extension
# swapped for the type's, as Picard names a BAM's, and, but for a CRAM, its
# .csi; any there first
index_beside <- function(file, type) {
  named <- beside(file, paste0(".", type))
  if (is_url(file)) named else {
    near <- setdiff(c(named, sub("\\.[^./\\\\]*$", paste0(".", type), file),
      if (type != "crai") beside(file, ".csi")), file)
    c(near[file.exists(near)], near[!file.exists(near)])
  }
}

# The adapter config the engine reads `file` through: a track's own adapter
# config as given, each of its locations a path or URL made readable and its
# arrays written as json_arrays() writes a display's, or else the one `guess`
# makes of a path or URL
adapter_of <- function(file, guess) {
  if (is.list(file) && !is.data.frame(file)) {
    return(json_arrays(readable(file)))
  }
  if (!is.character(file)) {
    stop("`file` is a path, a URL or an adapter config, not a ",
      class(file)[1], call. = FALSE)
  }
  if (identical(file, "")) {
    rlang::abort(paste("`file` is \"\", the path system.file() gives for a",
      "file that is not there"), class = "ggjbrowse_missing_file", path = file,
      call = NULL)
  }
  guess()
}

# `file`, or where it is a VCF held in R, VariantAnnotation's or vcfR's, the
# adapter of the temporary file its own package writes it to
written_vcf <- function(x) {
  if (!inherits(x, c("VCF", "vcfR"))) return(x)
  path <- tempfile(fileext = ".vcf")
  if (inherits(x, "vcfR")) vcfR::write.vcf(x, path)
  else VariantAnnotation::writeVcf(x, path)
  list(type = "VcfAdapter", vcfLocation = location(path))
}

# A config with each location in it, a `uri` or `localPath`, a path or URL
# the engine reads, and an adapter's own `uri` and a MultiWiggleAdapter's
# `bigWigs` the shorthand it expands
readable <- function(x) {
  if (!is.list(x)) return(x)
  path <- x[["uri"]] %||% x[["localPath"]]
  single <- is.character(path) && length(path) == 1
  if (single && is.null(x[["type"]])) return(location(path))
  x <- lapply(x, readable)
  if (single && !is.null(x[["uri"]])) x$uri <- shorthand_uri(path)
  if (is.character(x[["bigWigs"]])) {
    x$bigWigs <- lapply(x[["bigWigs"]], shorthand_uri)
  }
  x
}

# An adapter's own `uri`, the shorthand the engine expands into its file and
# index locations as JBrowse's config does: a local path as a file URI with no
# version query, since the engine names the index by appending to it
shorthand_uri <- function(path) {
  if (is_url(path)) path
  else sub("\\?v=.*$", "", location(path)$uri)
}

# A table's columns as a data frame, a nested column kept a list column. An
# empty column says nothing of its type, so it reads as vctrs' unspecified
# vector, which binds to a column of any type from another region's table.
# A table the engine always returns, refused when it is missing: a key the
# bundled engine renamed would otherwise read as an empty table
table_of <- function(t, name) {
  if (is.null(t[[name]])) {
    stop("the engine returned no `", name, "` table; ggjbrowse's R code and ",
      "its bundled engine disagree", call. = FALSE)
  }
  as_frame(t[[name]])
}

as_frame <- function(columns) {
  columns <- lapply(columns, function(x)
    if (is.null(x) || (is.list(x) && !length(x))) vctrs::unspecified(0)
    else x)
  n <- unique(lengths(columns))
  if (length(n) > 1) stop("the engine's columns differ in length", call. = FALSE)
  structure(columns, names = names(columns) %||% character(0),
    row.names = .set_row_names(if (length(n)) n else 0L), class = "data.frame")
}

`%||%` <- function(a, b) if (is.null(a)) b else a
