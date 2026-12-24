#!/usr/bin/env Rscript
# Builds docs/tutorials/<name>.md from tutorials/<name>.Rmd.
#
# A source is R Markdown holding its own text. One whose frontmatter names a
# `jbrowse_tutorial` covers the same data as that JBrowse website tutorial, and
# tutorials/JBROWSE_COMPONENTS is the jbrowse-components commit the two were
# last compared at. CONTRIBUTING.md says how to carry a change over.
#
#   Rscript scripts/tutorials.R [name ...]   write the track settings and knit
#   Rscript scripts/tutorials.R --check      knit to a temporary directory and
#                                            fail if the markdown differs
#   Rscript scripts/tutorials.R --changes    print what changed on each website
#                                            page since the pin
#   Rscript scripts/tutorials.R --lint       fail on a track setting the website
#                                            no longer has or a footnote left
#                                            undefined, and warn about a page
#                                            that changed since the pin
#
# TUTORIALS_REF=HEAD reads the website pages at the checkout's own commit in
# place of the pin, as scripts/check-against-jbrowse.sh does.
#
# The website pages come from the checkout $JBROWSE_COMPONENTS names (default
# ~/src/jbrowse-components, as scripts/gallery.R has it), or from GitHub when
# that checkout lacks the pin. --changes needs the checkout.
#
# A `<!-- jbrowse ... -->` comment writes an R chunk, each variable taking a
# value out of the track config whose trackId starts its path, or the
# assembly config whose name does, so the R code draws with the settings the
# website's track loads. A number in the path steps into an array, from 1
# (`multi.adapter.subadapters.2.uri`):
#
#   <!-- jbrowse
#   chunk: track                   # the chunk's label
#   assign:
#     gff: dtu_muscle_vs_liver.uri
#     display: dtu_muscle_vs_liver.displayDefaults
#     hg19: hg19                   # the whole assembly config
#   -->

REPO <- "GMOD/jbrowse-components"
SRC_DIR <- "tutorials"
OUT_DIR <- file.path("docs", "tutorials")

# The jbrowse-components commit the sources were last compared at
pinned <- function() {
  trimws(readLines(file.path(SRC_DIR, "JBROWSE_COMPONENTS"), 1))
}

# The commit the website pages are read at: the pin, or the checkout's own
# $TUTORIALS_REF, which jbrowse-components' canary sets to HEAD
website_ref <- function() {
  ref <- Sys.getenv("TUTORIALS_REF")
  if (!nzchar(ref)) return(pinned())
  system2("git", c("-C", checkout(), "rev-parse", ref), stdout = TRUE)
}

checkout <- function() {
  Sys.getenv("JBROWSE_COMPONENTS", path.expand("~/src/jbrowse-components"))
}

page_path <- function(tutorial) {
  sprintf("website/docs/tutorials/%s.md", tutorial)
}

tutorial_lines <- function(tutorial, sha = website_ref()) {
  path <- page_path(tutorial)
  text <- suppressWarnings(tryCatch(
    system2("git", c("-C", checkout(), "show", paste0(sha, ":", path)),
      stdout = TRUE, stderr = FALSE),
    error = function(e) NULL))
  if (is.null(text) || !is.null(attr(text, "status"))) {
    url <- sprintf("https://raw.githubusercontent.com/%s/%s/%s", REPO, sha, path)
    text <- suppressWarnings(tryCatch(
      readLines(url, warn = FALSE, encoding = "UTF-8"),
      error = function(e) NULL))
  }
  if (is.null(text)) {
    stop("no website tutorial named ", tutorial, " at ", sha, call. = FALSE)
  }
  text
}

split_frontmatter <- function(lines) {
  if (length(lines) && lines[1] == "---") {
    end <- which(lines == "---")[2]
    list(meta = yaml::yaml.load(paste(lines[2:(end - 1)], collapse = "\n")),
      body = lines[-seq_len(end)])
  } else {
    list(meta = list(), body = lines)
  }
}

# The website tutorial's JSON fences that configure a track or an assembly,
# a list of them per trackId or assembly name, since a page may show one
# config more than once
track_configs <- function(tutorial) {
  lines <- tutorial_lines(tutorial)
  configs <- list()
  for (open in grep("^```json", lines)) {
    close <- open + match("```", trimws(lines[-seq_len(open)]))
    config <- tryCatch(jsonlite::fromJSON(paste(lines[(open + 1):(close - 1)],
      collapse = "\n"), simplifyDataFrame = FALSE, simplifyMatrix = FALSE),
      error = function(e) NULL)
    id <- if (is.list(config)) config$trackId %||% if (!is.null(config$uri) ||
      !is.null(config$sequence)) config$name
    if (!is.character(id)) next
    configs[[id]] <- c(configs[[id]], list(config))
  }
  configs
}

# The value at `path` in a track config: a name steps into an object, a number
# into an array, counting from 1 as R does
config_value <- function(config, path) {
  for (step in path) {
    if (is.null(config)) return(NULL)
    config <- if (grepl("^[0-9]+$", step)) {
      i <- as.integer(step)
      if (i <= length(config)) config[[i]]
    } else config[[step]]
  }
  config
}

# An R expression that evaluates to `x`, indented to sit `indent` spaces in
# and wrapped one entry a line when it overruns the line
r_literal <- function(x, indent = 0) {
  key <- function(k) if (make.names(k) == k) k else sprintf("`%s`", k)
  scalar <- function(v) {
    if (is.character(v)) encodeString(v, quote = "\"")
    else if (is.logical(v)) as.character(v)
    else format(v, digits = 15)
  }
  if (is.null(x)) return("NULL")
  if (is.atomic(x) && is.null(names(x))) {
    items <- vapply(x, scalar, "")
    if (length(items) == 1) return(items)
  } else {
    if (is.atomic(x)) x <- as.list(x)
    items <- vapply(seq_along(x), function(i) {
      value <- r_literal(x[[i]], indent + 2)
      if (is.null(names(x)) || !nzchar(names(x)[i])) value
      else paste(key(names(x)[i]), "=", value)
    }, "")
  }
  open <- if (is.list(x)) "list(" else "c("
  flat <- paste0(open, paste(items, collapse = ", "), ")")
  if (indent + nchar(flat) <= 78 && !any(grepl("\n", items))) return(flat)
  pad <- strrep(" ", indent + 2)
  paste0(open, "\n", pad, paste(items, collapse = paste0(",\n", pad)), "\n",
    strrep(" ", indent), ")")
}

# A chunk assigning R variables from the website's track configs, each value
# named by its trackId and a path into the config: `gff: dtu.uri`
assign_chunk <- function(spec, tutorial) {
  configs <- track_configs(tutorial)
  lines <- vapply(names(spec[["assign"]]), function(name) {
    path <- strsplit(spec[["assign"]][[name]], ".", fixed = TRUE)[[1]]
    fences <- configs[[path[1]]]
    if (is.null(fences)) {
      stop(sprintf(
        "no track config with trackId %s, or assembly so named, in the website tutorial",
        path[1]), call. = FALSE)
    }
    values <- Filter(Negate(is.null), lapply(fences, config_value, path[-1]))
    if (!length(values)) {
      stop(sprintf("track %s has no %s", path[1], spec[["assign"]][[name]]),
        call. = FALSE)
    }
    if (length(unique(values)) > 1) {
      stop(sprintf("the website's configs of track %s disagree on %s",
        path[1], spec[["assign"]][[name]]), call. = FALSE)
    }
    paste(name, "<-", r_literal(values[[1]], 0))
  }, "")
  header <- paste0("```{r", if (!is.null(spec[["chunk"]]))
    paste0(" ", spec[["chunk"]]), "}")
  paste(c(header, lines, "```"), collapse = "\n")
}

expand <- function(name) {
  source_file <- file.path(SRC_DIR, paste0(name, ".Rmd"))
  doc <- split_frontmatter(readLines(source_file, encoding = "UTF-8"))
  tutorial <- doc$meta$jbrowse_tutorial
  lines <- doc$body
  out <- character()
  i <- 1
  while (i <= length(lines)) {
    if (grepl("^<!-- jbrowse\\b", lines[i])) {
      j <- i
      while (!grepl("-->\\s*$", lines[j])) j <- j + 1
      yaml_text <- sub("^<!-- jbrowse", "", paste(lines[i:j], collapse = "\n"))
      spec <- yaml::yaml.load(sub("-->\\s*$", "", yaml_text))
      out <- c(out, assign_chunk(spec, tutorial))
      i <- j + 1
    } else {
      out <- c(out, lines[i])
      i <- i + 1
    }
  }
  body <- paste(out, collapse = "\n")
  undefined <- undefined_footnotes(gsub("```[^`]*```", "", body))
  if (length(undefined)) {
    stop("footnotes with no definition: ", paste(undefined, collapse = ", "),
      call. = FALSE)
  }
  header <- c(
    if (is.null(tutorial)) {
      sprintf("<!-- Generated by scripts/tutorials.R from %s. Edit that, not this file. -->",
        source_file)
    } else {
      sprintf("<!-- Generated by scripts/tutorials.R from %s, last compared with %s's %s at %s. Edit the .Rmd, not this file. -->",
        source_file, REPO, page_path(tutorial), substr(pinned(), 1, 10))
    },
    "",
    paste("#", doc$meta$title))
  paste(c(header, "", sub("^\\s+", "", body)), collapse = "\n")
}

# A footnote reference the expanded page never defines, which pandoc prints as
# literal text. Inline code is not prose: an R regex like `[^;]` is no footnote.
undefined_footnotes <- function(prose) {
  text <- gsub("`[^`\n]*`", "", prose)
  refs <- unique(regmatches(text, gregexpr("\\[\\^[^]\\s]+\\]", text,
    perl = TRUE))[[1]])
  defined <- sub(":$", "", regmatches(text, gregexpr("(?m)^\\[\\^[^]\\s]+\\]:",
    text, perl = TRUE))[[1]])
  setdiff(refs, defined)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

knit <- function(name, rmd, out_dir) {
  dir.create(file.path(out_dir, "figures"), recursive = TRUE,
    showWarnings = FALSE)
  set <- options()
  on.exit({
    added <- setdiff(names(options()), names(set))
    options(c(set, stats::setNames(vector("list", length(added)), added)))
  })
  input <- file.path(tempdir(), paste0(name, ".Rmd"))
  writeLines(rmd, input, useBytes = TRUE)
  output <- normalizePath(file.path(out_dir, paste0(name, ".md")),
    mustWork = FALSE)
  knitr::opts_knit$set(base.dir = normalizePath(out_dir))
  knitr::opts_chunk$set(collapse = TRUE, comment = "#>",
    fig.path = sprintf("figures/%s-", name), dev = "png", dpi = 110,
    fig.width = 10, fig.height = 5, message = FALSE, error = FALSE)
  env <- new.env(parent = globalenv())
  knitr::knit(input, output, envir = env, quiet = TRUE, encoding = "UTF-8")
  output
}

names_of <- function(args) {
  args <- args[!startsWith(args, "--")]
  if (length(args)) return(args)
  sub("\\.Rmd$", "", list.files(SRC_DIR, "\\.Rmd$"))
}

website_tutorial <- function(name) {
  split_frontmatter(readLines(file.path(SRC_DIR, paste0(name, ".Rmd")),
    encoding = "UTF-8"))$meta$jbrowse_tutorial
}

# What to read before editing the sources to match: each website page's commits
# and diff since the pin
changes <- function(tutorials) {
  git <- function(...) system2("git", c("-C", checkout(), ...), stdout = TRUE)
  range <- paste0(pinned(), "..origin/main")
  for (name in tutorials) {
    page <- website_tutorial(name)
    if (is.null(page)) next
    diff <- git("diff", range, "--", page_path(page))
    if (length(diff)) {
      cat(sprintf("==== %s/%s.Rmd\n", SRC_DIR, name),
        git("log", "--oneline", "--no-merges", range, "--", page_path(page)),
        diff, "", sep = "\n")
    }
  }
}

# Every problem in every tutorial at once, and a warning for each website page
# that changed since the pin, which GitHub shows on the run's summary
lint <- function(tutorials) {
  failed <- character()
  for (name in tutorials) {
    problem <- tryCatch({
      expand(name)
      NULL
    }, error = function(e) conditionMessage(e))
    if (!is.null(problem)) failed <- c(failed, paste0(name, ": ", problem))
    page <- website_tutorial(name)
    if (!is.null(page) && website_ref() != pinned() &&
      !identical(tutorial_lines(page), tutorial_lines(page, pinned()))) {
      cat(sprintf("%s%s changed since ggjbrowse's %s/%s.Rmd was compared with it; see ggjbrowse's CONTRIBUTING.md, Syncing the tutorials\n",
        if (nzchar(Sys.getenv("GITHUB_ACTIONS"))) "::warning::" else "",
        page_path(page), SRC_DIR, name))
    }
  }
  if (length(failed)) stop(paste(failed, collapse = "\n"), call. = FALSE)
  message("every track setting and footnote resolves")
}

build <- function(tutorials, args) {
  stale <- character()
  for (name in tutorials) {
    message(name)
    rmd <- expand(name)
    if ("--check" %in% args) {
      scratch <- file.path(tempdir(), "tutorials")
      fresh <- readLines(knit(name, rmd, scratch), encoding = "UTF-8")
      committed <- file.path(OUT_DIR, paste0(name, ".md"))
      if (!file.exists(committed) ||
        !identical(fresh, readLines(committed, encoding = "UTF-8"))) {
        stale <- c(stale, name)
      }
    } else {
      knit(name, rmd, OUT_DIR)
    }
  }
  if (length(stale)) {
    stop("out of date, rerun scripts/tutorials.R: ",
      paste(stale, collapse = ", "), call. = FALSE)
  }
}

main <- function(args) {
  tutorials <- names_of(args)
  if ("--changes" %in% args) {
    changes(tutorials)
  } else if ("--lint" %in% args) {
    lint(tutorials)
  } else {
    build(tutorials, args)
  }
}

main(commandArgs(trailingOnly = TRUE))
