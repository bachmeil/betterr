#!/usr/bin/env Rscript
# Introspects an installed R package and dumps metadata as JSON on stdout.
# Usage: Rscript introspect.R <package> [output.json]
# Part of the cran/base wrapper generator prototype.
#
# For every exported function this emits:
#   name        R function name
#   args        list of {name, has_default, default}
#   keyword     primary Rd \keyword (first listed; "misc" if none)
#   args_source "formals" (from formals()), "usage" (parsed from the Rd
#               \usage section - needed for primitives, whose formals()
#               is NULL), or "none" (could not be determined; generators
#               skip these and report them)
#
# NB: never assign a formal to a variable first - a missing formal
# becomes an unforceable binding. deparse() handles it directly and
# returns "" for formals without a default.

args <- commandArgs(trailingOnly = TRUE)
pkg <- args[1]
out <- if (length(args) >= 2) args[2] else ""

suppressMessages(library(pkg, character.only = TRUE))

exports <- sort(getNamespaceExports(pkg))

# ---- Rd metadata: alias -> (primary keyword, usage text) ----
# Rd objects are nested lists whose elements carry a "Rd_tag" attribute.
find_tag <- function(x, want) {
  if (!is.list(x)) return(NULL)
  if (identical(attr(x, "Rd_tag"), want)) return(x)
  for (el in x) {
    r <- find_tag(el, want)
    if (!is.null(r)) return(r)
  }
  NULL
}

# Flatten Rd content to plain R-like text. Tag-specific rules (verified
# against tools::Rd_db output):
#   \dots              -> "..."   (empty list tagged \dots)
#   \S3method{g}{c}     -> "g"     (tag is \S3method, not \method)
#   \dontrun etc.      -> dropped (example code, not signatures)
#   COMMENT            -> dropped
collect_text <- function(x) {
  if (is.character(x)) return(paste(x, collapse = ""))
  if (!is.list(x)) return("")
  tag <- attr(x, "Rd_tag")
  if (identical(tag, "\\dots")) return("...")
  if (identical(tag, "\\S3method") || identical(tag, "\\method")) {
    return(collect_text(x[[1]]))
  }
  if (identical(tag, "\\dontrun") || identical(tag, "\\donttest") ||
      identical(tag, "\\dontshow") || identical(tag, "COMMENT")) {
    return("")
  }
  paste(sapply(x, collect_text), collapse = "")
}

# Drop Rd comment lines ("% ...") and R comment lines ("# ...", "## ...")
# so the remaining text parses as R code.
clean_usage <- function(txt) {
  lines <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  lines <- lines[!grepl("^\\s*[%#]", lines)]
  paste(lines, collapse = "\n")
}

alias_info <- new.env(parent = emptyenv())
rd_db <- tryCatch(tools::Rd_db(pkg), error = function(e) NULL)
if (!is.null(rd_db)) {
  for (nm in names(rd_db)) {
    rd <- rd_db[[nm]]
    kw <- tryCatch(tools:::.Rd_get_metadata(rd, "keyword"), error = function(e) NULL)
    kw <- kw[!is.na(kw)]
    kw[kw == "NA"] <- "misc"          # a few Rd files literally say \keyword{NA}
    if (!length(kw)) kw <- "misc"
    usage_sec <- find_tag(rd, "\\usage")
    usage_txt <- if (is.null(usage_sec)) "" else clean_usage(collect_text(usage_sec))
    aliases <- tryCatch(tools:::.Rd_get_metadata(rd, "alias"), error = function(e) NULL)
    for (a in aliases) {
      if (is.null(alias_info[[a]])) {
        alias_info[[a]] <- list(keyword = kw[1], usage = usage_txt)
      }
    }
  }
}

# ---- usage-section parsing (fallback for primitives) ----
# In R parse trees, named arguments are TAGS (names of the argument
# list), not `=` calls; the values are the list elements themselves.
# Parse the arguments of one call expression into
# list(name, has_default, default) entries. Returns NULL if any argument
# has a shape we do not understand.
call_formals <- function(e) {
  as <- as.list(e)[-1]
  nms <- names(as)
  if (is.null(nms)) nms <- rep("", length(as))
  out <- list()
  for (i in seq_along(as)) {
    # tryCatch: empty arguments (f(x, ) or f(x =)) are "missing"
    # symbols that error when forced.
    res <- tryCatch({
      a <- as[[i]]
      nm <- nms[i]
      if (is.na(nm)) nm <- ""
      if (nm == "") {
        # unnamed argument: must be a plain symbol (x or ...)
        if (is.symbol(a)) {
          list(name = as.character(a), has_default = FALSE, default = "")
        } else {
          NULL
        }
      } else {
        d <- tryCatch(paste(deparse(a), collapse = " "),
                      error = function(e) NULL)
        if (is.null(d)) {
          # empty default: f(x =) means "required"
          list(name = nm, has_default = FALSE, default = "")
        } else {
          list(name = nm, has_default = TRUE, default = d)
        }
      }
    }, error = function(e) NULL)
    if (is.null(res)) return(NULL)
    out[[length(out) + 1]] <- res
  }
  out
}

# Find the usage statement for fn_name and parse its arguments.
# Replacement-function lines (foo(x) <- value) are skipped: their
# exports ("foo<-") are non-syntactic names that generators filter out.
usage_formals <- function(usage_txt, fn_name) {
  if (is.null(usage_txt) || !nzchar(usage_txt)) return(NULL)
  exprs <- tryCatch(parse(text = usage_txt), error = function(e) NULL)
  if (is.null(exprs)) return(NULL)
  for (e in exprs) {
    if (!is.call(e)) next
    if (identical(e[[1]], as.name("<-"))) next
    f1 <- e[[1]]
    # namespaced calls: base::foo(x) -> foo
    if (is.call(f1) && (identical(f1[[1]], as.name("::")) ||
                        identical(f1[[1]], as.name(":::")))) {
      f1 <- f1[[3]]
    }
    fname <- tryCatch(as.character(f1), error = function(e) "")
    if (length(fname) != 1 || is.na(fname) || fname != fn_name) next
    return(call_formals(e))
  }
  NULL
}

fn_to_json <- function(name) {
  f <- tryCatch(getExportedValue(pkg, name), error = function(e) NULL)
  if (is.null(f) || !is.function(f)) return(NULL)
  fm <- formals(f)
  source <- "formals"
  if (is.null(fm)) {
    info <- alias_info[[name]]
    u <- if (is.null(info)) NULL else info$usage
    uf <- usage_formals(u, name)
    if (is.null(uf)) {
      source <- "none"
      args <- list()
    } else {
      source <- "usage"
      args <- uf
    }
  } else {
    argnames <- names(fm)
    args <- lapply(seq_along(fm), function(i) {
      d <- paste(deparse(fm[[i]]), collapse = " ")
      list(name = argnames[i],
           has_default = nzchar(d),
           default = d)
    })
  }
  info <- alias_info[[name]]
  keyword <- if (is.null(info)) "misc" else info$keyword
  list(name = name, args = args, keyword = keyword, args_source = source)
}

functions <- Filter(Negate(is.null), lapply(exports, fn_to_json))

# minimal JSON emitter (avoids package dependencies)
json_escape <- function(s) {
  s <- gsub("\\", "\\\\", s, fixed = TRUE)
  s <- gsub('"', '\\"', s, fixed = TRUE)
  s <- gsub("\n", "\\n", s, fixed = TRUE)
  paste0('"', s, '"')
}
arg_json <- function(a) {
  paste0('{"name": ', json_escape(a$name),
         ', "has_default": ', tolower(as.character(a$has_default)),
         ', "default": ', json_escape(a$default), '}')
}
fn_json <- function(f) {
  paste0('{"name": ', json_escape(f$name),
         ', "keyword": ', json_escape(f$keyword),
         ', "args_source": ', json_escape(f$args_source),
         ', "args": [', paste(sapply(f$args, arg_json), collapse = ", "), ']}')
}
json <- paste0(
  '{"package": ', json_escape(pkg),
  ', "version": ', json_escape(as.character(packageVersion(pkg))),
  ', "functions": [', paste(sapply(functions, fn_json), collapse = ", "), ']}'
)

if (out == "") cat(json, "\n") else writeLines(json, out)
