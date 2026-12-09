# Minimal roxygen-to-Rd converter for this package (roxygen2 could not be installed in the build environment).
# Handles: title, description paragraph, @param, @inheritParams, @return, @details, @examples (incl. \donttest,
# \dontrun), @export, @rdname, @keywords internal, markdown `code`, [fun()] links and "* " bullet lists.
# Usage: Rscript tools/roxy_lite.R   (from the package root); rewrites man/.
md <- function(x) {
  x <- gsub("\\[([A-Za-z0-9.]+)::([A-Za-z_.][A-Za-z0-9_.]*)\\(\\)\\]", "\\\\code{\\\\link[\\1]{\\2}()}", x)
  x <- gsub("\\[([A-Za-z_.][A-Za-z0-9_.]*)\\(\\)\\]", "\\\\code{\\\\link{\\1}()}", x)
  x <- gsub("`([^`]+)`", "\\\\code{\\1}", x)
  x <- gsub("%", "\\%", x, fixed = TRUE)
  x <- gsub("(^|[^*\\w])\\*([^* ][^*]*[^* ])\\*($|[^*\\w])", "\\1\\\\emph{\\2}\\3", x, perl = TRUE)
  x
}
lists <- function(lines) {               # "* item" blocks -> \itemize
  out <- character(); inlist <- FALSE
  for (l in lines) {
    if (grepl("^\\s*\\* ", l)) { if (!inlist) { out <- c(out, "\\itemize{"); inlist <- TRUE }
      out <- c(out, sub("^\\s*\\* ", "\\\\item ", l))
    } else if (inlist && grepl("^\\s{2,}\\S", l)) out <- c(out, l)
    else { if (inlist) { out <- c(out, "}"); inlist <- FALSE }; out <- c(out, l) }
  }
  if (inlist) out <- c(out, "}")
  out
}
blocks <- list()
for (f in list.files("R", full.names = TRUE)) {
  L <- readLines(f); i <- 1
  while (i <= length(L)) {
    if (grepl("^#'", L[i])) {
      j <- i; while (j <= length(L) && grepl("^#'", L[j])) j <- j + 1
      txt <- sub("^#' ?", "", L[i:(j - 1)])
      obj <- if (j <= length(L)) sub("^\\s*([A-Za-z0-9_.]+)\\s*<-.*", "\\1", L[j]) else NA
      blocks[[length(blocks) + 1]] <- list(txt = txt, obj = obj)
      i <- j
    } else i <- i + 1
  }
}
parse <- function(b) {
  tags <- list(params = list(), inherit = character(), title = NULL, desc = character(), return = character(),
               details = character(), examples = character(), rdname = NULL, internal = FALSE, export = FALSE)
  cur <- "title"; buf <- character(); para <- 0
  flush <- function() {
    if (cur == "title") { para <<- 0 }
  }
  lines <- b$txt; k <- 1; sec <- "head"; head <- character()
  while (k <= length(lines)) {
    l <- lines[k]
    if (grepl("^@", l)) {
      tag <- sub("^@(\\w+).*", "\\1", l); rest <- sub("^@\\w+\\s*", "", l)
      if (tag == "param") { nm <- sub("\\s.*", "", rest); tags$params[[nm]] <- sub("^\\S+\\s*", "", rest); sec <- paste0("param:", nm) }
      else if (tag == "inheritParams") { tags$inherit <- c(tags$inherit, rest); sec <- "none" }
      else if (tag == "return") { tags$return <- rest; sec <- "return" }
      else if (tag == "details") { tags$details <- rest; sec <- "details" }
      else if (tag == "examples") { sec <- "examples" }
      else if (tag == "export") { tags$export <- TRUE; sec <- "none" }
      else if (tag == "rdname") { tags$rdname <- rest; sec <- "none" }
      else if (tag == "keywords") { tags$internal <- grepl("internal", rest); sec <- "none" }
      else sec <- "none"
    } else {
      if (sec == "head") head <- c(head, l)
      else if (startsWith(sec, "param:")) { nm <- sub("param:", "", sec); tags$params[[nm]] <- c(tags$params[[nm]], l) }
      else if (sec == "return") tags$return <- c(tags$return, l)
      else if (sec == "details") tags$details <- c(tags$details, l)
      else if (sec == "examples") tags$examples <- c(tags$examples, l)
    }
    k <- k + 1
  }
  head <- head[cumsum(nzchar(head)) > 0]
  brk <- which(!nzchar(head))
  tags$title <- if (length(brk)) paste(head[seq_len(brk[1] - 1)], collapse = " ") else paste(head, collapse = " ")
  tags$desc <- if (length(brk)) head[(brk[1] + 1):length(head)] else character()
  tags$obj <- b$obj
  tags
}
P <- lapply(blocks, parse)
P <- P[vapply(P, function(p) (p$export || p$internal || !is.null(p$rdname)) && (nzchar(p$title) || !is.null(p$rdname)), logical(1))]
byname <- setNames(P, vapply(P, function(p) p$obj, ""))
# group @rdname blocks into their target
files <- list()
for (p in P) { key <- if (is.null(p$rdname)) p$obj else p$rdname; files[[key]] <- c(files[[key]], list(p)) }
formals_of <- function(nm) {
  e <- asNamespace("emaconsequence"); f <- get(nm, envir = e)
  a <- formals(f)
  paste0(nm, "(", paste(vapply(names(a), function(n) {
    if (is.symbol(a[[n]]) && !nzchar(as.character(a[[n]]))) n else paste0(n, " = ", paste(deparse(a[[n]]), collapse = ""))
  }, ""), collapse = ", "), ")")
}
dir.create("man", showWarnings = FALSE); unlink(list.files("man", full.names = TRUE))
for (key in names(files)) {
  ps <- files[[key]]; main <- ps[[1]]
  objs <- vapply(ps, function(p) p$obj, "")
  params <- list(); for (p in ps) params <- c(params, p$params)
  args <- unique(unlist(lapply(objs, function(o) names(formals(get(o, envir = asNamespace("emaconsequence")))))))
  for (p in ps) for (src in p$inherit) {
    inh <- byname[[src]]$params
    keep <- vapply(names(inh), function(n) any(strsplit(n, ",")[[1]] %in% args), logical(1))
    params <- c(params, inh[setdiff(names(inh)[keep], names(params))])
  }
  # parameters documented jointly as "a,b,c"
  doc <- character()
  for (nm in names(params)) doc <- c(doc, sprintf("\\item{%s}{%s}", nm, paste(md(lists(params[[nm]])), collapse = "\n")))
  covered <- if (length(params)) unlist(strsplit(names(params), ",")) else character()
  miss <- setdiff(args, c(covered, "..."))
  if ("..." %in% args && !"..." %in% covered) doc <- c(doc, "\\item{...}{Unused.}")
  if (length(miss)) message("undocumented in ", key, ": ", paste(miss, collapse = ", "))
  out <- c("% Generated by tools/roxy_lite.R from the comments in R/: do not edit by hand",
           sprintf("\\name{%s}", key), sprintf("\\alias{%s}", objs), sprintf("\\title{%s}", md(main$title)))
  usage <- vapply(objs, function(o) {
    if (grepl("^(print|summary|plot)\\.", o)) { g <- sub("\\..*", "", o); cl <- sub("^[a-z]+\\.", "", o)
      sprintf("\\method{%s}{%s}(%s)", g, cl, sub("^[^(]*\\(", "", sub("\\)$", "", formals_of(o)))) |> sub(pattern = "\\)$", replacement = "")
    } else formals_of(o) }, "")
  usage <- ifelse(grepl("^\\\\method", usage), paste0(usage, ")"), usage)
  out <- c(out, "\\usage{", usage, "}")
  out <- c(out, "\\arguments{", doc, "}")
  out <- c(out, "\\description{", md(lists(if (length(main$desc)) main$desc else main$title)), "}")
  if (length(main$return)) out <- c(out, "\\value{", md(lists(main$return)), "}")
  if (length(main$details)) out <- c(out, "\\details{", md(lists(main$details)), "}")
  if (length(main$examples)) out <- c(out, "\\examples{", gsub("%", "\\%", main$examples, fixed = TRUE), "}")
  if (main$internal) out <- c(out, "\\keyword{internal}")
  writeLines(out, file.path("man", paste0(key, ".Rd")))
}
cat(length(files), "Rd files\n")
