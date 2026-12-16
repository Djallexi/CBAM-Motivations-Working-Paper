# ==============================================================================
# 99_validate.R -- Compare every table produced by the pipeline with the paper
#
# For each file in out/tables, finds the table with the same \label in
# paper/cbam_paper.tex and compares, row by row, the numbers of the table body
# (between \toprule and \bottomrule) and of the notes. Writes VALIDATION.md:
#   identical         every number matches
#   rounding          numbers differ by one unit in the last reported digit
#   differs           at least one larger difference (listed)
# ==============================================================================

if (!exists("OUT_DIR")) OUT_DIR <- "out"
TAB_DIR <- file.path(OUT_DIR, "tables")
PAPER <- if (exists("PAPER_TEX")) PAPER_TEX else "paper/cbam_paper.tex"
paper <- readLines(PAPER, warn = FALSE)

# Block of lines of the table environment that holds \label{lab}
block_of <- function(lines, lab) {
  i <- grep(sprintf("\\label{%s}", lab), lines, fixed = TRUE)[1]
  if (is.na(i)) return(NULL)
  a <- max(grep("\\\\begin\\{(table|ThreePartTable)\\}", lines[1:i]))
  b <- i - 1 + min(grep("\\\\end\\{(table|ThreePartTable)\\}", lines[i:length(lines)]))
  lines[a:b]
}
# Numbers of a piece of LaTeX: "$-$" is a minus sign, thousands separators removed;
# column specifications, lengths and table labels are left out
nums <- function(x) {
  x <- gsub("\\$-\\$", "-", x)
  x <- gsub("\\\\(label|ref|eqref|cmidrule|setlength|caption)(\\([^)]*\\))?\\{[^}]*\\}(\\{[^}]*\\})?", " ", x)
  x <- gsub("\\[[0-9.]+(pt|ex|em)\\]|\\\\vskip [0-9.]+pt|p\\{[0-9.]+cm\\}|[0-9.]+(pt|cm|em)", " ", x)
  x <- gsub("Table[~ ]?[A-Z]?[0-9]+|Equation[~ ]?\\([0-9]+\\)|Models?[~ ]?[0-9]|Section[~ ]?[0-9]+", " ", x)
  m <- regmatches(x, gregexpr("-?[0-9][0-9,]*\\.?[0-9]*", x))
  lapply(m, function(v) { v <- gsub(",(?=[0-9]{3}(\\D|$))", "", v, perl = TRUE); v <- sub(",$", "", v); v })
}
body_lines <- function(bl) {
  a <- grep("\\\\toprule", bl)[1]; b <- grep("\\\\bottomrule", bl); b <- b[length(b)]
  if (is.na(a) || !length(b)) return(character(0))
  x <- bl[(a + 1):(b - 1)]
  x[!grepl("^\\s*\\\\(midrule|cmidrule|noalign|addlinespace|endhead|endfirsthead|endfoot|endlastfoot)\\b", x)]
}
note_text <- function(bl) {
  i <- grep("\\\\item", bl)
  if (!length(i)) return("")
  paste(bl[i[1]:length(bl)], collapse = " ")
}
digits_of <- function(s) { p <- regmatches(s, regexpr("\\.[0-9]+$", s)); if (length(p)) nchar(p) - 1 else 0 }
classify <- function(a, b) {             # a: paper, b: pipeline (strings)
  if (identical(a, b)) return("same")
  x <- suppressWarnings(as.numeric(a)); y <- suppressWarnings(as.numeric(b))
  if (is.na(x) || is.na(y)) return("differs")
  unit <- 10^(-max(digits_of(a), digits_of(b)))
  if (abs(x - y) <= unit + 1e-9) "rounding" else "differs"
}
compare_rows <- function(pl, ql) {
  pn <- nums(pl); qn <- nums(ql)
  keep_p <- lengths(pn) > 0; keep_q <- lengths(qn) > 0
  pl <- pl[keep_p]; ql <- ql[keep_q]; pn <- pn[keep_p]; qn <- qn[keep_q]
  out <- list(); status <- "same"
  if (length(pn) != length(qn) || any(lengths(pn) != lengths(qn))) {
    a <- unlist(pn); b <- unlist(qn)
    return(list(status = "structure", detail = sprintf(
      "Numbers per row differ in count (paper %d rows / %d numbers, pipeline %d rows / %d numbers).",
      length(pn), length(a), length(qn), length(b)), rows = NULL))
  }
  for (r in seq_along(pn)) {
    cl <- mapply(classify, pn[[r]], qn[[r]])
    if (any(cl != "same")) {
      lab <- trimws(gsub("\\\\quad|\\\\textit|[{}]", "", sub("&.*", "", ql[r])))
      if (lab == "") lab <- "(standard errors)"
      out[[length(out) + 1]] <- data.frame(row = lab, paper = paste(pn[[r]], collapse = " "),
                                           pipeline = paste(qn[[r]], collapse = " "),
                                           kind = if (any(cl == "differs")) "differs" else "rounding")
      if (any(cl == "differs")) status <- "differs" else if (status == "same") status <- "rounding"
    }
  }
  list(status = status, rows = if (length(out)) do.call(rbind, out) else NULL)
}

files <- sort(list.files(TAB_DIR, pattern = "\\.tex$", full.names = TRUE))
rep <- c("# Validation of the pipeline against the paper", "",
         sprintf("Paper: `%s`. Tables: `%s`. Each number of the table body and of the notes is compared, row by row.", PAPER, TAB_DIR),
         "", "| Table (label) | Body | Notes |", "|---|---|---|")
details <- character(0)
summary_status <- c()
for (f in files) {
  ql <- readLines(f, warn = FALSE)
  lab_line <- grep("\\\\label\\{", ql, value = TRUE)[1]
  lab <- sub("^\\\\label\\{([^}]*)\\}$", "\\1", regmatches(lab_line, regexpr("\\\\label\\{[^}]*\\}", lab_line)))
  pb <- block_of(paper, lab)
  if (is.null(pb)) {
    rep <- c(rep, sprintf("| `%s` | not in the paper | |", lab)); next
  }
  cb <- compare_rows(body_lines(pb), body_lines(ql))
  cn <- compare_rows(note_text(pb), note_text(ql))
  summary_status[lab] <- cb$status
  rep <- c(rep, sprintf("| `%s` | %s | %s |", lab, cb$status, cn$status))
  if (cb$status != "same" || cn$status != "same") {
    details <- c(details, "", sprintf("## `%s` (%s)", lab, basename(f)))
    for (part in list(list("Body", cb), list("Notes", cn))) {
      x <- part[[2]]
      if (x$status == "same") next
      details <- c(details, "", sprintf("**%s:** %s", part[[1]], x$status))
      if (!is.null(x$detail)) details <- c(details, "", x$detail)
      if (!is.null(x$rows)) details <- c(details, "", "| Row | Paper | Pipeline | Kind |", "|---|---|---|---|",
                                         sprintf("| %s | %s | %s | %s |", gsub("\\|", "\\\\|", x$rows$row),
                                                 x$rows$paper, x$rows$pipeline, x$rows$kind))
    }
  }
}
# Numbers quoted in the text (when the pipeline has just run: NUM is in memory)
txt <- character(0)
if (exists("NUM") && length(NUM)) {
  g <- function(k, i = NULL) { x <- unlist(NUM[[k]]); if (is.null(i)) x else x[i] }
  r3 <- function(x) paste(formatC(x, format = "f", digits = 3), collapse = ", ")
  CHECKS <- list(
    c("Pseudo-R2, socio-demographics + motivations, no wave-1 support (Section 1)", "0.140", r3(g("pseudoR2_socio_mot"))),
    c("Correlation of cost concern and expected cost (Section 3)", "0.22", formatC(g("corr_cost_concern_expected"), format = "f", digits = 2)),
    c("First-difference ratio, trade protection / environment (Conclusion: about 1.5)", "1.5", formatC(g("fd_ratio_prot_env")[1], format = "f", digits = 2)),
    c("Lagged-dependent-variable ratio (Appendix E)", "1.61", formatC(g("ldv_ratio_prot_env"), format = "f", digits = 2)),
    c("Frames, difference in means (Appendix F)", "-0.030, -0.025, 0.003", r3(g("frame_diff_means"))),
    c("Frames, randomization inference p (Appendix F)", "0.57 to 0.90", r3(g("frame_ri_p"))),
    c("Frames, ANCOVA SE / difference-in-means SE (Appendix F: about 15% smaller)", "about 0.85", r3(g("frame_se_ancova_vs_diff_means"))),
    c("Holm, matched pairs, protectionist x trade protection (Appendix F)", "0.028", r3(g("holm3_matched")[2])),
    c("Holm, nine pairs: prot x prot, prot x coop, coop x coop (Appendix F)", "0.083, 0.120, 0.529", r3(g("holm9")[c(5, 8, 9)])),
    c("Holm, nine pairs, stable thirds, prot x prot (Appendix F)", "0.051", r3(g("holm9_stable")[5])),
    c("Randomization inference, two interactions per SD (Appendix F)", "0.002, 0.004", r3(g("frame_ri_interactions_p"))),
    c("Straight-liners on pre-treatment items: N and interactions (Appendix F)", "9,091; 0.097, -0.098",
      paste0(fmt_n(g("frame_alt_straightliners")[1]), "; ", r3(g("frame_alt_straightliners")[2:3]))),
    c("Cross-lagged z, covariance of the two equations kept (paper: independent)", "8.21, 2.90", r3(g("crosslag_z_joint"))))
  txt <- c("", "## Numbers quoted in the text", "",
           "| Quantity | Paper | Pipeline |", "|---|---|---|",
           sapply(CHECKS, function(x) sprintf("| %s | %s | %s |", x[1], x[2], x[3])))
}
writeLines(c(rep, details, txt), "VALIDATION.md")
cat("VALIDATION.md written:", sum(summary_status == "same"), "identical,",
    sum(summary_status == "rounding"), "rounding,", sum(!summary_status %in% c("same", "rounding")), "other\n")
print(summary_status)
