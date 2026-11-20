# Reference values for the special functions in statlib.js (issue #1).
#
# Usage (any working directory):
#   Rscript tests/reference/special_functions.R
#   source("tests/reference/special_functions.R")
# Output:
#   tests/reference/special_functions.json
#
# Only base R is used. Values are written with 17 significant digits so that
# they round-trip exactly to IEEE 754 doubles. Non-finite values are written
# as the strings "Inf", "-Inf" and "NaN" (JSON has no such numbers).

# The JSON file is written next to this script, whatever the working directory is
# (works with Rscript, source() and RStudio's "Source" button).
script_dir <- local({
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) > 0) {
    dirname(normalizePath(sub("^--file=", "", file_arg[1])))
  } else if (!is.null(sys.frame(1)$ofile)) {
    dirname(normalizePath(sys.frame(1)$ofile))
  } else if (dir.exists(file.path("tests", "reference"))) {
    file.path("tests", "reference")
  } else {
    stop("Run from the repository root, or use source() / Rscript with the script path.")
  }
})
out_file <- file.path(script_dir, "special_functions.json")

cases <- list()
add <- function(fn, args, expected) {
  cases[[length(cases) + 1]] <<- list(fn = fn, args = args, expected = expected)
}

# ---- log-gamma: lgamma(z) ----------------------------------------------------
z_values <- c(1e-8, 1e-4, 0.01, 0.1, 0.5, 1, 1.5, 2, 2.5, 3, 5, 10, 20.5,
              50, 100, 171.5, 1e3, 1e5, 1e10)
for (z in z_values) add("lgamma", list(z), lgamma(z))
# z <= 0: log|Gamma(z)| (reflection formula); +Inf at the poles 0, -1, -2, ...
z_nonpos <- c(0, -1, -2, -10, -1e-8, -0.5, -1.5, -2.5, -10.3, -100.5)
for (z in z_nonpos) add("lgamma", list(z), suppressWarnings(lgamma(z)))

# ---- log-beta: lbeta(a, b) ---------------------------------------------------
ab_values <- c(0.01, 0.1, 0.5, 1, 2, 5, 10, 50, 100)
for (a in ab_values) for (b in ab_values) add("lbeta", list(a, b), lbeta(a, b))
add("lbeta", list(1000, 1000), lbeta(1000, 1000))

# ---- regularized incomplete beta: pbeta(x, p, q), betain(x, p, q, lbeta) -----
x_values  <- c(0, 1e-10, 1e-4, 0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 1)
pq_values <- list(c(0.1, 0.1), c(0.5, 0.5), c(1, 1), c(0.5, 5), c(2, 3),
                  c(5, 2), c(10, 10), c(1, 100), c(50, 100), c(100, 50))
for (pq in pq_values) for (x in x_values) {
  value <- pbeta(x, pq[1], pq[2])
  add("pbeta",  list(x, pq[1], pq[2]), value)
  add("betain", list(x, pq[1], pq[2]), value)  # log B(p, q) is supplied by the test
}

# ---- regularized incomplete gamma: pgamma(q, shape, rate, lower.tail) --------
q_values     <- c(0, 1e-6, 0.01, 0.1, 0.5, 1, 2, 5, 10, 20, 50, 100, Inf)
shape_values <- c(0.1, 0.5, 1, 2, 5, 10, 50, 100)
for (shape in shape_values) for (q in q_values) for (lower in c(TRUE, FALSE)) {
  add("pgamma", list(q, shape, 1, lower), pgamma(q, shape, 1, lower.tail = lower))
}
for (shape in c(0.5, 2, 10)) for (q in c(0.1, 1, 5, 20)) {
  add("pgamma", list(q, shape, 2, TRUE), pgamma(q, shape, 2, lower.tail = TRUE))
}

# ---- write JSON (base R only) ------------------------------------------------
num <- function(v) {
  if (is.logical(v)) return(if (v) "true" else "false")
  if (is.nan(v)) return("\"NaN\"")
  if (is.infinite(v)) return(if (v > 0) "\"Inf\"" else "\"-Inf\"")
  sprintf("%.17g", v)
}
lines <- vapply(cases, function(cs) {
  sprintf("    {\"fn\": \"%s\", \"args\": [%s], \"expected\": %s}",
          cs$fn, paste(vapply(cs$args, num, ""), collapse = ", "), num(cs$expected))
}, "")
json <- c(
  "{",
  sprintf("  \"generator\": \"tests/reference/special_functions.R\","),
  sprintf("  \"R_version\": \"%s\",", R.version$version.string),
  sprintf("  \"created\": \"%s\",", format(Sys.Date())),
  "  \"cases\": [",
  paste(lines, collapse = ",\n"),
  "  ]",
  "}"
)
writeLines(json, out_file)
message(sprintf("Wrote %d cases to %s", length(cases), out_file))
