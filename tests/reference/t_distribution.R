# Reference values for the t distribution functions in statlib.js (issue #3).
#
# Usage (any working directory):
#   Rscript tests/reference/t_distribution.R
#   source("tests/reference/t_distribution.R")
# Output:
#   tests/reference/t_distribution.json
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
out_file <- file.path(script_dir, "t_distribution.json")

cases <- list()
add <- function(fn, args, expected) {
  cases[[length(cases) + 1]] <<- list(fn = fn, args = args, expected = expected)
}

# ---- central t: density and distribution function (both tails) ------------
x_values  <- c(-Inf, -1e3, -50, -10, -5, -2, -1, -0.5, -1e-8, 0, 1e-8, 0.5, 1, 2,
               5, 10, 50, 1e3, Inf)
df_values <- c(0.1, 0.5, 1, 1.5, 2, 2.5, 3, 5, 10, 30, 100, 1e3, 1e5, 1e7, Inf)
for (df in df_values) for (x in x_values) {
  add("dt", list(x, df), dt(x, df))
  for (lower in c(TRUE, FALSE)) add("pt", list(x, df, lower), pt(x, df, lower.tail = lower))
}

# ---- central t: quantile function (both tails) ------------------------------
p_values <- c(0, 1e-100, 1e-10, 0.001, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 0.75,
              0.9, 0.95, 0.975, 0.99, 0.999, 1 - 1e-10, 1)
df_q <- c(1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 12, 20, 30, 100, 1e3, 1e5, 1e7)
for (df in df_q) for (p in p_values) for (lower in c(TRUE, FALSE)) {
  add("qt", list(p, df, lower), qt(p, df, lower.tail = lower))
}
# df < 1: R inverts pt() by bisection. Extreme p are left out: there the result
# depends on the last bits of pt() near 1.
for (df in c(0.5, 0.9)) for (p in c(0, 0.01, 0.025, 0.1, 0.25, 0.5, 0.75, 0.9, 0.975, 0.99, 1)) {
  for (lower in c(TRUE, FALSE)) add("qt", list(p, df, lower), qt(p, df, lower.tail = lower))
}

# ---- noncentral t: density, distribution function, quantile -----------------
df_nc  <- c(1, 2.5, 5, 10, 30, 100)
ncp_nc <- c(-5, -2, -0.5, 0.5, 1, 2, 5, 10)
x_nc   <- c(-5, -2, -0.5, -1e-9, 0, 1e-9, 0.5, 1, 2, 5, 10, 20)
for (df in df_nc) for (ncp in ncp_nc) {
  for (x in x_nc) {
    add("dt_ncp", list(x, df, ncp), dt(x, df, ncp))
    for (lower in c(TRUE, FALSE)) add("pt_ncp", list(x, df, ncp, lower), pt(x, df, ncp, lower.tail = lower))
  }
  for (p in c(0.001, 0.05, 0.5, 0.95, 0.999)) for (lower in c(TRUE, FALSE)) {
    add("qt_ncp", list(p, df, ncp, lower), qt(p, df, ncp, lower.tail = lower))
  }
}
# Normal approximation used by R (df > 4e5, or ncp > 37.62) and the limit df = Inf
for (x in c(-2, 0.5, 2, 5, 40, 45)) for (lower in c(TRUE, FALSE)) {
  add("pt_ncp", list(x, 10, 40, lower), pt(x, 10, 40, lower.tail = lower))
  add("pt_ncp", list(x, 1e6, 2, lower), pt(x, 1e6, 2, lower.tail = lower))
  add("pt_ncp", list(x, Inf, 2, lower), pt(x, Inf, 2, lower.tail = lower))
}
for (x in c(-2, 0.5, 2, 5)) add("dt_ncp", list(x, Inf, 2), dt(x, Inf, 2))
# x = +-Inf and p = 0, 1
for (x in c(-Inf, Inf)) for (lower in c(TRUE, FALSE)) {
  add("pt_ncp", list(x, 5, 1, lower), pt(x, 5, 1, lower.tail = lower))
}
for (x in c(-Inf, Inf)) add("dt_ncp", list(x, 5, 1), dt(x, 5, 1))
for (p in c(0, 1)) for (lower in c(TRUE, FALSE)) {
  add("qt_ncp", list(p, 5, 1, lower), qt(p, 5, 1, lower.tail = lower))
}

# ---- invalid inputs (R returns NaN, with a warning for df <= 0 and p outside [0, 1]) ----
nan_cases <- list(
  list("dt", list(NaN, 5)), list("dt", list(1, NaN)), list("dt", list(1, 0)), list("dt", list(1, -1)),
  list("pt", list(NaN, 5, TRUE)), list("pt", list(1, NaN, TRUE)), list("pt", list(1, 0, TRUE)),
  list("pt", list(1, -1, FALSE)),
  list("qt", list(NaN, 5, TRUE)), list("qt", list(0.5, NaN, TRUE)), list("qt", list(0.5, 0, TRUE)),
  list("qt", list(0.5, -1, TRUE)), list("qt", list(-0.1, 5, TRUE)), list("qt", list(1.1, 5, FALSE)),
  list("dt_ncp", list(1, 5, NaN)), list("dt_ncp", list(1, 0, 1)), list("dt_ncp", list(NaN, 5, 1)),
  list("pt_ncp", list(1, 5, NaN, TRUE)), list("pt_ncp", list(1, 0, 1, TRUE)), list("pt_ncp", list(NaN, 5, 1, TRUE)),
  list("qt_ncp", list(0.5, 5, NaN, TRUE)), list("qt_ncp", list(0.5, 0, 1, TRUE)),
  list("qt_ncp", list(-0.1, 5, 1, TRUE)), list("qt_ncp", list(1.1, 5, 1, TRUE))
)
r_fun <- list(
  dt = function(x, df) dt(x, df),
  pt = function(x, df, lower) pt(x, df, lower.tail = lower),
  qt = function(p, df, lower) qt(p, df, lower.tail = lower),
  dt_ncp = function(x, df, ncp) dt(x, df, ncp),
  pt_ncp = function(x, df, ncp, lower) pt(x, df, ncp, lower.tail = lower),
  qt_ncp = function(p, df, ncp, lower) qt(p, df, ncp, lower.tail = lower)
)
for (cs in nan_cases) add(cs[[1]], cs[[2]], suppressWarnings(do.call(r_fun[[cs[[1]]]], cs[[2]])))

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
  sprintf("  \"generator\": \"tests/reference/t_distribution.R\","),
  sprintf("  \"R_version\": \"%s\",", R.version$version.string),
  sprintf("  \"created\": \"%s\",", format(Sys.Date())),
  "  \"cases\": [",
  paste(lines, collapse = ",\n"),
  "  ]",
  "}"
)
writeLines(json, out_file)
message(sprintf("Wrote %d cases to %s", length(cases), out_file))
