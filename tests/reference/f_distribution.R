# Reference values for the F distribution functions in statlib.js (issue #6).
#
# Usage (any working directory):
#   Rscript tests/reference/f_distribution.R
#   source("tests/reference/f_distribution.R")
# Output:
#   tests/reference/f_distribution.json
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
out_file <- file.path(script_dir, "f_distribution.json")

cases <- list()
add <- function(fn, args, expected) {
  cases[[length(cases) + 1]] <<- list(fn = fn, args = args, expected = expected)
}

# ---- central: density and distribution function (both tails) -----------------
# Typical range, x = 0 (density Inf for df1 < 2 and 1 for df1 = 2), very small and
# large x (extreme tails), df < 1 and non-integer df.
dfs1 <- c(0.5, 1, 2, 2.5, 3, 5, 10, 30, 100)
dfs2 <- c(0.5, 1, 2, 2.5, 5, 10, 30, 100)
x_values <- c(0, 1e-10, 0.001, 0.01, 0.1, 0.25, 0.5, 1, 1.5, 2, 3, 4, 5, 7.5, 10, 15, 20, 50, 100, 1000, 1e5, Inf)
for (df1 in dfs1) for (df2 in dfs2) for (x in x_values) {
  add("df", list(x, df1, df2), df(x, df1, df2))
  for (lower in c(TRUE, FALSE)) add("pf", list(x, df1, df2, lower), pf(x, df1, df2, lower.tail = lower))
}

# ---- central: quantile function (both tails) ----------------------------------
p_values <- c(0, 1e-100, 1e-20, 1e-10, 1e-6, 0.001, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5,
              0.75, 0.9, 0.95, 0.975, 0.99, 0.999, 1 - 1e-6, 1 - 1e-10, 1)
for (df1 in dfs1) for (df2 in dfs2) for (p in p_values) for (lower in c(TRUE, FALSE)) {
  add("qf", list(p, df1, df2, lower), qf(p, df1, df2, lower.tail = lower))
}

# ---- central: very large and infinite df (convergence to chi-squared / df1) ---
# R's qf() uses qchisq(p, df1) / df1 for df2 > 4e5 (df1 <= df2) and
# df2 / qchisq(1 - p, df2) for df1 > 4e5. pf() for very large finite df goes through
# pbeta() with a very large shape parameter, which is not accurate enough in
# statlib.js yet (issues #7 and #8), so only infinite df are used for pf().
big <- list(c(1, 1e6), c(5, 1e6), c(30, 1e9), c(5, Inf), c(1e6, 5), c(1e9, 30), c(Inf, 5), c(Inf, Inf))
for (d in big) {
  for (x in c(0.1, 0.5, 1, 2, 5)) {
    add("df", list(x, d[1], d[2]), df(x, d[1], d[2]))
    if (any(is.finite(d) & d > 1e5)) next
    for (lower in c(TRUE, FALSE)) add("pf", list(x, d[1], d[2], lower), pf(x, d[1], d[2], lower.tail = lower))
  }
  for (p in c(0.001, 0.05, 0.5, 0.95, 0.999)) for (lower in c(TRUE, FALSE)) {
    add("qf", list(p, d[1], d[2], lower), qf(p, d[1], d[2], lower.tail = lower))
  }
}

# ---- noncentral: density and distribution function (both tails) --------------
# ncp = 0 (the noncentral algorithms, which must agree with the central ones), small
# to moderate ncp and large ncp. R's pnbeta() stops when a bound on the remaining
# terms is below 1e-9, so its values are accurate to about 1e-9 in absolute terms.
nc_dfs1 <- c(0.5, 1, 2, 2.5, 3, 5, 10, 30)
nc_dfs2 <- c(0.5, 1, 2.5, 5, 10, 30, 100)
ncps <- c(0, 0.5, 1, 5, 10, 20, 50, 100)
nc_x <- c(0, 0.01, 0.1, 0.5, 1, 2, 3, 5, 10, 20, 50, 100, Inf)
# (x = Inf is used only for pf(): R's dnf() computes y / (1 + y) with y = Inf there.)
for (df1 in nc_dfs1) for (df2 in nc_dfs2) for (ncp in ncps) for (x in nc_x) {
  if (is.finite(x)) add("df_ncp", list(x, df1, df2, ncp), df(x, df1, df2, ncp))
  for (lower in c(TRUE, FALSE)) {
    add("pf_ncp", list(x, df1, df2, ncp, lower), pf(x, df1, df2, ncp, lower.tail = lower))
  }
}
# very large df2 (R uses the noncentral chi-squared distribution of df1 * x for df2 > 1e8;
# pf() for df2 = 1e6 goes through pbeta(), see above)
for (d in list(c(1, 1e6), c(5, 1e9), c(5, Inf), c(30, Inf))) for (ncp in c(0.5, 5, 20)) {
  for (x in c(0.1, 0.5, 1, 2, 5, 10)) {
    add("df_ncp", list(x, d[1], d[2], ncp), df(x, d[1], d[2], ncp))
    if (d[2] == 1e6) next
    for (lower in c(TRUE, FALSE)) {
      add("pf_ncp", list(x, d[1], d[2], ncp, lower), pf(x, d[1], d[2], ncp, lower.tail = lower))
    }
  }
}

# ---- noncentral: quantile function (both tails) -------------------------------
# qf() with ncp is a bisection on pnbeta() (slow), so a smaller grid is used. Its
# accuracy follows from that of pnbeta() (about 1e-9 in probability).
for (df1 in c(0.5, 1, 2.5, 5, 30)) for (df2 in c(1, 2.5, 10, 100)) for (ncp in c(0, 0.5, 5, 20, 100)) {
  for (p in c(0, 0.001, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 0.999, 1)) for (lower in c(TRUE, FALSE)) {
    add("qf_ncp", list(p, df1, df2, ncp, lower), qf(p, df1, df2, ncp, lower.tail = lower))
  }
}
for (d in list(c(5, 1e9), c(5, Inf))) for (ncp in c(0.5, 5, 20)) {
  for (p in c(0.001, 0.05, 0.5, 0.95, 0.999)) for (lower in c(TRUE, FALSE)) {
    add("qf_ncp", list(p, d[1], d[2], ncp, lower), qf(p, d[1], d[2], ncp, lower.tail = lower))
  }
}

# ---- invalid inputs (NaN; R warns) and negative x -----------------------------
nan_cases <- list(
  list("df", list(NaN, 3, 10)), list("df", list(1, NaN, 10)), list("df", list(1, 3, NaN)),
  list("df", list(1, 0, 10)), list("df", list(1, 3, -1)), list("df", list(-1, 3, 10)),
  list("pf", list(NaN, 3, 10, TRUE)), list("pf", list(1, NaN, 10, TRUE)), list("pf", list(1, 3, NaN, FALSE)),
  list("pf", list(1, -1, 10, TRUE)), list("pf", list(1, 3, 0, TRUE)), list("pf", list(-1, 3, 10, TRUE)),
  list("pf", list(-1, 3, 10, FALSE)),
  list("qf", list(NaN, 3, 10, TRUE)), list("qf", list(0.5, NaN, 10, TRUE)), list("qf", list(0.5, 3, NaN, TRUE)),
  list("qf", list(0.5, 0, 10, TRUE)), list("qf", list(0.5, 3, -1, TRUE)), list("qf", list(-0.1, 3, 10, TRUE)),
  list("qf", list(1.1, 3, 10, FALSE)),
  list("df_ncp", list(1, 3, 10, NaN)), list("df_ncp", list(1, 3, 10, -1)), list("df_ncp", list(NaN, 3, 10, 2)),
  list("df_ncp", list(1, 0, 10, 2)), list("df_ncp", list(1, 3, -1, 2)), list("df_ncp", list(-1, 3, 10, 2)),
  list("pf_ncp", list(1, 3, 10, NaN, TRUE)), list("pf_ncp", list(1, 3, 10, -1, TRUE)),
  list("pf_ncp", list(1, -1, 10, 2, TRUE)), list("pf_ncp", list(1, 3, 0, 2, FALSE)),
  list("pf_ncp", list(-1, 3, 10, 2, TRUE)), list("pf_ncp", list(-1, 3, 10, 2, FALSE)),
  list("qf_ncp", list(0.5, 3, 10, NaN, TRUE)), list("qf_ncp", list(0.5, 3, 10, -1, TRUE)),
  list("qf_ncp", list(0.5, -1, 10, 2, TRUE)), list("qf_ncp", list(0.5, 3, 0, 2, TRUE)),
  list("qf_ncp", list(-0.1, 3, 10, 2, TRUE)), list("qf_ncp", list(1.1, 3, 10, 2, FALSE))
)
r_fun <- list(
  df = function(x, df1, df2) df(x, df1, df2),
  pf = function(q, df1, df2, lower) pf(q, df1, df2, lower.tail = lower),
  qf = function(p, df1, df2, lower) qf(p, df1, df2, lower.tail = lower),
  df_ncp = function(x, df1, df2, ncp) df(x, df1, df2, ncp),
  pf_ncp = function(q, df1, df2, ncp, lower) pf(q, df1, df2, ncp, lower.tail = lower),
  qf_ncp = function(p, df1, df2, ncp, lower) qf(p, df1, df2, ncp, lower.tail = lower)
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
  sprintf("  \"generator\": \"tests/reference/f_distribution.R\","),
  sprintf("  \"R_version\": \"%s\",", R.version$version.string),
  sprintf("  \"created\": \"%s\",", format(Sys.Date())),
  "  \"cases\": [",
  paste(lines, collapse = ",\n"),
  "  ]",
  "}"
)
writeLines(json, out_file)
message(sprintf("Wrote %d cases to %s", length(cases), out_file))
