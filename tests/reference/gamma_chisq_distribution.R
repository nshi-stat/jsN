# Reference values for the gamma and chi-squared distribution functions in statlib.js (issue #4).
#
# Usage (any working directory):
#   Rscript tests/reference/gamma_chisq_distribution.R
#   source("tests/reference/gamma_chisq_distribution.R")
# Output:
#   tests/reference/gamma_chisq_distribution.json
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
out_file <- file.path(script_dir, "gamma_chisq_distribution.json")

cases <- list()
add <- function(fn, args, expected) {
  cases[[length(cases) + 1]] <<- list(fn = fn, args = args, expected = expected)
}

# ---- gamma: density and distribution function (both tails) --------------------
# R parameterisation dgamma(x, shape, rate). Typical range, x = 0, very small and
# large x (extreme tails), and shape < 1, = 1 and large.
shapes <- c(0.1, 0.5, 1, 2, 2.5, 5, 10, 50, 100, 1000)
rates <- c(0.5, 1, 2)
x_values <- c(0, 1e-10, 0.001, 0.01, 0.1, 0.5, 1, 2, 3, 5, 7.5, 10, 20, 30, 50, 75, 100, 200, 500, 1000, 1e4, Inf)
for (a in shapes) for (r in rates) for (x in x_values) {
  add("dgamma", list(x, a, r), dgamma(x, a, r))
  for (lower in c(TRUE, FALSE)) add("pgamma", list(x, a, r, lower), pgamma(x, a, r, lower.tail = lower))
}

# ---- gamma: quantile function (both tails) ------------------------------------
p_values <- c(0, 1e-300, 1e-100, 1e-20, 1e-10, 1e-6, 0.001, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5,
              0.75, 0.9, 0.95, 0.975, 0.99, 0.999, 1 - 1e-6, 1 - 1e-10, 1)
for (a in shapes) for (r in rates) for (p in p_values) for (lower in c(TRUE, FALSE)) {
  add("qgamma", list(p, a, r, lower), qgamma(p, a, r, lower.tail = lower))
}

# ---- chi-squared (central): density, distribution and quantile ----------------
dfs <- c(0.1, 0.5, 1, 2, 2.5, 3, 5, 10, 30, 100, 1000)
for (df in dfs) {
  for (x in c(0, 1e-10, 0.001, 0.01, 0.1, 0.5, 1, 2, 3.841458820694124, 5, 10, 20, 30, 50, 100, 200, 500, 2000, Inf)) {
    add("dchisq", list(x, df), dchisq(x, df))
    for (lower in c(TRUE, FALSE)) add("pchisq", list(x, df, lower), pchisq(x, df, lower.tail = lower))
  }
  for (p in p_values) for (lower in c(TRUE, FALSE)) {
    add("qchisq", list(p, df, lower), qchisq(p, df, lower.tail = lower))
  }
}

# ---- noncentral chi-squared ---------------------------------------------------
# ncp = 0 (the noncentral algorithm, which must agree with the central one), small to
# moderate ncp and large ncp. For ncp >= 80 R's pnchisq() switches to AS 275, which
# computes the lower tail; the upper tail is 1 - lower tail and is only accurate to
# about 1e-10 in absolute terms, so probabilities below 1e-6 are not used there.
nc_dfs <- c(0.1, 1, 2, 2.5, 3, 5, 10, 30, 100)
ncps <- c(0, 0.5, 1, 5, 10, 20, 50, 100)
nc_x <- c(0, 0.01, 0.5, 1, 2, 5, 10, 20, 30, 50, 100, 150, 200, 300)
for (df in nc_dfs) for (ncp in ncps) {
  for (x in nc_x) {
    add("dchisq_ncp", list(x, df, ncp), dchisq(x, df, ncp))
    for (lower in c(TRUE, FALSE)) {
      v <- pchisq(x, df, ncp, lower.tail = lower)
      if (ncp >= 80 && v < 1e-6) next
      add("pchisq_ncp", list(x, df, ncp, lower), v)
    }
  }
}
# qchisq() with ncp > 0 is a bisection on pchisq() (slow), so a smaller grid is used.
for (df in c(0.1, 1, 2.5, 10, 100)) for (ncp in c(0, 0.5, 5, 20, 100)) {
  for (p in c(0, 0.001, 0.05, 0.5, 0.95, 0.999, 1)) for (lower in c(TRUE, FALSE)) {
    add("qchisq_ncp", list(p, df, ncp, lower), qchisq(p, df, ncp, lower.tail = lower))
  }
}

# ---- shape = 0 and df = 0 (point mass at zero) ---------------------------------
for (x in c(0, 1)) {
  add("dgamma", list(x, 0, 1), dgamma(x, 0, 1))
  add("dchisq", list(x, 0), dchisq(x, 0))
  for (lower in c(TRUE, FALSE)) {
    add("pgamma", list(x, 0, 1, lower), pgamma(x, 0, 1, lower.tail = lower))
    add("pchisq", list(x, 0, lower), pchisq(x, 0, lower.tail = lower))
    add("pchisq_ncp", list(x, 0, 2, lower), pchisq(x, 0, 2, lower.tail = lower))
  }
}
add("dchisq_ncp", list(1, 0, 2), dchisq(1, 0, 2))
for (lower in c(TRUE, FALSE)) {
  add("qgamma", list(0.5, 0, 1, lower), qgamma(0.5, 0, 1, lower.tail = lower))
  add("qchisq", list(0.5, 0, lower), qchisq(0.5, 0, lower.tail = lower))
  for (p in c(0.2, 0.5, 0.9)) add("qchisq_ncp", list(p, 0, 2, lower), qchisq(p, 0, 2, lower.tail = lower))
}

# ---- invalid inputs (NaN; R warns) and rate = 0 -------------------------------
nan_cases <- list(
  list("dgamma", list(NaN, 2, 1)), list("dgamma", list(1, NaN, 1)), list("dgamma", list(1, 2, NaN)),
  list("dgamma", list(1, -1, 1)), list("dgamma", list(1, 2, -1)), list("dgamma", list(-1, 2, 1)),
  list("pgamma", list(NaN, 2, 1, TRUE)), list("pgamma", list(1, NaN, 1, TRUE)), list("pgamma", list(1, 2, NaN, FALSE)),
  list("pgamma", list(1, -1, 1, TRUE)), list("pgamma", list(1, 2, -1, TRUE)), list("pgamma", list(-1, 2, 1, TRUE)),
  list("pgamma", list(-1, 2, 1, FALSE)),
  list("qgamma", list(NaN, 2, 1, TRUE)), list("qgamma", list(0.5, NaN, 1, TRUE)), list("qgamma", list(0.5, 2, NaN, TRUE)),
  list("qgamma", list(0.5, -1, 1, TRUE)), list("qgamma", list(0.5, 2, -1, TRUE)), list("qgamma", list(-0.1, 2, 1, TRUE)),
  list("qgamma", list(1.1, 2, 1, FALSE)),
  list("dgamma", list(1, 2, 0)), list("pgamma", list(1, 2, 0, TRUE)),
  list("dchisq", list(NaN, 2)), list("dchisq", list(1, NaN)), list("dchisq", list(1, -1)), list("dchisq", list(-1, 2)),
  list("pchisq", list(NaN, 2, TRUE)), list("pchisq", list(1, NaN, TRUE)), list("pchisq", list(1, -1, TRUE)),
  list("pchisq", list(-1, 2, TRUE)), list("pchisq", list(-1, 2, FALSE)),
  list("qchisq", list(NaN, 2, TRUE)), list("qchisq", list(0.5, NaN, TRUE)), list("qchisq", list(0.5, -1, TRUE)),
  list("qchisq", list(-0.1, 2, TRUE)), list("qchisq", list(1.1, 2, FALSE)),
  list("dchisq_ncp", list(1, 2, NaN)), list("dchisq_ncp", list(1, 2, -1)), list("dchisq_ncp", list(NaN, 2, 1)),
  list("dchisq_ncp", list(-1, 2, 1)),
  list("pchisq_ncp", list(1, 2, NaN, TRUE)), list("pchisq_ncp", list(1, 2, -1, TRUE)), list("pchisq_ncp", list(1, -1, 1, TRUE)),
  list("pchisq_ncp", list(-1, 2, 1, TRUE)), list("pchisq_ncp", list(-1, 2, 1, FALSE)),
  list("qchisq_ncp", list(0.5, 2, NaN, TRUE)), list("qchisq_ncp", list(0.5, 2, -1, TRUE)), list("qchisq_ncp", list(0.5, -1, 1, TRUE)),
  list("qchisq_ncp", list(-0.1, 2, 1, TRUE)), list("qchisq_ncp", list(1.1, 2, 1, FALSE))
)
r_fun <- list(
  dgamma = function(x, shape, rate) dgamma(x, shape, rate),
  pgamma = function(q, shape, rate, lower) pgamma(q, shape, rate, lower.tail = lower),
  qgamma = function(p, shape, rate, lower) qgamma(p, shape, rate, lower.tail = lower),
  dchisq = function(x, df) dchisq(x, df),
  pchisq = function(q, df, lower) pchisq(q, df, lower.tail = lower),
  qchisq = function(p, df, lower) qchisq(p, df, lower.tail = lower),
  dchisq_ncp = function(x, df, ncp) dchisq(x, df, ncp),
  pchisq_ncp = function(q, df, ncp, lower) pchisq(q, df, ncp, lower.tail = lower),
  qchisq_ncp = function(p, df, ncp, lower) qchisq(p, df, ncp, lower.tail = lower)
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
  sprintf("  \"generator\": \"tests/reference/gamma_chisq_distribution.R\","),
  sprintf("  \"R_version\": \"%s\",", R.version$version.string),
  sprintf("  \"created\": \"%s\",", format(Sys.Date())),
  "  \"cases\": [",
  paste(lines, collapse = ",\n"),
  "  ]",
  "}"
)
writeLines(json, out_file)
message(sprintf("Wrote %d cases to %s", length(cases), out_file))
