# Reference values for the normal distribution functions in statlib.js (issue #2).
#
# Usage (any working directory):
#   Rscript tests/reference/normal_distribution.R
#   source("tests/reference/normal_distribution.R")
# Output:
#   tests/reference/normal_distribution.json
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
out_file <- file.path(script_dir, "normal_distribution.json")

cases <- list()
add <- function(fn, args, expected) {
  cases[[length(cases) + 1]] <<- list(fn = fn, args = args, expected = expected)
}

# ---- standard normal: density and distribution function (both tails) --------
# Typical range, the boundaries between the approximations used by R's pnorm()
# (0.67448975, sqrt(32), 8.2924, 37.5193), extreme tails and +-Inf.
z_values <- c(-Inf, -40, -38.5, -37.5, -37, -30, -20, -10, -8.5, -8, -7, -6, -5.657, -5, -4,
              -3, -2.5, -2, -1.5, -1, -0.6745, -0.5, -0.25, -0.1, -1e-10, -1e-300, 0, 1e-300,
              1e-10, 0.1, 0.25, 0.5, 0.6745, 1, 1.5, 1.959963984540054, 2, 2.5, 3, 4, 5, 5.657,
              6, 7, 8, 8.2924, 8.5, 10, 20, 30, 37, 37.5, 38.5, 40, Inf)
for (z in z_values) {
  add("dnorm", list(z, 0, 1), dnorm(z))
  for (lower in c(TRUE, FALSE)) add("pnorm", list(z, 0, 1, lower), pnorm(z, lower.tail = lower))
}

# ---- standard normal: quantile function (both tails) -------------------------
p_values <- c(0, 1e-300, 1e-100, 1e-50, 1e-20, 1e-16, 1e-15, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4,
              0.001, 0.01, 0.025, 0.05, 0.07, 0.075, 0.08, 0.1, 0.2, 0.25, 0.3, 0.4, 0.5,
              0.6, 0.7, 0.75, 0.8, 0.9, 0.92, 0.925, 0.93, 0.95, 0.975, 0.99, 0.999,
              1 - 1e-6, 1 - 1e-10, 1 - 1e-15, 1)
for (p in p_values) for (lower in c(TRUE, FALSE)) {
  add("qnorm", list(p, 0, 1, lower), qnorm(p, lower.tail = lower))
}

# ---- non-standard mean and standard deviation ---------------------------------
ms <- list(c(10, 2), c(-3, 0.5), c(100, 15), c(0, 1e-3), c(1e3, 1e2))
for (m in ms) {
  for (z in c(-6, -2, -1, -0.3, 0, 0.7, 1.5, 3, 9)) {
    x <- m[1] + z * m[2]
    add("dnorm", list(x, m[1], m[2]), dnorm(x, m[1], m[2]))
    for (lower in c(TRUE, FALSE)) add("pnorm", list(x, m[1], m[2], lower), pnorm(x, m[1], m[2], lower.tail = lower))
  }
  for (p in c(1e-10, 0.001, 0.025, 0.3, 0.5, 0.8, 0.975, 0.999)) for (lower in c(TRUE, FALSE)) {
    add("qnorm", list(p, m[1], m[2], lower), qnorm(p, m[1], m[2], lower.tail = lower))
  }
}

# ---- sd = 0 (point mass at the mean), sd = Inf, x = mean = +-Inf ----------------
for (x in c(-1, 2, 3)) {
  add("dnorm", list(x, 2, 0), dnorm(x, 2, 0))
  for (lower in c(TRUE, FALSE)) add("pnorm", list(x, 2, 0, lower), pnorm(x, 2, 0, lower.tail = lower))
}
for (p in c(0, 0.3, 1)) for (lower in c(TRUE, FALSE)) add("qnorm", list(p, 2, 0, lower), qnorm(p, 2, 0, lower.tail = lower))
add("dnorm", list(1, 0, Inf), dnorm(1, 0, Inf))
for (lower in c(TRUE, FALSE)) add("pnorm", list(1, 0, Inf, lower), pnorm(1, 0, Inf, lower.tail = lower))
add("qnorm", list(0.3, 0, Inf, TRUE), qnorm(0.3, 0, Inf))
add("qnorm", list(0.5, 0, Inf, TRUE), suppressWarnings(qnorm(0.5, 0, Inf)))

# ---- invalid inputs (NaN; R warns for sd < 0 and p outside [0, 1]) ----------------
nan_cases <- list(
  list("dnorm", list(NaN, 0, 1)), list("dnorm", list(0, NaN, 1)), list("dnorm", list(0, 0, NaN)),
  list("dnorm", list(1, 0, -1)), list("dnorm", list(Inf, Inf, 1)),
  list("pnorm", list(NaN, 0, 1, TRUE)), list("pnorm", list(0, NaN, 1, TRUE)), list("pnorm", list(0, 0, NaN, FALSE)),
  list("pnorm", list(1, 0, -1, TRUE)), list("pnorm", list(-Inf, -Inf, 1, TRUE)),
  list("qnorm", list(NaN, 0, 1, TRUE)), list("qnorm", list(0.5, NaN, 1, TRUE)), list("qnorm", list(0.5, 0, NaN, TRUE)),
  list("qnorm", list(0.5, 0, -1, TRUE)), list("qnorm", list(-0.1, 0, 1, TRUE)), list("qnorm", list(1.1, 0, 1, FALSE))
)
r_fun <- list(
  dnorm = function(x, mean, sd) dnorm(x, mean, sd),
  pnorm = function(q, mean, sd, lower) pnorm(q, mean, sd, lower.tail = lower),
  qnorm = function(p, mean, sd, lower) qnorm(p, mean, sd, lower.tail = lower)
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
  sprintf("  \"generator\": \"tests/reference/normal_distribution.R\","),
  sprintf("  \"R_version\": \"%s\",", R.version$version.string),
  sprintf("  \"created\": \"%s\",", format(Sys.Date())),
  "  \"cases\": [",
  paste(lines, collapse = ",\n"),
  "  ]",
  "}"
)
writeLines(json, out_file)
message(sprintf("Wrote %d cases to %s", length(cases), out_file))
