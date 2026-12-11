# Repeat ordinary package tests while recording executed R statements.
# Set DIPMIX_TEST_STAN=true to include the sampled brms example when Stan works.
coverage <- covr::package_coverage(type = "tests", line_exclusions = NULL)
overall <- covr::percent_coverage(coverage)
lines <- covr::tally_coverage(coverage)
r_lines <- grepl("(^|/)R/", lines$filename)
percentage <- 100 * mean(lines$value[r_lines] > 0)
print(coverage)
cat(sprintf("\nR line coverage: %.1f%%; overall line coverage: %.1f%%\n", percentage, overall))
if (percentage < 50) stop("R line coverage is below 50%.")
dir.create("inst/notes", showWarnings = FALSE, recursive = TRUE)
writeLines(c("# Test coverage", "", sprintf("R line coverage: %.1f%%.", percentage),
             "", "Measured with covr::package_coverage(type = 'tests'), selecting R files for the R percentage.",
             "This measures exercised R lines, not confidence interval coverage.",
             sprintf("Overall line coverage: %.1f%%.", overall),
             "The RTMB likelihood is checked against the analytic Gaussian integral and saved C++ density, derivative and fitted-model calculations."),
           "inst/notes/coverage.md")
