# tests/r_reference/netmeta_reference.R -- external reference values for the B4 regression tests.
#
# Run from the repository root:
#   Rscript tests/r_reference/netmeta_reference.R
# Writes tests/r_reference/netmeta_reference.json (committed; the tests read it, they do not run R).
#
# For each two-arm fixture network in tests/fixtures/ it records, from a common-effect netmeta fit:
#   total_q / total_df        Cochran's Q of the network (netmeta()$Q, $df.Q). The Python gii() must equal this.
#   between_q / between_df    design-by-treatment Q = decomp.design()$Q.decomp["Between designs", ]
#                             (Krahn, Binder & Konig 2013). design_by_treatment_chi2() and the page's Q must equal this.
#   within_q / within_df      decomp.design()$Q.decomp["Within designs", ]
# It also records netmeta's smokingcessation data (Hasselblad 1998) as pairwise log odds ratios, so a test can check
# whether the page's built-in example labelled "Hasselblad 1998" is that data.
#
# Effects are on the scale given in the CSV; sm = "MD" only tells netmeta not to transform them. Q statistics do not
# depend on the summary measure label.

suppressWarnings(suppressMessages({
  library(netmeta)
  library(jsonlite)
}))

fixtures <- c("b4_example", "b4_replicated", "b4_senn2013_twoarm")
nets <- list()
for (nm in fixtures) {
  d <- read.csv(file.path("tests", "fixtures", paste0(nm, ".csv")), stringsAsFactors = FALSE)
  stopifnot(!any(duplicated(d$study)))  # two-arm networks only
  fit <- netmeta(TE = d$effect, seTE = d$se, treat1 = d$treat1, treat2 = d$treat2, studlab = d$study,
                 sm = "MD", common = TRUE, random = FALSE)
  dd <- decomp.design(fit)
  qd <- dd$Q.decomp
  nets[[nm]] <- list(
    n_rows = nrow(d),
    n_treatments = fit$n,
    total_q = fit$Q, total_df = fit$df.Q,
    between_q = qd["Between designs", "Q"], between_df = qd["Between designs", "df"],
    within_q = qd["Within designs", "Q"], within_df = qd["Within designs", "df"]
  )
}

data(smokingcessation, package = "netmeta")
p <- pairwise(list(treat1, treat2, treat3), event = list(event1, event2, event3), n = list(n1, n2, n3),
              data = smokingcessation, sm = "OR")
smoking <- list(
  n_studies = nrow(smokingcessation),
  n_multiarm_studies = sum(!is.na(smokingcessation$treat3) & smokingcessation$treat3 != ""),
  n_rows = nrow(p),
  rows = data.frame(study = as.character(p$studlab), treat1 = as.character(p$treat1),
                    treat2 = as.character(p$treat2), TE = p$TE, seTE = p$seTE, stringsAsFactors = FALSE)
)

out <- list(
  generated_by = "tests/r_reference/netmeta_reference.R",
  R_version = R.version.string,
  netmeta_version = as.character(packageVersion("netmeta")),
  jsonlite_version = as.character(packageVersion("jsonlite")),
  networks = nets,
  smokingcessation = smoking
)
writeLines(toJSON(out, auto_unbox = TRUE, digits = NA, pretty = TRUE),
           file.path("tests", "r_reference", "netmeta_reference.json"))
cat("wrote tests/r_reference/netmeta_reference.json\n")
