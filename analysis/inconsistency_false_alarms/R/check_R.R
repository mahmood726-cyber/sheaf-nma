suppressMessages(library(netmeta)); source("nma_inconsistency.R"); d <- read.csv("v2.csv")
r <- nma_inconsistency(netmeta(TE, seTE, t1, t2, id, data = d, sm = "MD", common = FALSE, random = TRUE)); print(r, digits = 7)
stopifnot(abs(r$global$p.usual - 0.077649) < 1e-5, abs(r$global$p.corrected - 0.145384) < 1e-5, abs(min(r$node.splitting$p.adjusted) - 0.481352) < 1e-5, r$distinct.tests == 4)
data(Senn2013); s <- subset(Senn2013, !studlab %in% studlab[duplicated(studlab)]); print(nma_inconsistency(netmeta(TE, seTE, treat1, treat2, studlab, data = s, sm = "MD")), digits = 4); cat("all checks passed\n")
