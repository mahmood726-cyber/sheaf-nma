# Inconsistency tests with better false-alarm control, for a netmeta object.
# Two-arm studies only: multi-arm networks were not simulated, so the function stops.
nma_inconsistency <- function(x) {
  stopifnot(inherits(x, "netmeta"))
  if (any(x$narms > 2)) stop("Multi-arm studies present: these corrections were only tested on two-arm studies.")
  y <- x$TE; v <- x$seTE^2; des <- paste(x$treat1, x$treat2, sep = "\r")
  flip <- match(paste(x$treat2, x$treat1, sep = "\r"), des); f <- !is.na(flip) & x$treat1 > x$treat2
  y[f] <- -y[f]; a <- ifelse(f, x$treat2, x$treat1); b <- ifelse(f, x$treat1, x$treat2)
  des <- factor(paste(a, b, sep = "\r")); k <- length(y); D <- nlevels(des); dfw <- k - D
  ed <- do.call(rbind, strsplit(levels(des), "\r", fixed = TRUE)); trts <- sort(unique(c(ed)))
  X <- outer(ed[, 1], trts, "==") - outer(ed[, 2], trts, "=="); dfi <- D - qr(X)$rank
  if (dfi < 1) stop("No closed loops, so inconsistency cannot be tested.")
  if (dfw < 1) stop("No comparison has two or more studies, so heterogeneity cannot be separated from inconsistency.")
  Qw <- function(t2) { w <- 1 / (v + t2); m <- tapply(w * y, des, sum) / tapply(w, des, sum); sum(w * (y - m[des])^2) }
  w <- 1 / v; C <- sum(tapply(w, des, sum) - tapply(w^2, des, sum) / tapply(w, des, sum))
  t2 <- max(0, (Qw(0) - dfw) / C)                       # DerSimonian-Laird, within comparisons
  w <- 1 / (v + t2); W <- as.numeric(tapply(w, des, sum)); d <- as.numeric(tapply(w * y, des, sum)) / W
  Xs <- X[, -1, drop = FALSE]; r <- qr.resid(qr(Xs * sqrt(W)), d * sqrt(W)); Q <- sum(r^2)
  s2 <- max(1, Qw(t2) / dfw)
  # distinct node-splits: comparisons in series share one test
  N <- qr.Q(qr(t(rbind(t(Xs)))), complete = TRUE)[, -seq_len(qr(Xs)$rank), drop = FALSE]
  len <- sqrt(rowSums(N^2)); U <- N[len > 1e-8, , drop = FALSE] / len[len > 1e-8]
  S <- abs(tcrossprod(U)) > 1 - 1e-8; m <- sum(!duplicated(apply(S, 1, function(z) which(z)[1])))
  ns <- netmeta::netsplit(x)$compare.random; ns <- ns[!is.na(ns$p), c("comparison", "TE", "p")]
  ns$p.adjusted <- pmin(1, ns$p * m); rownames(ns) <- NULL
  list(global = data.frame(Q = Q, df1 = dfi, df2 = dfw, tau2.within = t2, scale = s2,
         p.usual = pchisq(Q, dfi, lower.tail = FALSE), p.corrected = pf(Q / dfi / s2, dfi, dfw, lower.tail = FALSE)),
       distinct.tests = m, node.splitting = ns)
}
