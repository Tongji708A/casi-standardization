# CASI prototype (2026-08-13): curve-anchored standardization index, base R.
#
# Implements the R2-recommended design choices from notes/SURVEY_standardization_metric.md:
#   distance   = Procrustes (GPA-aligned RMSD) on arc-length-resampled curves
#   scale norm = per-curve arc length
#   layers     = per-curve-type deviation profile + equal-weight scalar
#   mean form  = GPA/Karcher-style iterated Procrustes mean
#
# Two synthetic experiments, no external data needed:
#   M3-lite  validity: deformation-amplitude gradient -> index must rise monotonically
#   M4-lite  fragment robustness: arc retention 90%..30% -> index stability band
#
#   Rscript code/casi_prototype.R      (run from R260814-casi-standardization/)

suppressMessages(library(jsonlite))
set.seed(260813)

## ---- geometry helpers -----------------------------------------------------

arclen <- function(P) sum(sqrt(rowSums(diff(P)^2)))

resample_curve <- function(P, k = 50) {
  seg <- sqrt(rowSums(diff(P)^2))
  s   <- c(0, cumsum(seg))
  st  <- seq(0, s[length(s)], length.out = k)
  t(sapply(st, function(x) {
    i <- max(which(s <= x)); i <- min(i, nrow(P) - 1)
    w <- if (seg[i] > 0) (x - s[i]) / seg[i] else 0
    P[i, ] + w * (P[i + 1, ] - P[i, ])
  }))
}

kabsch_rot <- function(P, M) {       # rotation R with P %*% R ~= M (rows = points)
  s <- svd(t(P) %*% M)
  d <- sign(det(s$u %*% t(s$v)))
  s$u %*% diag(c(1, 1, d)) %*% t(s$v)
}

gpa_mean <- function(curves, iters = 20) {   # list of k x 3, arc-length resampled
  ctr <- function(P) sweep(P, 2, colMeans(P))
  X <- lapply(curves, ctr)
  M <- X[[1]]
  for (it in 1:iters) {
    X <- lapply(X, function(P) P %*% kabsch_rot(P, M))
    M2 <- Reduce(`+`, X) / length(X)
    if (max(abs(M2 - M)) < 1e-10) { M <- M2; break }
    M <- M2
  }
  list(mean = M, aligned = X)
}

# self-test: a rotated copy must align back to ~zero deviation
.st <- local({
  P <- cbind(sin(seq(0, 1, length.out = 40)), seq(0, 1, length.out = 40)^2, 0)
  a <- 0.7; R <- rbind(c(cos(a), -sin(a), 0), c(sin(a), cos(a), 0), c(0, 0, 1))
  Q <- sweep(P, 2, colMeans(P)) %*% R + 5
  g <- gpa_mean(list(P, Q))
  sqrt(mean(rowSums((g$aligned[[1]] - g$aligned[[2]])^2)))
})
stopifnot(.st < 1e-8)

# deviation of each curve from the group mean form, arc-length normalised
casi_deviations <- function(curves, k = 50) {
  rs  <- lapply(curves, resample_curve, k = k)
  g   <- gpa_mean(rs)
  sapply(seq_along(g$aligned), function(i)
    sqrt(mean(rowSums((g$aligned[[i]] - g$mean)^2))) / arclen(g$mean))
}

casi_index <- function(dev) median(dev)          # scalar layer (per curve type)

## ---- synthetic rim-curve family -------------------------------------------

# One specimen: circular arc radius r, arc span degrees, radial deformation
# amplitude A (per-specimen phase), plus measurement noise.
make_rim <- function(r = 90, span = 80, A = 0, noise = 0.2, npts = 120,
                     retention = 1) {
  th0 <- runif(1, -pi, pi)                       # random arc position on vessel
  half <- span / 2 * pi / 180 * retention
  th  <- seq(-half, half, length.out = round(npts * retention)) + th0
  ph  <- runif(1, 0, 2 * pi)
  rr  <- r + A * sin(3 * th + ph) + rnorm(length(th), 0, noise)
  cbind(rr * cos(th), rr * sin(th), 60 + rnorm(length(th), 0, noise))
}

## ---- M3-lite: validity (monotone response to deformation) ------------------

amps <- c(0, 0.5, 1, 2, 4, 8)
m3 <- sapply(amps, function(A) {
  grp <- replicate(30, make_rim(A = A), simplify = FALSE)
  casi_index(casi_deviations(grp))
})
cat("M3-lite  amplitude -> CASI:\n")
print(round(setNames(m3, paste0("A=", amps)), 5))
mono <- all(diff(m3) > 0)
cat("monotone increasing:", mono, "\n\n")

## ---- M4-lite: fragment robustness (truncation) -----------------------------

rets <- c(1, 0.9, 0.7, 0.5, 0.3)
m4 <- sapply(rets, function(f) {
  grp <- replicate(30, make_rim(A = 2, retention = f), simplify = FALSE)
  casi_index(casi_deviations(grp))
})
cat("M4-lite  retention -> CASI (A=2 group):\n")
print(round(setNames(m4, paste0(rets * 100, "%")), 5))
drift <- max(abs(m4 - m4[1])) / m4[1]
cat("max relative drift vs full curve:", round(100 * drift, 1), "%\n\n")

## ---- discriminability: two groups, bootstrap CI ----------------------------

gA <- replicate(30, make_rim(A = 1), simplify = FALSE)   # standardised workshop
gB <- replicate(30, make_rim(A = 4), simplify = FALSE)   # loose production
iA <- casi_index(casi_deviations(gA)); iB <- casi_index(casi_deviations(gB))
boot <- function(grp, n = 200) {
  d <- casi_deviations(grp)
  replicate(n, median(sample(d, length(d), replace = TRUE)))
}
qA <- quantile(boot(gA), c(.025, .975)); qB <- quantile(boot(gB), c(.025, .975))
cat("group A (A=1): CASI", round(iA, 5), " 95% CI [", round(qA[1], 5), ",", round(qA[2], 5), "]\n")
cat("group B (A=4): CASI", round(iB, 5), " 95% CI [", round(qB[1], 5), ",", round(qB[2], 5), "]\n")
sep <- qA[2] < qB[1]
cat("CIs separated:", sep, "\n")

out <- list(date = "2026-08-13",
            m3_amplitudes = amps, m3_casi = m3, m3_monotone = mono,
            m4_retention = rets, m4_casi = m4, m4_max_rel_drift = drift,
            groupA_casi = iA, groupA_ci = unname(qA),
            groupB_casi = iB, groupB_ci = unname(qB), ci_separated = sep)
write_json(out, "code/casi_synthetic_results.json", digits = 6, auto_unbox = TRUE)
cat("\nresults written to code/casi_synthetic_results.json\n")
ok <- mono && sep && drift < 0.5
cat(if (ok) "CASI PROTOTYPE CHECKS PASSED\n" else "CASI PROTOTYPE CHECKS FAILED\n")
quit(status = if (ok) 0 else 1)
