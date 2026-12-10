# Conditional group tests, binary / survival traits: Phi_cond = Phi - VarMatAdjCond must be the full
# (symmetric) m x m Schur complement. Releases before this fix subtracted only diag(VarMatAdjCond), which
# recycles down the columns and makes Phi_cond asymmetric (NaN p-values in some regions).
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "helpers.R"))
suppressMessages(library(SAIGE))
get_Phi_cond <- SAIGE:::get_Phi_cond
set.seed(11)
for (m in c(2, 5, 12)) for (k in c(1, 2, 3)) {
  n <- 400; X <- matrix(rnorm(n * (m + k)), n)
  W <- X[, 1:m]; C <- X[, m + 1:k, drop = FALSE]
  Phi <- crossprod(W) / n                                   # kernel matrix of the region variants (PSD)
  P12 <- crossprod(W, C) / n; P22 <- crossprod(C) / n       # cross / conditioning-variant blocks
  adjCondTemp <- P12 %*% solve(P22)
  VarMatAdjCond <- adjCondTemp %*% t(P12)
  Pc <- get_Phi_cond(Phi, VarMatAdjCond)
  dense <- Phi - P12 %*% solve(P22, t(P12))                 # independent dense Schur complement
  tag <- sprintf("m=%d, k=%d", m, k)
  expect(paste("symmetric,", tag), max(abs(Pc - t(Pc))) < 1e-12)
  expect(paste("equals dense Schur complement,", tag), max(abs(Pc - dense)) < 1e-10)
  expect(paste("positive semi-definite,", tag), min(eigen(Pc, symmetric = TRUE, only.values = TRUE)$values) > -1e-10)
  old <- Phi - diag(VarMatAdjCond)                          # the previous (wrong) formula
  if (m > 1) expect(paste("old formula was asymmetric,", tag), max(abs(old - t(old))) > 1e-6)
}
finish()
