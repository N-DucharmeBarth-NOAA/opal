# Checks that the BLAS and LAPACK libraries R uses give correct results (#274).
# On some hosted runners (Intel Xeon 6973P-C), the kernels Ubuntu 22.04's
# OpenBLAS 0.3.20 selects there factorise positive definite matrices as
# indefinite and multiply wrongly when threaded, which makes TMB's inner
# Newton fail. Exits with status 2 if a check fails (an R error exits with
# 1). Base R only: it runs before renv restores.
# The same checks are opal's .opal_blas_faulty().
# A non-finite result (NaN, NA) is a fault too, not an error of the script.
bad <- function(error, tol) !isTRUE(error <= tol)
faults <- character()
for (n in c(40L, 120L)) {
  i <- seq_len(n * n)
  a <- matrix(sin(i * 0.7) + cos(i * 0.31), n)
  b <- matrix(cos(i * 0.53) - sin(i * 0.17), n)
  s <- crossprod(a) + diag(n)
  # References without BLAS: element-wise products and sums.
  ab <- vapply(seq_len(n), function(j) colSums(t(a) * b[, j]), numeric(n))
  ss <- vapply(seq_len(n), function(j) colSums(a * a[, j]), numeric(n)) + diag(n)
  tol <- 1e-8 * max(abs(ss))
  if (bad(max(abs(a %*% b - ab)), 1e-8 * max(abs(ab)))) faults <- c(faults, paste0("gemm n=", n))
  if (bad(max(abs(s - ss)), tol)) faults <- c(faults, paste0("syrk n=", n))
  r <- tryCatch(chol(s), error = function(e) NULL)
  if (is.null(r) || bad(max(abs(crossprod(r) - ss)), tol)) faults <- c(faults, paste0("chol n=", n))
}
libraries <- paste0("BLAS ", extSoftVersion()[["BLAS"]], ", LAPACK ", La_library())
if (length(faults)) {
  cat("BLAS check failed (", paste(faults, collapse = ", "), "; ", libraries, ")\n", sep = "")
  quit(status = 2)
}
cat("BLAS check passed (", libraries, ")\n", sep = "")
