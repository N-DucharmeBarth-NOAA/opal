# Checks that the BLAS and LAPACK libraries R uses give correct results (#274).
# On some hosted runners (Intel Xeon 6973P-C), the kernels Ubuntu 22.04's
# OpenBLAS 0.3.20 selects there factorise positive definite matrices as
# indefinite and multiply wrongly when threaded, which makes TMB's inner
# Newton fail. Exits with status 2 if a check fails (an R error exits with
# 1). Base R only: it runs before renv restores.
# The same checks, matrices and tolerances as opal's .opal_blas_faulty(): change
# both together (tests/testthat/test-blas-check.R compares them, #284).
# A non-finite result (NaN, NA) is a fault too, not an error of the script.
bad <- function(error, tol) !isTRUE(error <= tol)
# The BLAS and LAPACK results to check: a matrix product, a cross product plus
# the identity, and its Cholesky factor (NULL if chol() fails).
blas_results <- function(a, b) {
  s <- crossprod(a) + diag(ncol(a))
  list(ab = a %*% b, s = s, r = tryCatch(chol(s), error = function(e) NULL))
}
blas_faults <- function(results = blas_results) {
  faults <- character()
  for (n in c(40L, 120L)) {
    i <- seq_len(n * n)
    a <- matrix(sin(i * 0.7) + cos(i * 0.31), n)
    b <- matrix(cos(i * 0.53) - sin(i * 0.17), n)
    # References without BLAS: element-wise products and sums.
    ab <- vapply(seq_len(n), function(j) colSums(t(a) * b[, j]), numeric(n))
    ss <- vapply(seq_len(n), function(j) colSums(a * a[, j]), numeric(n)) + diag(n)
    tol <- 1e-8 * max(abs(ss))
    out <- results(a, b)
    if (bad(max(abs(out$ab - ab)), 1e-8 * max(abs(ab)))) faults <- c(faults, paste0("gemm n=", n))
    if (bad(max(abs(out$s - ss)), tol)) faults <- c(faults, paste0("syrk n=", n))
    if (is.null(out$r) || bad(max(abs(crossprod(out$r) - ss)), tol)) {
      faults <- c(faults, paste0("chol n=", n))
    }
  }
  faults
}
# Sourced by a test, only the functions are defined.
if (sys.nframe() == 0L) {
  faults <- blas_faults()
  libraries <- paste0("BLAS ", extSoftVersion()[["BLAS"]], ", LAPACK ", La_library())
  if (length(faults)) {
    cat("BLAS check failed (", paste(faults, collapse = ", "), "; ", libraries, ")\n", sep = "")
    quit(status = 2)
  }
  cat("BLAS check passed (", libraries, ")\n", sep = "")
}
