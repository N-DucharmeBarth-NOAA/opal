# Run from the repository root; .Rprofile bootstraps renv on a fresh checkout.
download_with_renv <- function(url, destfile, quiet, mode, headers) {
  override <- getOption("renv.download.override")
  options(renv.download.override = NULL)
  on.exit(options(renv.download.override = override), add = TRUE)
  # Re-enter the normal downloader so renv adds authentication/custom headers.
  # The override hook runs before renv adds those headers.
  getFromNamespace("download", "renv")(url = url, destfile = destfile,
                                      quiet = quiet, headers = headers)
  0L
}

locked_github_downloader <- function(records, download = utils::download.file,
                                     fallback = download_with_renv) {
  archives <- list()
  for (record in records) {
    if (!identical(record$Source, "GitHub") || is.null(record$RemoteSha) ||
        (!is.null(record$RemoteHost) && record$RemoteHost != "api.github.com"))
      next
    repository <- paste(record$RemoteUsername, record$RemoteRepo, sep = "/")
    api <- sprintf("https://api.github.com/repos/%s/tarball/%s",
                   repository, record$RemoteSha)
    archives[[api]] <- sprintf("https://codeload.github.com/%s/tar.gz/%s",
                               repository, record$RemoteSha)
  }

  function(url, destfile, quiet = FALSE, mode = "wb", headers = NULL) {
    archive <- archives[[url]]
    if (!is.null(archive)) {
      # Codespaces tokens can be repo-scoped, and anonymous API requests are
      # rate-limited. Public commit archives need neither API access nor a PAT.
      # Never forward authentication headers to the alternate endpoint.
      status <- tryCatch(
        suppressWarnings(download(archive, destfile, quiet = quiet, mode = mode)),
        error = function(e) 1L
      )
      if (identical(status, 0L))
        return(status)
    }
    # Keep the original URL/headers for private archives and other downloads.
    fallback(url, destfile, quiet = quiet, mode = mode, headers = headers)
  }
}

setup_r_env <- function() {
  timed <- function(label, code) {
    message("\n== ", label, " ==")
    start <- proc.time()[["elapsed"]]
    on.exit(message(sprintf("== %s: %.1f seconds ==", label,
                            proc.time()[["elapsed"]] - start)))
    force(code)
  }

  timed("Bootstrap locked renv", {
    if (!requireNamespace("renv", quietly = TRUE))
      source("renv/activate.R")
    lock <- renv::lockfile_read("renv.lock")
    version <- lock$Packages$renv$Version
    stopifnot(length(version) == 1L, nzchar(version))
    if (as.character(utils::packageVersion("renv")) != version) {
      renv::install(paste0("renv@", version), prompt = FALSE)
      # A loaded namespace cannot be replaced safely. Restart with the newly
      # installed renv, without re-running the older activate.R bootstrap.
      status <- system2(file.path(R.home("bin"), "Rscript"),
                        c("--vanilla", ".github/scripts/setup-r-env.R",
                          commandArgs(trailingOnly = TRUE)),
                        env = paste0("R_LIBS=", shQuote(paste(.libPaths(),
                                                           collapse = .Platform$path.sep))))
      quit(status = status)
    }
    renv::load(project = getwd())
    if (tolower(Sys.getenv("RENV_CONFIG_PAK_ENABLED", "FALSE")) %in%
        c("true", "t", "1")) {
      renv::restore(packages = "pak", prompt = FALSE)
    }
  })

  phases <- c("restore", "matrix", "verify")
  phase <- commandArgs(trailingOnly = TRUE)
  if (!length(phase)) {
    # The old workflow used separate R sessions. Preserve that isolation:
    # restoring/rebuilding a package cannot replace an already loaded DLL.
    for (phase in phases) {
      status <- system2(file.path(R.home("bin"), "Rscript"),
                        c("--vanilla", ".github/scripts/setup-r-env.R", phase),
                        env = paste0("R_LIBS=", shQuote(paste(.libPaths(),
                                                           collapse = .Platform$path.sep))))
      if (status != 0L)
        quit(status = status)
    }
    return(invisible())
  }
  stopifnot(length(phase) == 1L, phase %in% phases)

  if (phase == "restore") timed("Restore locked packages", {
    if (identical(Sys.getenv("CODESPACES"), "true")) {
      previous <- getOption("renv.download.override")
      options(renv.download.override = locked_github_downloader(
        lock$Packages,
        fallback = if (is.function(previous)) previous else download_with_renv
      ))
      on.exit(options(renv.download.override = previous), add = TRUE)
    }
    renv::restore(lockfile = "renv.lock", prompt = FALSE)
  })

  if (phase == "matrix") timed("Align native matrix dependencies with R 4.6", {
    # Matrix 1.7-1 in the R 4.5 lockfile predates the R 4.6 C-API changes.
    # Its sparse Cholesky path can segfault on R 4.6. Keep the locked R 4.5
    # job, but use an explicit compatible Matrix on newer R, and rebuild
    # its native consumers against the installed headers.
    if (getRversion() >= "4.6.0") {
      renv::install("Matrix@1.7-6", prompt = FALSE)
      renv::rebuild(c("TMB", "RTMB"), recursive = FALSE,
                    type = "source", prompt = FALSE)
    }
  })

  if (phase == "verify") timed("Verify environment", {
    a <- Matrix::sparseMatrix(i = c(1L, 2L), j = c(1L, 2L),
                             x = c(2, 3), symmetric = TRUE)
    factor <- Matrix::Cholesky(a, LDL = FALSE, super = FALSE)
    stopifnot(isTRUE(all.equal(as.numeric(Matrix::solve(factor, c(2, 3))),
                              c(1, 1))))
    required <- c("TMB", "RTMB", "RTMBdist", "SparseNUTS")
    stopifnot(all(vapply(required, requireNamespace, logical(1), quietly = TRUE)))
    message("R ", getRversion(), "; renv ", utils::packageVersion("renv"),
            "; TMB ", utils::packageVersion("TMB"),
            "; RTMB ", utils::packageVersion("RTMB"),
            "; Matrix ", utils::packageVersion("Matrix"))
  })
}

if (sys.nframe() == 0L)
  setup_r_env()
