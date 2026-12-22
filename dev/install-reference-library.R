# Install opal 0.2.1 (tag v0.2.1), the reference of the equality tests (#307),
# in its own library. Run from the repository root:
#
#   Rscript dev/install-reference-library.R [library]
#
# Without an argument the library is the one the tests look for by default
# (reference_default_library()); a library elsewhere is named to the tests with
# OPAL_REFERENCE_LIBRARY. The commit comes from this clone when it is here, else
# from the upstream repository. No tag or branch is created, and the working
# tree and the installed opal are not touched.
source("tests/testthat/helper-benchmark.R")
source("tests/testthat/helper-reference.R")

# Stops when opal in `library` cannot be loaded, e.g. after an interrupted
# installation: its DESCRIPTION alone does not show that.
check_library_loads <- function(library) {
  problem <- benchmark_child_process(function(library) {
    tryCatch({
      loadNamespace("opal", lib.loc = library)
      NULL
    }, error = conditionMessage)
  }, list(normalizePath(library)))
  if (!is.null(problem)) {
    stop("opal 0.2.1 in ", library, " cannot be loaded (", problem, "). Delete the folder ",
         file.path(library, "opal"), " and run this script again.", call. = FALSE)
  }
}

install_reference_library <- function(library = reference_default_library(),
                                      url = "https://github.com/N-DucharmeBarth-NOAA/opal.git") {
  if (!requireNamespace("callr", quietly = TRUE)) {
    stop("The callr package is not installed; restore the project's packages first ",
         "(Rscript .github/scripts/setup-r-env.R).", call. = FALSE)
  }
  if (is.null(reference_library_problem(library))) {
    check_library_loads(library)
    message("opal 0.2.1 is already installed in ", library)
    return(invisible(library))
  }
  installed <- file.path(library, "opal")
  if (dir.exists(installed) && !identical(library, reference_default_library())) {
    stop(library, " holds another opal (", reference_library_problem(library),
         "); name an empty folder.", call. = FALSE)
  }
  run <- function(command, args) {
    status <- system2(command, args)
    if (status != 0L) stop(command, " failed: ", paste(args, collapse = " "), call. = FALSE)
  }
  sha <- reference_sha()
  scratch <- tempfile("opal-reference-")
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  repository <- "."
  here <- suppressWarnings(system2("git", c("cat-file", "-e", shQuote(paste0(sha, "^{commit}"))),
                                   stdout = FALSE, stderr = FALSE))
  if (here != 0L) {
    # Into a repository of its own, so this clone gains no objects.
    repository <- file.path(scratch, "git")
    message("Fetching ", sha, " from ", url)
    run("git", c("init", "-q", shQuote(repository)))
    run("git", c("-C", shQuote(repository), "fetch", "-q", "--depth", "1", "--no-tags",
                 shQuote(url), sha))
  }
  archive <- file.path(scratch, "opal.tar")
  run("git", c("-C", shQuote(repository), "archive", "--format=tar", "-o", shQuote(archive), sha))
  package <- file.path(scratch, "opal")
  dir.create(package)
  utils::untar(archive, exdir = package)
  # How the tests recognise the tagged commit, whatever the version says.
  cat("RemoteSha: ", sha, "\n", sep = "", file = file.path(package, "DESCRIPTION"),
      append = TRUE)
  dir.create(library, recursive = TRUE, showWarnings = FALSE)
  reference_install_package(package, library)
  problem <- reference_library_problem(library)
  if (!is.null(problem)) stop("The installed library is not usable: ", problem, call. = FALSE)
  check_library_loads(library)
  message("Installed opal 0.2.1 in ", library)
  invisible(library)
}

if (sys.nframe() == 0L) {
  arguments <- commandArgs(trailingOnly = TRUE)
  if (length(arguments)) install_reference_library(arguments[[1L]]) else
    install_reference_library()
}
