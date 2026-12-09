test_that("Codespaces downloads locked GitHub commits without forwarding credentials", {
  script <- testthat::test_path("..", "..", ".github", "scripts", "setup-r-env.R")
  skip_if_not(file.exists(script), "Development setup is not included in package builds")
  setup <- new.env(parent = globalenv())
  sys.source(script, envir = setup)
  record <- list(Source = "GitHub", RemoteUsername = "fixture",
                 RemoteRepo = "package", RemoteSha = "locked-commit")
  api <- "https://api.github.com/repos/fixture/package/tarball/locked-commit"
  archive <- "https://codeload.github.com/fixture/package/tar.gz/locked-commit"
  calls <- list()
  status <- 0L
  download <- function(url, destfile, quiet, mode, headers = NULL) {
    calls[[length(calls) + 1L]] <<- list(url = url, headers = headers)
    if (identical(url, archive)) status else 0L
  }
  downloader <- setup$locked_github_downloader(list(record), download, download)
  headers <- c(Authorization = "test-only-placeholder")

  expect_identical(downloader(api, tempfile(), headers = headers), 0L)
  expect_identical(calls, list(list(url = archive, headers = NULL)))

  calls <- list()
  status <- 1L
  expect_identical(downloader(api, tempfile(), headers = headers), 0L)
  expect_identical(calls, list(list(url = archive, headers = NULL),
                               list(url = api, headers = headers)))

  calls <- list()
  other <- "https://example.org/source.tar.gz"
  downloader(other, tempfile(), headers = headers)
  expect_identical(calls, list(list(url = other, headers = headers)))

  calls <- list()
  enterprise <- modifyList(record, list(RemoteHost = "github.example.org"))
  setup$locked_github_downloader(list(enterprise), download, download)(api, tempfile())
  expect_identical(calls, list(list(url = api, headers = NULL)))
})

test_that("API fallback uses normal renv headers without recursively invoking the hook", {
  script <- testthat::test_path("..", "..", ".github", "scripts", "setup-r-env.R")
  skip_if_not(file.exists(script), "Development setup is not included in package builds")
  setup <- new.env(parent = globalenv())
  sys.source(script, envir = setup)
  override <- function(...) stop("Recursive override")
  withr::local_options(list(renv.download.override = override))
  setup$getFromNamespace <- function(name, namespace) {
    expect_identical(name, "download")
    expect_identical(namespace, "renv")
    function(url, destfile, quiet, headers) {
      expect_null(getOption("renv.download.override"))
      expect_identical(url, "https://api.github.com/example")
    }
  }
  expect_identical(setup$download_with_renv("https://api.github.com/example",
                                           tempfile(), TRUE, "wb", NULL), 0L)
  expect_identical(getOption("renv.download.override"), override)

  setup$getFromNamespace <- function(...) function(...) stop("Download failed")
  expect_error(setup$download_with_renv("https://api.github.com/example",
                                       tempfile(), TRUE, "wb", NULL), "Download failed")
  expect_identical(getOption("renv.download.override"), override)
})

test_that("child sessions inherit R_LIBS from the parent instead of system2(env=)", {
  script <- testthat::test_path("..", "..", ".github", "scripts", "setup-r-env.R")
  skip_if_not(file.exists(script), "Development setup is not included in package builds")
  setup <- new.env(parent = globalenv())
  sys.source(script, envir = setup)
  expected <- paste(.libPaths(), collapse = .Platform$path.sep)
  call <- NULL
  setup$system2 <- function(command, args, ...) {
    call <<- list(args = args, extra = names(list(...)), libs = Sys.getenv("R_LIBS"))
    0L
  }

  withr::local_envvar(R_LIBS = "sentinel")
  expect_identical(setup$run_child("verify"), 0L)
  expect_identical(call$args, c("--vanilla", ".github/scripts/setup-r-env.R", "verify"))
  expect_null(call$extra)
  expect_identical(call$libs, expected)
  expect_identical(Sys.getenv("R_LIBS"), "sentinel")

  withr::local_envvar(R_LIBS = NA)
  setup$run_child("restore")
  expect_identical(call$libs, expected)
  expect_identical(Sys.getenv("R_LIBS", unset = NA), NA_character_)
})
