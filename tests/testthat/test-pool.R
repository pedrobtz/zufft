# The thread pool (design §6.5).

test_that("results agree with one and several threads", {
  withr::local_seed(71)
  m <- matrix(rnorm(512 * 256), 512)
  z <- matrix(random_complex(256 * 256), 256)
  a <- array(rnorm(64^3), c(64, 64, 64))
  expect_identical(
    fft_c2c(m, axes = 1, workers = 2),
    fft_c2c(m, axes = 1, workers = 1)
  )
  expect_threads_equal(fft_c2c(z, workers = 2), fft_c2c(z, workers = 1))
  expect_threads_equal(fft_r2c(m, workers = 2), fft_r2c(m, workers = 1))
  expect_threads_equal(
    fft_c2r(fft_r2c(m), n = dim(m), workers = 2),
    fft_c2r(fft_r2c(m), n = dim(m), workers = 1)
  )
  expect_identical(
    fft_dct(a, axes = c(1, 3), workers = 2),
    fft_dct(a, axes = c(1, 3), workers = 1)
  )
  expect_threads_equal(fft_dst(m, 4, workers = 2), fft_dst(m, 4, workers = 1))
})

test_that("the pool grows to the request and never beyond two cores under check", {
  skip_if(zufft_info()$hardware_threads < 2)
  m <- matrix(rnorm(256 * 256), 256)
  invisible(fft_c2c(m, axes = 1, workers = 2))
  expect_gte(zufft_info()$pool_size, 2)
  withr::local_envvar(`_R_CHECK_LIMIT_CORES_` = "TRUE")
  expect_lte(resolve_workers(-1), 2L)
  expect_lte(resolve_workers(64), 2L)
})

test_that("a session that never asks for threads starts none", {
  # In a fresh process, because other tests in this session use threads.
  rscript <- file.path(R.home("bin"), "Rscript")
  libs <- paste(.libPaths(), collapse = .Platform$path.sep)
  code <- paste(
    "suppressMessages(library(zufft))",
    "x <- fft_c2c(matrix(rnorm(256 * 256), 256), axes = 1)",
    "cat(zufft_info()$pool_size)",
    sep = "; "
  )
  out <- suppressWarnings(system2(
    rscript,
    c("-e", shQuote(code)),
    stdout = TRUE,
    stderr = FALSE,
    env = paste0("R_LIBS=", libs)
  ))
  skip_if(
    length(out) == 0 || !grepl("^[0-9]+$", out[length(out)]),
    "zufft is not installed"
  )
  expect_identical(out[length(out)], "1")
})

test_that("forked children work before and after the pool exists", {
  skip_on_os("windows")
  skip_if_not_installed("parallel")
  # Under valgrind, forked children leave by _exit(), which skips static
  # destructors: ducc0's cached plans (aligned, so held by interior
  # pointers) and the thread state of the parent's workers then show as
  # lost in the children. That is the fork, not a leak (design §6.5).
  skip_if(
    grepl("vgpreload", Sys.getenv("LD_PRELOAD")),
    "running under valgrind"
  )
  withr::local_seed(72)
  m <- matrix(rnorm(256 * 256), 256)
  want <- fft_c2c(m, axes = 1, workers = 1)
  run <- function() {
    parallel::mclapply(
      1:2,
      function(i) fft_c2c(m, axes = 1, workers = 2),
      mc.cores = 2
    )
  }
  # The pool may not exist yet in this process: children build their own.
  for (r in run()) {
    expect_identical(r, want)
  }
  invisible(fft_c2c(m, axes = 1, workers = 2))
  # Now it does: children abandon the inherited one and rebuild.
  for (r in run()) {
    expect_identical(r, want)
  }
  # and the parent's pool still works after the forks
  expect_threads_equal(fft_c2c(m, axes = 1, workers = 2), want)
})

test_that("many short threaded calls complete", {
  withr::local_seed(73)
  m <- matrix(rnorm(256 * 128), 256)
  want <- fft_c2c(m, axes = 1)
  reps <- if (nzchar(Sys.getenv("ZUFFT_STRESS"))) 2000 else 50
  ok <- TRUE
  for (i in seq_len(reps)) {
    ok <- ok && identical(fft_c2c(m, axes = 1, workers = 2), want)
  }
  expect_true(ok)
})

test_that("a failed C-table call leaves the gate and pool usable (#61)", {
  zc <- local_consumer()
  withr::local_seed(611)
  m <- matrix(rnorm(256 * 64), 256)
  want <- fft_c2c(m, axes = 1, workers = 1)
  expect_threads_equal(fft_c2c(m, axes = 1, workers = 2), want)
  # every contract case past the first fails inside the table
  r <- zc$contract()
  expect_identical(r[["null_data"]], 1L)
  expect_threads_equal(fft_c2c(m, axes = 1, workers = 2), want)
  # the fixture has no consumer threads on Windows (zc_concurrent() is NA)
  if (.Platform$OS.type != "windows") {
    expect_true(zc$concurrent(2, 5))
  }
  expect_threads_equal(fft_c2c(m, axes = 1, workers = 2), want)
})

test_that("unloading and reloading with the pool alive keeps transforms right (#61)", {
  skip_on_cran()
  skip_on_os("windows")
  inc <- system.file("include", "zufft.h", package = "zufft")
  skip_if(
    !nzchar(inc) || grepl("/inst/include/zufft.h$", inc),
    "zufft is loaded from source; the child needs an installed copy"
  )
  lib <- dirname(system.file(package = "zufft"))
  skip_if(
    grepl("vgpreload", Sys.getenv("LD_PRELOAD")),
    "running under valgrind"
  )
  script <- withr::local_tempfile(fileext = ".R")
  writeLines(
    c(
      sprintf(".libPaths(c(%s, .libPaths()))", deparse(lib)),
      "set.seed(612)",
      "m <- matrix(rnorm(256 * 64), 256)",
      "want <- zufft::fft_c2c(m, axes = 1)",
      "a <- zufft::fft_c2c(m, axes = 1, workers = 2)", # pool alive
      "unloadNamespace('zufft')", # .onUnload: shutdown
      "p1 <- zufft::zufft_info()$pool_size", # reloaded: fresh
      "b <- zufft::fft_c2c(m, axes = 1, workers = 2)",
      "unloadNamespace('zufft')",
      "p2 <- zufft::zufft_info()$pool_size",
      "c <- zufft::fft_c2c(m, axes = 1, workers = 2)",
      "dlls <- names(getLoadedDLLs())",
      "unloadNamespace('zufft')",
      "cat(identical(a, want), identical(b, want), identical(c, want),",
      "    p1 == 1, p2 == 1, 'zufft' %in% dlls, !'zufft' %in% names(getLoadedDLLs()),",
      "    sep = ',')"
    ),
    script
  )
  out <- system2(
    file.path(R.home("bin"), "Rscript"),
    shQuote(script),
    stdout = TRUE,
    stderr = TRUE
  )
  expect_identical(tail(out, 1), "TRUE,TRUE,TRUE,TRUE,TRUE,TRUE,TRUE")
})

test_that("a failed allocation while the pool grows is out of memory, not a thread error (#80)", {
  expect_null(.Call(zff_pool_probe_call, 0L))
  # bad_alloc: the same condition as every other allocation failure
  expect_error(.Call(zff_pool_probe_call, 4L), class = "zufft_engine_error")
  # a thread that could not start, or anything else, stays a thread error
  expect_error(.Call(zff_pool_probe_call, 5L), class = "zufft_thread_error")
  expect_error(.Call(zff_pool_probe_call, 7L), class = "zufft_thread_error")
})
