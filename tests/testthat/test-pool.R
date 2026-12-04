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

test_that("requests never resolve beyond two cores under check", {
  withr::local_envvar(`_R_CHECK_LIMIT_CORES_` = "TRUE")
  expect_lte(resolve_workers(-1), 2L)
  expect_lte(resolve_workers(64), 2L)
})

test_that("a session starts no thread until asked, then as many as asked (#92, #93)", {
  # In a fresh process, because other tests in this session use threads.
  r <- run_child(c(
    "suppressMessages(library(zufft))",
    "m <- matrix(rnorm(256 * 256), 256)",
    "x <- fft_c2c(m, axes = 1)",
    "p1 <- zufft_info()$pool_size",
    "x <- fft_c2c(m, axes = 1, workers = 2)",
    "p2 <- zufft_info()$pool_size",
    "x <- fft_c2c(m, axes = 1, workers = 2)",
    "p3 <- zufft_info()$pool_size",
    "cat(p1, p2, p3, zufft_info()$hardware_threads, sep = ',')"
  ))
  res <- as.numeric(strsplit(child_result(r), ",")[[1]])
  # One thread is the caller; two is the caller and exactly one worker.
  two <- min(2, res[4])
  expect_identical(res[1:3], c(1, two, two))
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

test_that("forks nested past the 16 abandoned pools still transform (#100)", {
  # Each child abandons the pool it inherits and keeps it in a 16-slot
  # list; generation 17 and later find the list full and only drop it.
  skip_on_os("windows")
  skip_on_cran()
  skip_if(
    grepl("vgpreload", Sys.getenv("LD_PRELOAD")),
    "running under valgrind"
  )
  r <- run_child(
    c(
      "set.seed(615)",
      "m <- matrix(rnorm(256 * 64), 256)",
      "want <- zufft::fft_c2c(m, axes = 1)",
      "gen <- function(depth) {",
      "  ok <- isTRUE(all.equal(zufft::fft_c2c(m, axes = 1, workers = 2),",
      "    want, tolerance = 1e-12))",
      "  if (depth == 0) return(ok)",
      "  job <- parallel::mcparallel(gen(depth - 1))",
      "  ok && isTRUE(parallel::mccollect(job)[[1]])",
      "}",
      "cat(gen(18))"
    ),
    timeout = 120
  )
  expect_identical(child_result(r), "TRUE")
})

test_that("many short threaded calls complete", {
  withr::local_seed(73)
  m <- matrix(rnorm(256 * 128), 256)
  want <- fft_c2c(m, axes = 1)
  # The long version is portability.yaml's pool stress job (#94).
  ok <- TRUE
  for (i in seq_len(50)) {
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
  expect_true(zc$concurrent(2, 5))
  expect_threads_equal(fft_c2c(m, axes = 1, workers = 2), want)
})

test_that("unloading and reloading with the pool alive keeps transforms right (#61, #75, #88)", {
  skip_on_cran()
  skip_if(
    grepl("vgpreload", Sys.getenv("LD_PRELOAD")),
    "running under valgrind"
  )
  r <- run_child(c(
    "set.seed(612)",
    "m <- matrix(rnorm(256 * 64), 256)",
    "want <- zufft::fft_c2c(m, axes = 1)",
    "zufft::fft_workers(4)",
    "a <- zufft::fft_c2c(m, axes = 1)", # pool alive
    "unloadNamespace('zufft')", # R_unload_zufft: shutdown
    "p1 <- zufft::zufft_info()$pool_size", # reloaded: fresh
    # the C table's default is the R default again, not the 4 set before
    "d1 <- .Call(zufft:::zff_resolve_call, 0L)",
    "b <- zufft::fft_c2c(m, axes = 1, workers = 2)",
    "unloadNamespace('zufft')",
    "p2 <- zufft::zufft_info()$pool_size",
    "c <- zufft::fft_c2c(m, axes = 1, workers = 2)",
    "dlls <- names(getLoadedDLLs())",
    "unloadNamespace('zufft')",
    "eq <- function(x) isTRUE(all.equal(x, want, tolerance = 1e-12))",
    "cat(eq(a), eq(b), eq(c), p1 == 1, d1 == 1, p2 == 1, 'zufft' %in% dlls,",
    "    !'zufft' %in% names(getLoadedDLLs()), sep = ',')"
  ))
  expect_identical(
    child_result(r),
    "TRUE,TRUE,TRUE,TRUE,TRUE,TRUE,TRUE,TRUE"
  )
})

test_that("unloading the DLL without .onUnload() joins the pool too (#86)", {
  # pkgload::unload() falls back to this when unloadNamespace() fails, for
  # example while another package imports zufft: it drops the namespace and
  # calls dyn.unload(), so .onUnload() never runs. R still calls the
  # registered R_unload_zufft(). On POSIX the shared object stays mapped
  # (it is pinned), so a pool left alive would still be there on reload; on
  # Windows it is really unloaded, and live workers would crash R.
  skip_on_cran()
  skip_if(
    grepl("vgpreload", Sys.getenv("LD_PRELOAD")),
    "running under valgrind"
  )
  r <- run_child(c(
    "set.seed(613)",
    "m <- matrix(rnorm(256 * 64), 256)",
    "want <- zufft::fft_c2c(m, axes = 1)",
    "a <- zufft::fft_c2c(m, axes = 1, workers = 2)",
    # as pkgload's fallback: unregister_namespace(), then unload_dll()
    "path <- getLoadedDLLs()[['zufft']][['path']]",
    ".Internal(unregisterNamespace('zufft'))",
    "dyn.unload(path)",
    "libs <- .dynLibs()",
    ".dynLibs(libs[vapply(libs, function(l) l[['name']] != 'zufft', NA)])",
    "p <- zufft::zufft_info()$pool_size",
    "b <- zufft::fft_c2c(m, axes = 1, workers = 2)",
    "eq <- function(x) isTRUE(all.equal(x, want, tolerance = 1e-12))",
    "cat(eq(a), p == 1, eq(b), sep = ',')"
  ))
  expect_identical(child_result(r), "TRUE,TRUE,TRUE")
})

test_that("a failure while the entry gate is held releases it (#91)", {
  # In a child with a timeout: a gate left locked deadlocks the next call.
  r <- run_child(
    c(
      "set.seed(614)",
      "m <- matrix(rnorm(256 * 64), 256)",
      "want <- zufft::fft_c2c(m, axes = 1)",
      "cls <- function(e) class(e)[1]",
      "e1 <- tryCatch(.Call(zufft:::zff_gate_probe_call, 2L), error = cls)",
      "a <- zufft::fft_c2c(m, axes = 1, workers = 2)",
      "e2 <- tryCatch(.Call(zufft:::zff_gate_probe_call, 1L), error = cls)",
      "b <- zufft::fft_c2c(m, axes = 1, workers = 2)",
      "eq <- function(x) isTRUE(all.equal(x, want, tolerance = 1e-12))",
      "cat(e1, e2, eq(a), eq(b), sep = ',')"
    ),
    timeout = 60
  )
  expect_identical(
    child_result(r),
    "zufft_engine_error,zufft_engine_error,TRUE,TRUE"
  )
})

test_that("a signal never runs on a pool worker, so exit does not hang (#90)", {
  # A closed pipe: R's SIGPIPE handler calls R. On a worker it deadlocked
  # and the exit hook then waited for that worker forever.
  skip_on_os("windows")
  skip_on_cran()
  skip_if(
    grepl("vgpreload", Sys.getenv("LD_PRELOAD")),
    "running under valgrind"
  )
  for (i in 1:3) {
    r <- run_child(
      c(
        "m <- matrix(rnorm(256 * 256), 256)",
        "x <- zufft::fft_c2c(m, axes = 1, workers = 4)",
        "for (i in 1:200) cat(i, '\\n')"
      ),
      timeout = 60,
      pipe = "head -1"
    )
    expect_false(r$status == 124L, label = "the child timed out")
  }
})

test_that("a failed allocation while the pool grows is out of memory, not a thread error (#80)", {
  expect_null(.Call(zff_pool_probe_call, 0L))
  # bad_alloc: the same condition as every other allocation failure
  expect_error(.Call(zff_pool_probe_call, 4L), class = "zufft_engine_error")
  # a thread that could not start, or anything else, stays a thread error
  expect_error(.Call(zff_pool_probe_call, 5L), class = "zufft_thread_error")
  expect_error(.Call(zff_pool_probe_call, 7L), class = "zufft_thread_error")
})
