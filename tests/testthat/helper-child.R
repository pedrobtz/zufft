# Runs R code in a fresh Rscript with the installed zufft first on the
# library path, for state a session cannot reset: the thread pool, an
# unload, a hang. The library goes in through .libPaths() in the script,
# because system2() ignores `env` on Windows (#93).

# The library holding the installed zufft. Skips only when zufft is loaded
# from source (devtools), where the child would find no copy or an older
# one; every other failure is the child's and is reported by the test.
child_lib <- function() {
  inc <- system.file("include", "zufft.h", package = "zufft")
  if (!nzchar(inc) || grepl("/inst/include/zufft.h$", inc)) {
    testthat::skip(
      "zufft is loaded from source; the child needs an installed copy"
    )
  }
  dirname(system.file(package = "zufft"))
}

# Returns the child's combined output and its exit status (124 when it ran
# past `timeout` seconds). With `pipe`, POSIX only, stdout and stderr go
# through that shell command, as in `Rscript s.R 2>&1 | head -1`.
run_child <- function(lines, timeout = 120, pipe = NULL) {
  lib <- child_lib()
  script <- tempfile(fileext = ".R")
  on.exit(unlink(script), add = TRUE)
  writeLines(
    c(sprintf(".libPaths(c(%s, .libPaths()))", deparse(lib)), lines),
    script
  )
  rscript <- file.path(R.home("bin"), "Rscript")
  out <- if (is.null(pipe)) {
    suppressWarnings(system2(
      rscript,
      shQuote(script),
      stdout = TRUE,
      stderr = TRUE,
      timeout = timeout
    ))
  } else {
    cmd <- paste(shQuote(rscript), shQuote(script), "2>&1 |", pipe)
    suppressWarnings(system2(
      "sh",
      c("-c", shQuote(cmd)),
      stdout = TRUE,
      stderr = TRUE,
      timeout = timeout
    ))
  }
  status <- attr(out, "status")
  list(
    out = as.character(out),
    status = if (is.null(status)) 0L else as.integer(status)
  )
}

# The last line of a child's output, after checking it exited cleanly.
child_result <- function(r) {
  testthat::expect_identical(r$status, 0L, info = paste(r$out, collapse = "\n"))
  utils::tail(r$out, 1)
}
