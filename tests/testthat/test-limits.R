# Each limit straddled at limit - 1, limit and limit + 1 on every route that
# reaches it (shared assurance rules; .agents/assurance.md, Limits).

test_that("fast lengths straddle 2^52 on both helpers and both kinds (#64)", {
  for (real in c(FALSE, TRUE)) {
    primes <- if (real) c(2, 3, 5) else c(2, 3, 5, 7, 11)
    s <- smooth_numbers(primes, 2^52)
    below <- max(s[s <= 2^52 - 1])
    expect_identical(fft_next_len(2^52 - 1, real = real), 2^52)
    expect_identical(fft_next_len(2^52, real = real), 2^52)
    expect_error(
      fft_next_len(2^52 + 1, real = real),
      class = "zufft_invalid_argument"
    )
    expect_identical(fft_prev_len(2^52 - 1, real = real), below)
    expect_identical(fft_prev_len(2^52, real = real), 2^52)
    expect_error(
      fft_prev_len(2^52 + 1, real = real),
      class = "zufft_invalid_argument"
    )
  }
})

test_that("workers straddles the integer range on every route (#65)", {
  im <- .Machine$integer.max
  withr::local_envvar(`_R_CHECK_LIMIT_CORES_` = "false")
  cores <- zufft_state$cores
  x <- c(1, 2, 4, 8)
  want <- fft_c2c(x)
  # A transform's workers: any positive whole number, capped at the cores.
  for (w in c(im - 1, im, im + 1)) {
    expect_identical(resolve_workers(w), as.integer(cores))
    expect_identical(fft_c2c(x, workers = w), want)
  }
  # Negative counts back from the cores: fewer than one thread is an error.
  for (w in -c(im - 1, im, im + 1)) {
    expect_error(fft_c2c(x, workers = w), class = "zufft_invalid_argument")
  }
  # The stored default is an int: |n| <= integer.max, nothing beyond.
  old <- fft_workers()
  withr::defer(fft_workers(old))
  for (w in c(im - 1, im)) {
    fft_workers(w)
    expect_identical(fft_workers(), as.integer(w))
  }
  fft_workers(old)
  for (w in c(im + 1, -(im - 1), -im, -(im + 1))) {
    expect_error(fft_workers(w), class = "zufft_invalid_argument")
    expect_error(with_fft_workers(w, 1), class = "zufft_invalid_argument")
    expect_identical(fft_workers(), old)
  }
  # The C table's nthreads is an int already; it resolves like R.
  for (w in c(im - 1L, im, -(im - 1L), -im)) {
    expect_identical(
      .Call(zff_resolve_call, w),
      as.integer(max(1, min(cores, if (w < 0) cores + 1 + w else w)))
    )
  }
})

test_that("negative workers straddle -cores on every route (#96)", {
  withr::local_envvar(`_R_CHECK_LIMIT_CORES_` = "false")
  cores <- zufft_state$cores
  x <- c(1, 2, 4, 8)
  want <- fft_c2c(x)
  old <- fft_workers()
  withr::defer(fft_workers(old))
  # -cores is one thread on every route.
  expect_identical(resolve_workers(-cores), 1L)
  expect_identical(fft_c2c(x, workers = -cores), want)
  fft_workers(-cores)
  expect_identical(fft_workers(), as.integer(-cores))
  expect_identical(fft_c2c(x), want)
  fft_workers(old)
  # Below it, R refuses at once; the C table runs one thread (design §7).
  for (w in -(cores + 1:2)) {
    expect_error(resolve_workers(w), class = "zufft_invalid_argument")
    expect_error(fft_c2c(x, workers = w), class = "zufft_invalid_argument")
    expect_error(fft_workers(w), class = "zufft_invalid_argument")
    expect_identical(fft_workers(), old)
    expect_identical(.Call(zff_resolve_call, as.integer(w)), 1L)
  }
  expect_identical(.Call(zff_resolve_call, as.integer(-cores)), 1L)
})

test_that("results past R's vector length limit are refused, before allocating (#66)", {
  # 2^52 elements is R_XLEN_T_MAX; 2^52 and below pass the guard and go to
  # R's allocator, which is not tried here (64 PB; sanitizers abort on it).
  for (n in c(2^52 + 1, 2^52 + 2, 2^53)) {
    expect_error(fft_c2c(1, n = n), class = "zufft_length_error")
    expect_error(fft_c2r(1 + 0i, n = n), class = "zufft_length_error")
    expect_error(fft_dct(1, n = n), class = "zufft_length_error")
  }
  # r2c's output is n / 2 + 1: only n = 2^53 passes it; 2^53 - 2 does not
  # reach the guard's limit (2^52 output elements), so it is not tried.
  expect_error(fft_r2c(1, n = 2^53), class = "zufft_length_error")
  # Two axes whose product is just past the limit, and one whose product
  # overflows size_t.
  m <- matrix(1, 1, 1)
  expect_error(
    fft_c2c(m, n = c(2^26, 2^26 + 1)),
    class = "zufft_length_error"
  )
  expect_error(fft_c2c(m, n = c(2^32, 2^32)), class = "zufft_length_error")
  expect_error(fft_c2c(m, n = c(2^40, 2^40)), class = "zufft_length_error")
})

test_that("plans evicted from ducc0's ten-entry cache come back right (#62)", {
  withr::local_seed(620)
  # 12 distinct lengths cycled twice: the cache holds 10 plans per kind, so
  # every visit after the first ten reuses an evicted slot.
  lens <- c(7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
  xs <- lapply(lens, random_complex)
  rs <- lapply(lens, rnorm)
  expect_fft_batch(
    for (round in 1:2) {
      for (k in seq_along(lens)) {
        for (w in 1:2) {
          expect_fft_equal(
            fft_c2c(xs[[k]], workers = w),
            dft_direct(xs[[k]]),
            label = paste("c2c", lens[k], round, w)
          )
          expect_fft_equal(
            fft_r2c(rs[[k]], workers = w),
            dft_direct(rs[[k]])[seq_len(lens[k] %/% 2 + 1)],
            label = paste("r2c", lens[k], round, w)
          )
          expect_fft_equal(
            fft_dct(rs[[k]], workers = w),
            r2r_direct(rs[[k]], "dct", 2),
            label = paste("dct", lens[k], round, w)
          )
        }
      }
    }
  )
})
