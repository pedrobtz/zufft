# The C table's single-precision members (design §7, #31). The oracle is
# zufft's double transform of the same input, exactly representable in
# float, compared at single precision's tolerance.

test_that("c2c_f matches the double transform for every length up to 64 and beyond", {
  zc <- local_consumer()
  withr::local_seed(310)
  expect_true(all(zc$contract_f32()[c("has_f32", "has_v1")] == 1L))
  for (n in c(1:64, 97, 1000, 1024, 4099)) {
    z <- complex(real = random_f32(n), imaginary = random_f32(n))
    expect_fft_equal_f32(zc$f32("c2c", z, n, 0L), fft_c2c(z), N = n)
    expect_fft_equal_f32(
      zc$f32("c2c", z, n, 0L, forward = FALSE, fct = 1 / n),
      fft_c2c(z, inverse = TRUE, norm = "backward"),
      N = n
    )
  }
})

test_that("c2c_f transforms a subset of the axes of a 3-d array", {
  zc <- local_consumer()
  withr::local_seed(311)
  d <- c(6L, 5L, 7L)
  z <- array(
    complex(real = random_f32(prod(d)), imaginary = random_f32(prod(d))),
    d
  )
  got <- zc$f32("c2c", z, d, c(0L, 2L))
  expect_fft_equal_f32(got, fft_c2c(z, axes = c(1, 3)), N = 42)
  expect_identical(dim(got), d)
})

test_that("r2c_f and c2r_f match the double transforms and invert each other", {
  zc <- local_consumer()
  withr::local_seed(312)
  for (d in list(c(9L, 8L), c(10L, 7L), c(1L, 5L), c(16L, 1L))) {
    x <- matrix(random_f32(prod(d)), d[1])
    h <- c(d[1], d[2] %/% 2L + 1L)
    spec <- zc$f32("r2c", x, h, c(0L, 1L))
    want <- fft_r2c(x, axes = c(1, 2))
    expect_fft_equal_f32(spec, want, N = prod(d))
    expect_identical(dim(spec), h)
    back <- zc$f32(
      "c2r",
      want,
      d,
      c(0L, 1L),
      forward = FALSE,
      fct = 1 / prod(d)
    )
    expect_fft_equal_f32(back, x, N = prod(d))
    expect_fft_equal_f32(
      back,
      fft_c2r(want, n = d, axes = c(1, 2), norm = "backward"),
      N = prod(d)
    )
  }
})

test_that("f32 results repeat for a given nthreads and agree across them (#89)", {
  # Unlike the double members, f32 results may differ in the last bit
  # between thread counts: ducc0's float vector and scalar paths round
  # differently, and the count decides which lines take which (design §7).
  zc <- local_consumer()
  withr::local_seed(313)
  d <- c(37L, 1000L)
  z <- matrix(
    complex(real = random_f32(prod(d)), imaginary = random_f32(prod(d))),
    d[1]
  )
  x <- matrix(random_f32(256 * 64), 256)
  want_z <- fft_c2c(z, axes = 2)
  for (nt in 1:4) {
    # a strided axis: 37 lines, split unevenly over the threads
    a <- zc$f32("c2c", z, d, 1L, nthreads = nt)
    expect_identical(zc$f32("c2c", z, d, 1L, nthreads = nt), a)
    expect_fft_equal_f32(a, want_z, N = d[2])
    r <- zc$f32("r2c", x, c(256L, 33L), c(0L, 1L), nthreads = nt)
    expect_identical(
      zc$f32("r2c", x, c(256L, 33L), c(0L, 1L), nthreads = nt),
      r
    )
    expect_fft_equal_f32(r, fft_r2c(x, axes = c(1, 2)), N = 256 * 64)
  }
  # the four-step 1-D path
  n <- 131072L
  v <- complex(real = random_f32(n), imaginary = random_f32(n))
  want_v <- fft_c2c(v)
  for (nt in c(1L, 3L)) {
    expect_fft_equal_f32(zc$f32("c2c", v, n, 0L, nthreads = nt), want_v, N = n)
  }
})

test_that("the f32 members keep the table's contract", {
  zc <- local_consumer()
  r <- zc$contract_f32()
  expect_identical(r[["null_data"]], 1L)
  expect_identical(r[["shape_mismatch"]], 2L)
  expect_identical(r[["overlap_r2c"]], 1L)
  expect_identical(r[["overflow"]], 3L)
  expect_identical(r[["in_place_c2c"]], 1L)
  expect_identical(r[["message_set"]], 1L)
})
