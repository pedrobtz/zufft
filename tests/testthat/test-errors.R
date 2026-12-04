# The status codes and conditions of design §9, and the C glue's own error
# branches.

test_that("every status maps to its design §9 class (#95)", {
  want <- c(
    "zufft_invalid_argument", # 1 EINVAL
    "zufft_invalid_argument", # 2 ESHAPE
    "zufft_length_error", # 3 EOVERFLOW
    "zufft_engine_error", # 4 ENOMEM
    "zufft_thread_error", # 5 ETHREAD
    "zufft_engine_error", # 6 EENGINE
    "zufft_internal_error", # 7 EINTERNAL
    "zufft_internal_error" # anything else
  )
  for (s in seq_along(want)) {
    cnd <- tryCatch(zff_signal_status(s, "m"), error = identity)
    expect_identical(
      class(cnd),
      c(want[[s]], "zufft_error", "error", "condition"),
      label = paste("status", s)
    )
    expect_identical(conditionMessage(cnd), "m")
  }
})

test_that("the C glue refuses inconsistent arguments as internal errors (#95)", {
  x <- c(1, 2, 3, 4)
  z <- complex(real = x)
  call_fft <- function(x, kind = 0L, dims = 4, axes = 0L, n = 4) {
    .Call(zff_fft_call, x, kind, dims, axes, n, TRUE, 0L, 1L)
  }
  expect_identical(call_fft(z), fft_c2c(z)) # the arguments below differ by one
  # more axes than dimensions, no axes, and one length per axis
  expect_error(
    call_fft(z, axes = 0:1, n = c(4, 4)),
    class = "zufft_internal_error"
  )
  expect_error(
    call_fft(z, axes = integer(0), n = numeric(0)),
    class = "zufft_internal_error"
  )
  expect_error(call_fft(z, n = c(4, 4)), class = "zufft_internal_error")
  expect_error(call_fft(z, dims = numeric(0)), class = "zufft_internal_error")
  # an unknown kind
  expect_error(call_fft(z, kind = 9L), class = "zufft_internal_error")
  call_r2r <- function(x, dims = 4, axes = 0L, n = 4) {
    .Call(zff_r2r_call, x, 0L, dims, axes, n, 2L, 0L, FALSE, 1L)
  }
  expect_identical(call_r2r(x), fft_dct(x))
  expect_error(call_r2r(z), class = "zufft_internal_error")
  expect_error(
    call_r2r(x, axes = 0:1, n = c(4, 4)),
    class = "zufft_internal_error"
  )
  expect_error(call_r2r(x, n = c(4, 4)), class = "zufft_internal_error")
  # The Stage 2 spike hook takes a complex vector only (its R wrapper
  # coerces, so call it directly).
  expect_error(.Call(zff_scratch_c2c_call, x, TRUE), "complex vector expected")
  # Not reached from R, deliberately: zff_scratch_c2c's shim failure
  # (zufft.c, a dense 1-D layout fails only when memory runs out, which
  # alloc-failure.yaml covers) and zff_stress's failure (a thread that
  # cannot start; portability.yaml's stress jobs run that loop).
})
