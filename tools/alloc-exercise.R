# The workload r-actions' alloc-failure.yml runs once per injected
# allocation failure (#58): each transform family, through the paths that
# allocate (zero-padding copies, the thread pool, ducc0's plans and
# scratch), checked against stats::fft() so that a failure absorbed into a
# wrong result is caught, not only a crash.
library(zufft)
set.seed(58)
x <- rnorm(60)
m <- matrix(rnorm(48 * 20), 48)
z <- complex(real = rnorm(30), imaginary = rnorm(30))
ok <- function(a, b) {
  if (max(Mod(a - b)) > 1e-9 * max(1, Mod(b))) stop("wrong result")
}
ok(fft_c2c(z), stats::fft(z))
ok(fft_c2c(x, n = 64), stats::fft(c(x, numeric(4))))
ok(fft_r2c(m, axes = 1)[1:25, ], stats::mvfft(m)[1:25, ])
ok(fft_c2r(fft_r2c(x), n = 60), x)
ok(fft_c2c(m, axes = 1, workers = 2), stats::mvfft(m))
ok(fft_dct(fft_dct(x), inverse = TRUE), x)
ok(fft_dst(fft_dst(m, axes = 2), inverse = TRUE, axes = 2), m)
ok(fft_stats(m), stats::fft(m))
cat("alloc-exercise ok\n")
