# Changelog

## zufft (development version)

## zufft 0.2.0

CRAN release: 2026-12-09

### New features

- The C table in `inst/include/zufft.h` gains single-precision members,
  `c2c_f()`, `r2c_f()` and `c2r_f()`, for consumers whose data are
  `float` ([\#31](https://github.com/pedrobtz/zufft/issues/31)). They
  are appended, so consumers built against 0.1.0 are unaffected;
  `ZUFFT_HAS(api, c2c_f)` tells a consumer whether the loaded zufft has
  them, and `zufft_api_get()` now accepts a 0.1.0 table. Their results
  repeat for a given `nthreads` but, unlike the double members’, may
  differ in the last bit between thread counts
  ([\#89](https://github.com/pedrobtz/zufft/issues/89)).

### Bug fixes

- Transforming an empty axis other than the first with `n` no longer
  crashes R ([\#69](https://github.com/pedrobtz/zufft/issues/69)).
- [`fft_stats()`](https://pedrobtz.github.io/zufft/reference/fft_stats.md)
  and
  [`mvfft_stats()`](https://pedrobtz.github.io/zufft/reference/fft_stats.md)
  accept `Date`, `POSIXct` and `difftime` input as
  [`stats::fft()`](https://rdrr.io/r/stats/fft.html) does, and read
  `inverse` as it does, a list included
  ([\#70](https://github.com/pedrobtz/zufft/issues/70)).
- Arrays of more than 64 dimensions transform, instead of failing with
  an internal error
  ([\#71](https://github.com/pedrobtz/zufft/issues/71)).
- The C table reads `_R_CHECK_LIMIT_CORES_` case-insensitively, as the R
  functions do ([\#72](https://github.com/pedrobtz/zufft/issues/72)).
- Unloading zufft now joins its worker threads: `R_unload_zufft()` was
  never called, so on Windows reloading the package with live workers
  could crash R ([\#75](https://github.com/pedrobtz/zufft/issues/75)).
- Running out of memory while the thread pool grows now raises the same
  `zufft_engine_error` (“out of memory”) as any other allocation
  failure, instead of a `zufft_thread_error`
  ([\#80](https://github.com/pedrobtz/zufft/issues/80)).
- [`fft_stats()`](https://pedrobtz.github.io/zufft/reference/fft_stats.md)
  and
  [`mvfft_stats()`](https://pedrobtz.github.io/zufft/reference/fft_stats.md)
  read a factor `inverse` by its integer code, as
  [`stats::fft()`](https://rdrr.io/r/stats/fft.html) does, rather than
  by its label ([\#85](https://github.com/pedrobtz/zufft/issues/85)).
- The worker threads are joined however the DLL is unloaded, including
  [`pkgload::unload()`](https://pkgload.r-lib.org/reference/unload.html)’s
  fallback while another package imports zufft
  ([\#86](https://github.com/pedrobtz/zufft/issues/86)).
- After zufft is unloaded and loaded again, the C table’s `nthreads = 0`
  follows
  [`fft_workers()`](https://pedrobtz.github.io/zufft/reference/fft_workers.md)
  again instead of keeping the value set before
  ([\#88](https://github.com/pedrobtz/zufft/issues/88)).
- A process that used several threads no longer hangs at exit when its
  output pipe closes: the worker threads block signals, so R’s handlers
  never run on them
  ([\#90](https://github.com/pedrobtz/zufft/issues/90)).
- [`fft_workers()`](https://pedrobtz.github.io/zufft/reference/fft_workers.md)
  refuses a negative count that leaves fewer than one thread when it is
  set, instead of making every later transform fail
  ([\#96](https://github.com/pedrobtz/zufft/issues/96)).

## zufft 0.1.0

CRAN release: 2026-10-22

First release.

- [`fft_c2c()`](https://pedrobtz.github.io/zufft/reference/fft_c2c.md),
  [`fft_r2c()`](https://pedrobtz.github.io/zufft/reference/fft_c2c.md)
  and
  [`fft_c2r()`](https://pedrobtz.github.io/zufft/reference/fft_c2c.md)
  compute complex, real-to-complex and complex-to-real discrete Fourier
  transforms over any axes of an array, with SciPy’s crop-or-pad `n` and
  `norm = "backward"`, `"ortho"`, `"forward"` or `"none"` (the
  unnormalised convention of fftwtools and
  [`stats::fft()`](https://rdrr.io/r/stats/fft.html)).
- With `axes = NULL`,
  [`fft_r2c()`](https://pedrobtz.github.io/zufft/reference/fft_c2c.md)
  and
  [`fft_c2r()`](https://pedrobtz.github.io/zufft/reference/fft_c2c.md)
  halve the first dimension, the contiguous one in R, as fftwtools’ 2-D
  and 3-D real transforms do; give `axes` explicitly to halve the last
  axis listed, as SciPy does.
- Results are bit-identical whatever the number of threads:
  `zufft_info()$fp_contract` is `"off"` for every build that cannot fuse
  multiply-adds, which includes all of CRAN’s.
- [`fft_dct()`](https://pedrobtz.github.io/zufft/reference/fft_dct.md)
  and
  [`fft_dst()`](https://pedrobtz.github.io/zufft/reference/fft_dct.md)
  compute discrete cosine and sine transforms of types 1 to 4 and their
  inverses over any axes, with SciPy’s definitions, `norm` and
  `orthogonalize`.
- [`fft_next_len()`](https://pedrobtz.github.io/zufft/reference/fft_next_len.md)
  and
  [`fft_prev_len()`](https://pedrobtz.github.io/zufft/reference/fft_next_len.md)
  find fast transform lengths;
  [`fft_freq()`](https://pedrobtz.github.io/zufft/reference/fft_freq.md),
  [`fft_rfreq()`](https://pedrobtz.github.io/zufft/reference/fft_freq.md),
  [`fft_shift()`](https://pedrobtz.github.io/zufft/reference/fft_shift.md)
  and
  [`fft_ishift()`](https://pedrobtz.github.io/zufft/reference/fft_shift.md)
  are SciPy’s frequency and shift helpers.
- [`fft_stats()`](https://pedrobtz.github.io/zufft/reference/fft_stats.md)
  and
  [`mvfft_stats()`](https://pedrobtz.github.io/zufft/reference/fft_stats.md)
  are drop-in replacements for
  [`stats::fft()`](https://rdrr.io/r/stats/fft.html) and
  [`stats::mvfft()`](https://rdrr.io/r/stats/fft.html).
- `workers` runs a transform on several threads, through zufft’s own
  lazy thread pool;
  [`fft_workers()`](https://pedrobtz.github.io/zufft/reference/fft_workers.md),
  [`with_fft_workers()`](https://pedrobtz.github.io/zufft/reference/fft_workers.md)
  and
  [`local_fft_workers()`](https://pedrobtz.github.io/zufft/reference/fft_workers.md)
  set the default. Results do not depend on the number of threads, and
  forked children
  ([`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html))
  are safe.
- A registered C table and the header `inst/include/zufft.h` let other
  packages call the transforms from C with `LinkingTo: zufft`, from any
  thread.
- Setting the environment variable `ZUFFT_CXXFLAGS` (for example to
  `"-march=native"`) before installing from source builds zufft for the
  local CPU on Linux and macOS; see the README.
- [`vignette("migrating-from-fftwtools")`](https://pedrobtz.github.io/zufft/articles/migrating-from-fftwtools.md)
  maps every fftwtools function to zufft; an article covers `scipy.fft`
  users.
- Bundles the BSD-licensed FFT subset of ducc0 (the files and commit
  SciPy vendors) and compiles it.
- [`zufft_info()`](https://pedrobtz.github.io/zufft/reference/zufft_info.md)
  reports the vendored ducc0 and SciPy commits, the SIMD backend and
  width, fused multiply-add support, the threading mode and the complex
  path.
