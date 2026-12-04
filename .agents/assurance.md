# Assurance

How this package meets the shared `assurance.md` rules. CI checks this
file (r-actions `assurance.yml`), so keep the headings and table
columns as they are.

- **Statuses:** a cell is a fact, `gap #<issue>` or `n/a: <reason>`.
- **Kinds:** delete the ones that do not apply.
- **Tables:** delete a table only when no kind requires it. Delete the
  example rows.

## Kinds

`compiled` `spec` `lifecycle`

Evidence: compiled code in src/ (with the vendored ducc0 FFT subset);
the DFT, DCT and DST of types 1 to 4 with SciPy's definitions, norms and
fast-length rules (design 5.4, 6); a process-wide thread pool, entry gate
and ducc0 plan cache that outlive every call and are guarded against fork
and unload (design 6.5), though no object is returned to R. zufft parses no
bytes it did not produce, so it is not an untrusted-input package; the
layouts compiled consumers pass through the C table are fuzzed anyway.

## Required checks

`Where` names the workflow file under `.github/workflows/` that runs the
check. Add `(own)` when that workflow is the package's own rather than a
call to r-actions.

| Check         | Status | Where              |
| ------------- | ------ | ------------------ |
| sanitizers    | done   | native-checks.yaml |
| valgrind      | done   | native-checks.yaml |
| rchk          | done   | native-checks.yaml |
| gctorture     | done   | native-checks.yaml |
| analyzers     | done   | native-checks.yaml |
| alloc-failure | done   | alloc-failure.yaml |
| mutation      | done   | mutation.yaml      |
| fuzz          | done   | fuzz.yaml          |
| fuzz-reach    | n/a: not `untrusted-input`; one harness, its reach read from the fuzz run | |

## Boundaries

One row per boundary the package crosses. An oracle knows the answer:

- a conformance suite or test vectors;
- a reference implementation;
- a round trip;
- equivalent inputs compared;
- the bytes the other side received.

"No crash" is not an oracle.

<!-- markdownlint-disable MD013 -->
| Boundary                                 | Oracle                                                                 | Carried by                                              |
| ---------------------------------------- | ---------------------------------------------------------------------- | ------------------------------------------------------- |
| complex DFT (`fft_c2c()`)                | `scipy.fft` fixtures                                                   | tests/testthat/test-scipy.R                             |
| complex DFT (`fft_c2c()`)                | O(n²) defining sum (n ≤ 64), `stats::fft()`, `stats::mvfft()`          | tests/testthat/test-fft.R                               |
| complex DFT (`fft_c2c()`)                | fftwtools, when installed                                              | tests/testthat/test-fftwtools.R                         |
| real DFT (`fft_r2c()`, `fft_c2r()`)      | `scipy.fft` fixtures, defining sum, fftwtools                          | tests/testthat/test-scipy.R, test-fft.R, test-fftwtools.R |
| DCT and DST types 1–4                    | defining sums, `scipy.fft` fixtures, orthogonality of the ortho matrices | tests/testthat/test-r2r.R, test-scipy.R               |
| transform identities                     | linearity, shift theorem, convolution, Parseval                        | tests/testthat/test-identities.R                        |
| fast lengths, frequencies, shifts        | SciPy's `next_fast_len`, `fftfreq`, `rfftfreq`, `fftshift` definitions | tests/testthat/test-helpers.R                           |
| `fft_stats()`, `mvfft_stats()`           | `stats::fft()`, `stats::mvfft()` and their help-page examples          | tests/testthat/test-stats.R                             |
| C table (`inst/include/zufft.h`), dense  | consumer package results against `fft_c2c()` and round trips           | tests/testthat/test-api.R                               |
| C table, strided and offset layouts      | same transform on a dense copy; long-double direct sums for every member | tools/ctest/ctest_table.cpp (build-flags.yaml, own), tools/fuzz/fuzz_layout.cpp |
| C table f32 members (`c2c_f`, `r2c_f`, `c2r_f`) | zufft's double transform of float-exact input at single precision's tolerance; round trips; long-double direct sums | tests/testthat/test-api-f32.R, tools/ctest/ctest_table.cpp |
| copying complex path (`ZFF_COMPLEX_MARSHAL`) | the whole suite, same oracles                                      | portability.yaml (own)                                  |
<!-- markdownlint-enable MD013 -->

## Objects

One row per object that outlives the call that made it. "Sequences" is
the test of its out-of-order use (abort then read, use after end, use
after free). The guard columns name the test, or say why the guard
cannot apply.

<!-- markdownlint-disable MD013 -->
| Object                         | Sequences                                              | Fork                     | Unwind                                                          | Owner                                                              |
| ------------------------------ | ------------------------------------------------------ | ------------------------ | --------------------------------------------------------------- | ------------------------------------------------------------------ |
| thread pool (`zff_pool.cpp`)   | tests/testthat/test-pool.R (C-table failure then threaded calls; unload and reload with the pool alive, and the C table's default reset; unload by `dyn.unload()` without `.onUnload()`; a closed pipe's SIGPIPE with workers alive); fork during a concurrent C-table call: gap #77 | tests/testthat/test-pool.R (before and after the pool exists; 18 nested generations) | n/a: pool threads never call R and block every signal; errors return as status codes | `R_unload_zufft()` → `zff_pool_shutdown()`, registered so R runs it on every DLL unload (#75, #86); a child's copy is abandoned, never freed |
| entry gate (`call_gate`)       | tests/testthat/test-api.R (concurrent callers), test-pool.R (a failure while the gate is held, then threaded calls, #91) | tests/testthat/test-pool.R | RAII destructor, tests/testthat/test-pool.R (#91); the shim catches every exception before `zff_raise()` | n/a: static, holds no borrowed pointer                       |
| `message()` buffer (thread-local) | tests/testthat/test-api.R (set by a failure, cleared by a success, another thread's own); tools/ctest/ctest_table.cpp | n/a: per thread; the forking thread's copy is its own | n/a: a fixed `char` array, no R call | the zufft DLL, one per thread; a consumer copies it before its next call (design §7) |
| ducc0 plan cache               | tests/testthat/test-limits.R (12 lengths cycled twice through the 10-plan cache, three kinds, 1 and 2 threads); tools/ctest/ctest_table.cpp (the float caches, c2c_f and r2c_f) | n/a: only touched under the gate, which `atfork_prepare` takes | n/a: C++ only, no R call inside                 | n/a: ducc0's static cache, freed at unload                         |
<!-- markdownlint-enable MD013 -->

## Limits

One row per limit the package enforces. "Straddled by" is the test of
`limit - 1`, `limit` and `limit + 1` on every path that reaches it.

| Limit                                           | Unit                  | Straddled by |
| ----------------------------------------------- | --------------------- | ------------ |
| fast-length `n` ≤ 2^52                          | length                | tests/testthat/test-limits.R |
| `workers` ≤ `.Machine$integer.max`              | threads               | tests/testthat/test-limits.R |
| `workers` ≥ `-cores` (R refuses below; the C table runs one thread) | threads | tests/testthat/test-limits.R, tools/ctest/ctest_table.cpp |
| array size: `SIZE_MAX`, `R_XLEN_T_MAX`          | elements              | tests/testthat/test-limits.R (refused past the limit; the accepted side needs petabytes) |
| a view's reach ≤ `PTRDIFF_MAX`                  | bytes                 | tools/ctest/ctest_table.cpp (1-d and 2-d, dense and strided, per element size: at the limit refused only for overlapping, past it for overflow) |
| abandoned pools after fork, 16 kept             | pools                 | tests/testthat/test-pool.R (18 nested generations) |
| `message()` buffer, 511 characters              | characters            | tools/ctest/ctest_table.cpp |
| ducc0 plan cache, 10 plans                      | plans                 | tests/testthat/test-limits.R |
