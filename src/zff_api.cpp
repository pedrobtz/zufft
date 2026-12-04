/* The registered C table of inst/include/zufft.h (design §7).
 *
 * Each member converts the public layout to the shim's, resolves the thread
 * request, and calls the same shim function the R glue uses, so the two
 * paths cannot drift. Nothing here calls R. */
#include <algorithm>
#include <cctype>
#include <cstddef>
#include <cstdlib>
#include <cstring>

#include "zff_shim.h"
#define ZUFFT_NO_R
#include "zufft.h"

void zff_set_message(const char *msg) noexcept;

static_assert(ZUFFT_OK == ZFF_OK && ZUFFT_EINVAL == ZFF_EINVAL &&
                  ZUFFT_ESHAPE == ZFF_ESHAPE && ZUFFT_EOVERFLOW == ZFF_EOVERFLOW &&
                  ZUFFT_ENOMEM == ZFF_ENOMEM && ZUFFT_ETHREAD == ZFF_ETHREAD &&
                  ZUFFT_EENGINE == ZFF_EENGINE && ZUFFT_EINTERNAL == ZFF_EINTERNAL,
              "zufft.h and zff_shim.h disagree on status codes");

namespace {

zff_layout convert(const zufft_layout *l) {
  zff_layout out = {0, nullptr, nullptr};
  if (l) out = {l->ndim, l->shape, l->stride};
  return out;
}

/* _R_CHECK_LIMIT_CORES_ set to anything but "false" in any case, as
 * limit_cores() in R/workers.R reads it (#72). */
bool limit_cores() {
  const char *lim = std::getenv("_R_CHECK_LIMIT_CORES_");
  if (!lim || !*lim) return false;
  static const char f[] = "false";
  for (std::size_t i = 0;; ++i) {
    const char c = char(std::tolower(static_cast<unsigned char>(lim[i])));
    if (c != f[i]) return true;
    if (c == '\0') return false;
  }
}

/* nthreads as in design §6.5: 0 is the session default from fft_workers(),
 * -k is all available cores but k - 1; capped at the cores and at 2 when
 * _R_CHECK_LIMIT_CORES_ is set. A count below -cores is one thread, where
 * resolve_workers() in R fails: a compiled consumer cannot know the cores
 * of the machine it runs on (#96). */
int resolve(int nthreads) {
  int n = nthreads == 0 ? zff_default_workers() : nthreads;
  const int cores = int(std::min<size_t>(zff_hardware_threads(), 1 << 20));
  if (n < 0) n = std::max(1, cores + 1 + n);
  n = std::min(n, cores);
  if (limit_cores()) n = std::min(n, 2);
  return std::max(n, 1);
}

int api_c2c(const zufft_layout *lin, const double *in, const zufft_layout *lout,
            double *out, int naxes, const int *axes, int forward, double fct,
            int nthreads) {
  const zff_layout a = convert(lin), b = convert(lout);
  return zff_c2c(lin ? &a : nullptr, in, lout ? &b : nullptr, out, naxes, axes,
                 forward, fct, resolve(nthreads));
}

int api_r2c(const zufft_layout *lin, const double *in, const zufft_layout *lout,
            double *out, int naxes, const int *axes, int forward, double fct,
            int nthreads) {
  const zff_layout a = convert(lin), b = convert(lout);
  return zff_r2c(lin ? &a : nullptr, in, lout ? &b : nullptr, out, naxes, axes,
                 forward, fct, resolve(nthreads));
}

int api_c2r(const zufft_layout *lin, const double *in, const zufft_layout *lout,
            double *out, int naxes, const int *axes, int forward, double fct,
            int nthreads) {
  const zff_layout a = convert(lin), b = convert(lout);
  return zff_c2r(lin ? &a : nullptr, in, lout ? &b : nullptr, out, naxes, axes,
                 forward, fct, resolve(nthreads));
}

int api_dct(const zufft_layout *lin, const double *in, const zufft_layout *lout,
            double *out, int naxes, const int *axes, int type, double fct,
            int ortho, int nthreads) {
  const zff_layout a = convert(lin), b = convert(lout);
  return zff_dct(lin ? &a : nullptr, in, lout ? &b : nullptr, out, naxes, axes,
                 type, fct, ortho, resolve(nthreads));
}

int api_dst(const zufft_layout *lin, const double *in, const zufft_layout *lout,
            double *out, int naxes, const int *axes, int type, double fct,
            int ortho, int nthreads) {
  const zff_layout a = convert(lin), b = convert(lout);
  return zff_dst(lin ? &a : nullptr, in, lout ? &b : nullptr, out, naxes, axes,
                 type, fct, ortho, resolve(nthreads));
}

int api_c2c_f(const zufft_layout *lin, const float *in, const zufft_layout *lout,
              float *out, int naxes, const int *axes, int forward, double fct,
              int nthreads) {
  const zff_layout a = convert(lin), b = convert(lout);
  return zff_c2c_f(lin ? &a : nullptr, in, lout ? &b : nullptr, out, naxes, axes,
                   forward, fct, resolve(nthreads));
}

int api_r2c_f(const zufft_layout *lin, const float *in, const zufft_layout *lout,
              float *out, int naxes, const int *axes, int forward, double fct,
              int nthreads) {
  const zff_layout a = convert(lin), b = convert(lout);
  return zff_r2c_f(lin ? &a : nullptr, in, lout ? &b : nullptr, out, naxes, axes,
                   forward, fct, resolve(nthreads));
}

int api_c2r_f(const zufft_layout *lin, const float *in, const zufft_layout *lout,
              float *out, int naxes, const int *axes, int forward, double fct,
              int nthreads) {
  const zff_layout a = convert(lin), b = convert(lout);
  return zff_c2r_f(lin ? &a : nullptr, in, lout ? &b : nullptr, out, naxes, axes,
                   forward, fct, resolve(nthreads));
}

size_t api_good_size(size_t n, int real) {
  if (n == 0 || n > (size_t(1) << 52)) return 0;
  return zff_good_size(n, real);
}

const zufft_api table = {
    sizeof(zufft_api), ZUFFT_ABI_VERSION, 0u,
    api_c2c,           api_r2c,           api_c2r, api_dct, api_dst,
    api_good_size,     zff_message,
    api_c2c_f,         api_r2c_f,         api_c2r_f,
};

/* Append-only (design §7): the f32 members start where 0.1.0's table
 * ended, so a 0.1.0 consumer sees the same layout. */
static_assert(offsetof(zufft_api, c2c_f) == ZUFFT_API_V1_SIZE,
              "the f32 members must follow the 0.1.0 table");

}  // namespace

/* Test hook: the thread count the table resolves for `nthreads`, so tests
 * can compare it with resolve_workers() in R (#72). */
extern "C" int zff_api_resolve(int nthreads) { return resolve(nthreads); }

/* Registered as "zufft_api_v1" with R_RegisterCCallable (zufft.c). */
extern "C" const zufft_api *zff_api_v1(void) { return &table; }
