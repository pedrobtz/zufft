// A C++ test of zufft's C table without R (design §7, §10): every member,
// checked against long-double direct sums, plus the contract's statuses
// and limits. It is the test binary r-actions' mutation.yml runs (#59), and
// its strided cases compare each view with the same transform on a dense
// copy (#60). Exits non-zero on the first failing group, after printing
// every failure. Built by tools/ctest/build.
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

#define ZUFFT_NO_R
#include "zufft.h"

extern "C" const zufft_api *zff_api_v1(void);

namespace {

using ld = long double;
using cld = std::complex<ld>;
const ld kPi = 3.141592653589793238462643383279502884L;

int failures = 0;

void check(bool ok, const char *what, long a = 0, long b = 0) {
  if (!ok) {
    ++failures;
    std::printf("FAIL %s (%ld, %ld)\n", what, a, b);
  }
}

// Design §10's criterion: 32 eps max(1, log2 N) max(1, max |expected|).
template <typename V>
bool close(const V &got, const std::vector<cld> &want, double eps) {
  ld mx = 1, err = 0;
  for (const auto &w : want) mx = std::max(mx, std::abs(w));
  for (std::size_t i = 0; i < want.size(); ++i) err = std::max(err, std::abs(cld(got[i]) - want[i]));
  const ld n = ld(want.size());
  return err <= 32 * eps * std::max<ld>(1, std::log2(n)) * mx;
}

std::vector<cld> dft(const std::vector<cld> &x, bool forward) {
  const std::size_t n = x.size();
  std::vector<cld> y(n);
  const ld s = forward ? -1 : 1;
  for (std::size_t k = 0; k < n; ++k)
    for (std::size_t j = 0; j < n; ++j) {
      const ld a = s * 2 * kPi * ld((k * j) % n) / ld(n);
      y[k] += x[j] * cld(std::cos(a), std::sin(a));
    }
  return y;
}

// SciPy's unnormalised DCT and DST, by direct summation.
std::vector<cld> r2r(const std::vector<ld> &x, bool dct, int type) {
  const std::size_t N = x.size();
  std::vector<cld> y(N);
  for (std::size_t k = 0; k < N; ++k) {
    ld v = 0;
    for (std::size_t n = 0; n < N; ++n) {
      const ld K = ld(k), M = ld(n), L = ld(N);
      if (dct) {
        switch (type) {
          case 1:
            v += (n == 0 || n == N - 1) ? x[n] * (n == 0 ? 1 : std::pow(-1.0L, K))
                                        : 2 * x[n] * std::cos(kPi * K * M / (L - 1));
            break;
          case 2: v += 2 * x[n] * std::cos(kPi * K * (2 * M + 1) / (2 * L)); break;
          case 3:
            v += n == 0 ? x[0] : 2 * x[n] * std::cos(kPi * (2 * K + 1) * M / (2 * L));
            break;
          default: v += 2 * x[n] * std::cos(kPi * (2 * K + 1) * (2 * M + 1) / (4 * L));
        }
      } else {
        switch (type) {
          case 1: v += 2 * x[n] * std::sin(kPi * (K + 1) * (M + 1) / (L + 1)); break;
          case 2: v += 2 * x[n] * std::sin(kPi * (K + 1) * (2 * M + 1) / (2 * L)); break;
          case 3:
            v += n == N - 1 ? std::pow(-1.0L, K) * x[n]
                            : 2 * x[n] * std::sin(kPi * (2 * K + 1) * (M + 1) / (2 * L));
            break;
          default: v += 2 * x[n] * std::sin(kPi * (2 * K + 1) * (2 * M + 1) / (4 * L));
        }
      }
    }
    y[k] = v;
  }
  return y;
}

// Deterministic values exactly representable in float.
ld value(std::size_t i, int salt) {
  return ld(int((i * 2654435761u + unsigned(salt) * 40503u) % 2001u) - 1000) / 256;
}

const int ax0 = 0;

void test_c2c(const zufft_api *api) {
  for (std::size_t n = 1; n <= 40; ++n) {
    std::vector<double> in(2 * n), out(2 * n);
    std::vector<float> inf(2 * n), outf(2 * n);
    std::vector<cld> x(n);
    for (std::size_t i = 0; i < n; ++i) {
      x[i] = cld(value(2 * i, 1), value(2 * i + 1, 1));
      in[2 * i] = inf[2 * i] = float(x[i].real());
      in[2 * i + 1] = inf[2 * i + 1] = float(x[i].imag());
    }
    zufft_layout l = {1, &n, nullptr};
    for (int fw = 0; fw <= 1; ++fw) {
      const auto want = dft(x, fw);
      check(api->c2c(&l, in.data(), &l, out.data(), 1, &ax0, fw, 1.0, 1) == ZUFFT_OK, "c2c status", long(n));
      std::vector<cld> got(n), gotf(n);
      for (std::size_t i = 0; i < n; ++i) got[i] = cld(out[2 * i], out[2 * i + 1]);
      check(close(got, want, 2.2e-16), "c2c value", long(n), fw);
      check(api->c2c_f(&l, inf.data(), &l, outf.data(), 1, &ax0, fw, 1.0, 1) == ZUFFT_OK, "c2c_f status", long(n));
      for (std::size_t i = 0; i < n; ++i) gotf[i] = cld(outf[2 * i], outf[2 * i + 1]);
      check(close(gotf, want, 1.2e-7), "c2c_f value", long(n), fw);
    }
    // fct scales the result; in place matches out of place
    std::vector<double> buf(in);
    check(api->c2c(&l, buf.data(), &l, buf.data(), 1, &ax0, 1, 0.5, 1) == ZUFFT_OK, "c2c in place", long(n));
    api->c2c(&l, in.data(), &l, out.data(), 1, &ax0, 1, 1.0, 1);
    for (std::size_t i = 0; i < 2 * n; ++i)
      check(std::fabs(buf[i] - 0.5 * out[i]) <= 1e-12 * (1 + std::fabs(out[i])), "c2c fct", long(n), long(i));
  }
}

void test_real(const zufft_api *api) {
  for (std::size_t n = 1; n <= 40; ++n) {
    const std::size_t h = n / 2 + 1;
    std::vector<double> in(n), spec(2 * h), back(n);
    std::vector<float> inf(n), specf(2 * h), backf(n);
    std::vector<cld> x(n);
    for (std::size_t i = 0; i < n; ++i) {
      x[i] = value(i, 2);
      in[i] = inf[i] = float(x[i].real());
    }
    auto want = dft(x, true);
    want.resize(h);
    zufft_layout lr = {1, &n, nullptr}, lh = {1, &h, nullptr};
    check(api->r2c(&lr, in.data(), &lh, spec.data(), 1, &ax0, 1, 1.0, 1) == ZUFFT_OK, "r2c status", long(n));
    check(api->r2c_f(&lr, inf.data(), &lh, specf.data(), 1, &ax0, 1, 1.0, 1) == ZUFFT_OK, "r2c_f status", long(n));
    std::vector<cld> got(h), gotf(h);
    for (std::size_t i = 0; i < h; ++i) {
      got[i] = cld(spec[2 * i], spec[2 * i + 1]);
      gotf[i] = cld(specf[2 * i], specf[2 * i + 1]);
    }
    check(close(got, want, 2.2e-16), "r2c value", long(n));
    check(close(gotf, want, 1.2e-7), "r2c_f value", long(n));
    const double fct = 1.0 / double(n);
    const std::vector<double> spec0(spec);
    check(api->c2r(&lh, spec.data(), &lr, back.data(), 1, &ax0, 0, fct, 1) == ZUFFT_OK, "c2r status", long(n));
    check(spec == spec0, "c2r keeps its input", long(n));
    check(api->c2r_f(&lh, specf.data(), &lr, backf.data(), 1, &ax0, 0, fct, 1) == ZUFFT_OK, "c2r_f status", long(n));
    std::vector<cld> x0(x.begin(), x.end());
    check(close(back, x0, 2.2e-16), "c2r round trip", long(n));
    check(close(backf, x0, 1.2e-7), "c2r_f round trip", long(n));
  }
}

void test_r2r(const zufft_api *api) {
  for (int dct = 0; dct <= 1; ++dct)
    for (int type = 1; type <= 4; ++type)
      for (std::size_t n = 2; n <= 24; ++n) {
        std::vector<double> in(n), out(n);
        std::vector<ld> x(n);
        for (std::size_t i = 0; i < n; ++i) x[i] = in[i] = double(value(i, 3 + type));
        zufft_layout l = {1, &n, nullptr};
        const int st = dct ? api->dct(&l, in.data(), &l, out.data(), 1, &ax0, type, 1.0, 0, 1)
                           : api->dst(&l, in.data(), &l, out.data(), 1, &ax0, type, 1.0, 0, 1);
        check(st == ZUFFT_OK, dct ? "dct status" : "dst status", type, long(n));
        check(close(out, r2r(x, dct, type), 2.2e-16), dct ? "dct value" : "dst value", type, long(n));
      }
}

// One axis: bit-identical, as each line is the same 1-d plan. Several axes:
// ducc0 picks its vectorised path by stride, so the rounding may differ by
// an ulp; then design §10's criterion (eps per precision) applies.
template <typename T>
bool same_view(const std::vector<T> &a, const std::vector<T> &b, int naxes, double eps) {
  if (naxes == 1) return a == b;
  std::vector<cld> want(b.begin(), b.end());
  return close(a, want, eps);
}

// A 3-d array viewed through padded strides must transform exactly as a
// dense copy of the same elements, for every axis subset (#60).
void test_strided(const zufft_api *api) {
  const std::size_t shp[3] = {5, 4, 6};
  const ptrdiff_t st[3] = {2, 13, 61}; /* complex pairs; gaps between rows */
  const std::size_t span = 1 + 4 * 2 + 3 * 13 + 5 * 61;
  std::vector<double> big(2 * span, 7.0), dense(2 * 120), o1(2 * 120), o2(2 * 120);
  std::vector<float> bigf(2 * span, 7.0f), densef(2 * 120), o1f(2 * 120), o2f(2 * 120);
  for (std::size_t k = 0; k < 6; ++k)
    for (std::size_t j = 0; j < 4; ++j)
      for (std::size_t i = 0; i < 5; ++i) {
        const std::size_t d = i + 5 * (j + 4 * k), s = i * 2 + j * 13 + k * 61;
        for (int c = 0; c < 2; ++c) {
          dense[2 * d + c] = big[2 * s + c] = double(value(2 * d + c, 9));
          densef[2 * d + c] = bigf[2 * s + c] = float(value(2 * d + c, 9));
        }
      }
  zufft_layout ls = {3, shp, st}, ld3 = {3, shp, nullptr};
  const int subsets[7][3] = {{0}, {1}, {2}, {0, 1}, {1, 2}, {0, 2}, {0, 1, 2}};
  const int sizes[7] = {1, 1, 1, 2, 2, 2, 3};
  for (int s = 0; s < 7; ++s) {
    check(api->c2c(&ls, big.data(), &ld3, o1.data(), sizes[s], subsets[s], 1, 1.0, 1) == ZUFFT_OK, "strided c2c", s);
    check(api->c2c(&ld3, dense.data(), &ld3, o2.data(), sizes[s], subsets[s], 1, 1.0, 1) == ZUFFT_OK, "dense c2c", s);
    check(same_view(o1, o2, sizes[s], 2.2e-16), "strided c2c equals dense", s);
    api->c2c_f(&ls, bigf.data(), &ld3, o1f.data(), sizes[s], subsets[s], 1, 1.0, 1);
    api->c2c_f(&ld3, densef.data(), &ld3, o2f.data(), sizes[s], subsets[s], 1, 1.0, 1);
    check(same_view(o1f, o2f, sizes[s], 1.2e-7), "strided c2c_f equals dense", s);
    // and to a strided output: read back through the same strides
    std::vector<double> obig(2 * span, -1.0);
    api->c2c(&ld3, dense.data(), &ls, obig.data(), sizes[s], subsets[s], 1, 1.0, 1);
    bool same = true;
    const double tol = sizes[s] == 1 ? 0 : 1e-12;
    for (std::size_t k = 0; k < 6; ++k)
      for (std::size_t j = 0; j < 4; ++j)
        for (std::size_t i = 0; i < 5; ++i) {
          const std::size_t d = i + 5 * (j + 4 * k), q = i * 2 + j * 13 + k * 61;
          same = same && std::fabs(obig[2 * q] - o2[2 * d]) <= tol &&
                 std::fabs(obig[2 * q + 1] - o2[2 * d + 1]) <= tol;
        }
    check(same, "strided output equals dense", s);
  }
  // Real input through strides: r2c over the last listed axis, both types.
  std::vector<double> rbig(span), rdense(120);
  for (std::size_t k = 0; k < 6; ++k)
    for (std::size_t j = 0; j < 4; ++j)
      for (std::size_t i = 0; i < 5; ++i)
        rdense[i + 5 * (j + 4 * k)] = rbig[i * 2 + j * 13 + k * 61] = double(value(i + 7 * j + 31 * k, 10));
  const std::size_t hs[3] = {5, 4, 4};
  zufft_layout lh = {3, hs, nullptr};
  std::vector<double> h1(2 * 80), h2(2 * 80);
  const int axes[2] = {0, 2};
  api->r2c(&ls, rbig.data(), &lh, h1.data(), 2, axes, 1, 1.0, 1);
  api->r2c(&ld3, rdense.data(), &lh, h2.data(), 2, axes, 1, 1.0, 1);
  check(same_view(h1, h2, 2, 2.2e-16), "strided r2c equals dense");
  std::vector<double> dc1(120), dc2(120);
  api->dct(&ls, rbig.data(), &ld3, dc1.data(), 2, axes, 2, 1.0, 0, 1);
  api->dct(&ld3, rdense.data(), &ld3, dc2.data(), 2, axes, 2, 1.0, 0, 1);
  check(same_view(dc1, dc2, 2, 2.2e-16), "strided dct equals dense");
}

void test_threads(const zufft_api *api) {
  const std::size_t shp[2] = {256, 64};
  const int axes[2] = {0, 1};
  std::vector<double> in(2 * 256 * 64), o1(in.size()), o2(in.size());
  for (std::size_t i = 0; i < in.size(); ++i) in[i] = double(value(i, 11));
  zufft_layout l = {2, shp, nullptr};
  api->c2c(&l, in.data(), &l, o1.data(), 2, axes, 1, 1.0, 1);
  api->c2c(&l, in.data(), &l, o2.data(), 2, axes, 1, 1.0, 2);
  check(o1 == o2, "c2c identical on 1 and 2 threads");
}

void test_contract(const zufft_api *api) {
  check(api->abi_version == ZUFFT_ABI_VERSION, "abi_version");
  check(api->struct_size == sizeof(zufft_api), "struct_size");
  check(ZUFFT_HAS(api, c2r_f) && ZUFFT_HAS(api, message), "ZUFFT_HAS");
  check(ZUFFT_API_V1_SIZE == offsetof(zufft_api, c2c_f), "ZUFFT_API_V1_SIZE");
  double b[64] = {0}, b2[64] = {0};
  float f[64] = {0}, f2[64] = {0};
  std::size_t s4 = 4, s3 = 3, s0 = 0, s1 = 1, two = 2;
  zufft_layout l4 = {1, &s4, nullptr}, l3 = {1, &s3, nullptr}, l0 = {1, &s0, nullptr};
  zufft_layout l1 = {1, &s1, nullptr};
  const int ax1 = 1, dup[2] = {0, 0};
  check(api->c2c(&l4, nullptr, &l4, b, 1, &ax0, 1, 1, 1) == ZUFFT_EINVAL, "null data");
  check(std::strlen(api->message()) > 0, "message set");
  check(api->c2c(nullptr, b, &l4, b2, 1, &ax0, 1, 1, 1) == ZUFFT_EINVAL, "null layout");
  check(api->c2c(&l0, b, &l0, b2, 1, &ax0, 1, 1, 1) == ZUFFT_ESHAPE, "zero extent");
  check(api->c2c(&l4, b, &l4, b2, 1, &ax1, 1, 1, 1) == ZUFFT_EINVAL, "axis out of range");
  check(api->c2c(&l4, b, &l4, b2, 2, dup, 1, 1, 1) == ZUFFT_EINVAL, "too many axes");
  check(api->c2c(&l4, b, &l3, b2, 1, &ax0, 1, 1, 1) == ZUFFT_ESHAPE, "shape mismatch");
  check(api->r2c(&l4, b, &l4, b2, 1, &ax0, 1, 1, 1) == ZUFFT_ESHAPE, "r2c not halved");
  check(api->c2r(&l4, b, &l4, b2, 1, &ax0, 0, 1, 1) == ZUFFT_ESHAPE, "c2r not halved");
  check(api->dct(&l4, b, &l4, b2, 1, &ax0, 0, 1, 0, 1) == ZUFFT_EINVAL, "dct type 0");
  check(api->dct(&l4, b, &l4, b2, 1, &ax0, 5, 1, 0, 1) == ZUFFT_EINVAL, "dct type 5");
  check(api->dct(&l1, b, &l1, b2, 1, &ax0, 1, 1, 0, 1) == ZUFFT_ESHAPE, "dct-i length 1");
  check(api->dst(&l1, b, &l1, b2, 1, &ax0, 1, 1, 0, 1) == ZUFFT_OK, "dst-i length 1");
  check(api->r2c(&l4, b, &l3, b + 2, 1, &ax0, 1, 1, 1) == ZUFFT_EINVAL, "r2c overlap");
  check(api->r2c(&l4, b, &l3, b + 4, 1, &ax0, 1, 1, 1) == ZUFFT_OK, "r2c adjacent");
  check(api->c2c(&l4, b, &l4, b + 2, 1, &ax0, 1, 1, 1) == ZUFFT_EINVAL, "c2c partial overlap");
  check(api->c2c(&l4, b, &l4, b + 8, 1, &ax0, 1, 1, 1) == ZUFFT_OK, "c2c adjacent");
  check(api->c2c_f(&l4, f, &l4, f + 8, 1, &ax0, 1, 1, 1) == ZUFFT_OK, "c2c_f adjacent");
  check(api->c2c_f(&l4, f, &l4, f + 7, 1, &ax0, 1, 1, 1) == ZUFFT_EINVAL, "c2c_f overlap");
  check(std::strlen(api->message()) > 0, "message after failure");
  check(api->c2c(&l4, b, &l4, b2, 1, &ax0, 1, 1, 1) == ZUFFT_OK && std::strlen(api->message()) == 0,
        "message cleared");
  ptrdiff_t zero[2] = {1, 0};
  std::size_t s22[2] = {2, 2};
  zufft_layout l22 = {2, s22, nullptr}, lself = {2, s22, zero};
  const int a01[2] = {0, 1};
  check(api->c2c(&l22, b, &lself, b2, 2, a01, 1, 1, 1) == ZUFFT_EINVAL, "self overlap");
  // Overflow: one stride step past PTRDIFF_MAX / (element size), for each
  // element size. The step that does fit is not tried: it would address
  // memory.
  const ptrdiff_t P = PTRDIFF_MAX;
  ptrdiff_t s16[1] = {P / 16 + 1}, s8[1] = {P / 8 + 1};
  zufft_layout c16 = {1, &two, s16}, c8 = {1, &two, s8}, d2 = {1, &two, nullptr};
  check(api->c2c(&c16, b, &d2, b2, 1, &ax0, 1, 1, 1) == ZUFFT_EOVERFLOW, "c2c overflow");
  check(api->c2c_f(&c8, f, &d2, f2, 1, &ax0, 1, 1, 1) == ZUFFT_EOVERFLOW, "c2c_f overflow");
  check(api->dct(&c8, b, &d2, b2, 1, &ax0, 2, 1, 0, 1) == ZUFFT_EOVERFLOW, "dct overflow");
  ptrdiff_t s4b[1] = {P / 4 + 1};
  zufft_layout r4 = {1, &two, s4b};
  std::size_t h2 = 2;
  zufft_layout lh2 = {1, &h2, nullptr};
  check(api->r2c_f(&r4, f, &lh2, f2, 1, &ax0, 1, 1, 1) == ZUFFT_EOVERFLOW, "r2c_f overflow");
  ptrdiff_t neg[1] = {-1};
  zufft_layout lneg = {1, &s4, neg};
  check(api->c2c(&lneg, b + 8, &l4, b2, 1, &ax0, 1, 1, 1) == ZUFFT_EINVAL, "negative stride");
}

void test_good_size(const zufft_api *api) {
  for (int real = 0; real <= 1; ++real) {
    const int primes[5] = {2, 3, 5, 7, 11};
    const int np = real ? 3 : 5;
    for (std::size_t n = 1; n <= 3000; ++n) {
      std::size_t m = n;
      for (;; ++m) {
        std::size_t r = m;
        for (int i = 0; i < np; ++i)
          while (r % std::size_t(primes[i]) == 0) r /= std::size_t(primes[i]);
        if (r == 1) break;
      }
      check(api->good_size(n, real) == m, "good_size", long(n), real);
    }
    const std::size_t lim = std::size_t(1) << 52;
    check(api->good_size(0, real) == 0, "good_size 0", real);
    check(api->good_size(lim - 1, real) == lim, "good_size 2^52 - 1", real);
    check(api->good_size(lim, real) == lim, "good_size 2^52", real);
    check(api->good_size(lim + 1, real) == 0, "good_size 2^52 + 1", real);
  }
}

}  // namespace

int main() {
  const zufft_api *api = zff_api_v1();
  test_contract(api);
  test_c2c(api);
  test_real(api);
  test_r2r(api);
  test_strided(api);
  test_threads(api);
  test_good_size(api);
  if (failures) {
    std::printf("%d failure(s)\n", failures);
    return 1;
  }
  std::printf("ok\n");
  return 0;
}
