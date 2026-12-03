// libFuzzer target for zufft's C table (design §7, §10): arbitrary
// layouts, shapes, strides, axes, types and buffer offsets go through every
// member, the f32 ones included. The table must return a status, never
// crash, read or write out of bounds, or overflow; a successful c2c on any
// view must equal the same transform on a dense copy (#60). Built by r-actions' fuzz.yml with ASan and UBSan
// from src/zff_*.cpp, without R.
#include <cstddef>
#include <cstdint>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <vector>

#define ZUFFT_NO_R
#include "zufft.h"

extern "C" const zufft_api *zff_api_v1(void);

namespace {

struct reader {
  const uint8_t *p;
  size_t n;
  uint8_t byte() {
    if (n == 0) return 0;
    --n;
    return *p++;
  }
};

constexpr size_t kBuf = 4096; /* doubles per buffer */

/* Copies the complex elements a layout views into a dense column-major
 * buffer (#60's oracle: the same transform on a dense copy). */
std::vector<double> gather(const double *p, int nd, const size_t *shape,
                           const ptrdiff_t *stride) {
  size_t n = 1;
  for (int i = 0; i < nd; ++i) n *= shape[i];
  std::vector<double> out(2 * n);
  std::vector<size_t> idx(size_t(nd), 0);
  for (size_t k = 0; k < n; ++k) {
    ptrdiff_t off = 0, dense = 1;
    for (int i = 0; i < nd; ++i) {
      off += ptrdiff_t(idx[size_t(i)]) * (stride ? stride[i] : dense);
      dense *= ptrdiff_t(shape[i]);
    }
    out[2 * k] = p[2 * off];
    out[2 * k + 1] = p[2 * off + 1];
    for (int i = 0; i < nd; ++i) {
      if (++idx[size_t(i)] < shape[i]) break;
      idx[size_t(i)] = 0;
    }
  }
  return out;
}

}  // namespace

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size) {
  static const zufft_api *api = zff_api_v1();
  reader r{data, size};
  const int op = r.byte() % 9;
  const int ndim = 1 + r.byte() % 3;

  size_t shape_in[3], shape_out[3];
  ptrdiff_t stride_in[3], stride_out[3];
  size_t count_in = 1, count_out = 1;
  for (int i = 0; i < ndim; ++i) {
    shape_in[i] = r.byte() % 9;  /* 0 is an error case */
    shape_out[i] = (r.byte() & 1) ? shape_in[i] : r.byte() % 9;
    stride_in[i] = ptrdiff_t(r.byte() % 40) - 2; /* negatives are errors */
    stride_out[i] = ptrdiff_t(r.byte() % 40) - 2;
    count_in *= shape_in[i] ? shape_in[i] : 1;
    count_out *= shape_out[i] ? shape_out[i] : 1;
  }
  const bool dense_in = r.byte() & 1, dense_out = r.byte() & 1;
  zufft_layout lin = {ndim, shape_in, dense_in ? nullptr : stride_in};
  zufft_layout lout = {ndim, shape_out, dense_out ? nullptr : stride_out};

  int naxes = 1 + r.byte() % 3;
  int axes[3];
  for (int i = 0; i < naxes; ++i) axes[i] = int(r.byte() % 5) - 1;

  /* Buffers large enough for any in-bounds layout this generator makes:
   * 8^3 elements of 2 doubles with strides < 40 stay under kBuf only when
   * dense, so strided cases rely on the table's own extent checks being
   * correct; the buffers are sized to the worst valid extent. */
  size_t reach_in = 1, reach_out = 1;
  for (int i = 0; i < ndim; ++i) {
    const size_t si = dense_in ? 0 : size_t(stride_in[i] < 0 ? 0 : stride_in[i]);
    const size_t so = dense_out ? 0 : size_t(stride_out[i] < 0 ? 0 : stride_out[i]);
    reach_in += (shape_in[i] ? shape_in[i] - 1 : 0) * si;
    reach_out += (shape_out[i] ? shape_out[i] - 1 : 0) * so;
  }
  if (dense_in) reach_in = count_in;
  if (dense_out) reach_out = count_out;
  const size_t need = 2 * (reach_in > reach_out ? reach_in : reach_out) + 16;
  std::vector<double> in(need > kBuf ? need : kBuf), out(need > kBuf ? need : kBuf);
  for (size_t i = 0; i < in.size(); ++i) in[i] = double(int(i % 17) - 8);

  const int type = int(r.byte() % 6);
  const int forward = r.byte() & 1, ortho = r.byte() & 1;
  const int nthreads = int(r.byte() % 4) - 1;
  const bool inplace = (r.byte() % 4) == 0;
  double *o = inplace ? in.data() : out.data();
  /* The f32 members (zufft 0.2.0) get float buffers of the same counts. */
  std::vector<float> inf(in.begin(), in.end()), outf(out.size());
  float *of = inplace ? inf.data() : outf.data();

  switch (op) {
    case 0: {
      const int st = api->c2c(&lin, in.data(), &lout, o, naxes, axes, forward, 1.0, nthreads);
      if (st == ZUFFT_OK && !inplace) {
        /* The view's result must be the dense copy's result, within
         * design §10's tolerance (several axes may round differently). */
        std::vector<double> din = gather(in.data(), ndim, shape_in, lin.stride);
        std::vector<double> got = gather(o, ndim, shape_out, lout.stride);
        std::vector<double> want(din.size());
        zufft_layout dl = {ndim, shape_in, nullptr};
        if (api->c2c(&dl, din.data(), &dl, want.data(), naxes, axes, forward, 1.0, 1) != ZUFFT_OK)
          __builtin_trap();
        double mx = 1, err = 0;
        for (size_t i = 0; i < want.size(); ++i) {
          mx = std::max(mx, std::fabs(want[i]));
          err = std::max(err, std::fabs(got[i] - want[i]));
        }
        if (err > 1e-12 * mx) __builtin_trap();
      }
      break;
    }
    case 1: api->r2c(&lin, in.data(), &lout, o, naxes, axes, forward, 1.0, nthreads); break;
    case 2: api->c2r(&lin, in.data(), &lout, o, naxes, axes, forward, 1.0, nthreads); break;
    case 3: api->dct(&lin, in.data(), &lout, o, naxes, axes, type, 1.0, ortho, nthreads); break;
    case 4: api->dst(&lin, in.data(), &lout, o, naxes, axes, type, 1.0, ortho, nthreads); break;
    case 5: api->c2c_f(&lin, inf.data(), &lout, of, naxes, axes, forward, 1.0, nthreads); break;
    case 6: api->r2c_f(&lin, inf.data(), &lout, of, naxes, axes, forward, 1.0, nthreads); break;
    case 7: api->c2r_f(&lin, inf.data(), &lout, of, naxes, axes, forward, 1.0, nthreads); break;
    default: api->good_size(size_t(r.byte()) << (r.byte() % 56), r.byte() & 1); break;
  }
  (void) api->message();
  return 0;
}
