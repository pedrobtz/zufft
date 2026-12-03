/* Explicit instantiation of ducc0's complex-to-complex transform for float,
 * for the C table's f32 members (design §7, §8). A unit of its own so that
 * `make -j` compiles it beside the double ones. */
#include "zff_fp_contract.h"
#include "ducc0/fft/fft.h"
#include "ducc0/fft/fftnd_impl.h"

namespace ducc0 {
namespace detail_fft {

template void c2c(const cfmav<complex<float>> &in,
                  const vfmav<complex<float>> &out, const shape_t &axes,
                  bool forward, float fct, size_t nthreads);

}  // namespace detail_fft
}  // namespace ducc0
