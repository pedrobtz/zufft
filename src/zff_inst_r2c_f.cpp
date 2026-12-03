/* Explicit instantiation of ducc0's real-to-complex and complex-to-real
 * transforms for float, for the C table's f32 members (design §7, §8). */
#include "zff_fp_contract.h"
#include "ducc0/fft/fft.h"
#include "ducc0/fft/fftnd_impl.h"

namespace ducc0 {
namespace detail_fft {

template void r2c(const cfmav<float> &in, const vfmav<complex<float>> &out,
                  const shape_t &axes, bool forward, float fct,
                  size_t nthreads);
template void c2r(const cfmav<complex<float>> &in, const vfmav<float> &out,
                  const shape_t &axes, bool forward, float fct,
                  size_t nthreads);

}  // namespace detail_fft
}  // namespace ducc0
