#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

#include "zff_r.h"
#include "zufft.h"
#include "zff_shim.h"
#include "zff_version.h"

/* zufft_info(): build and runtime facts (design §5.1). */
static SEXP zff_info(void) {
  const char *names[] = {"ducc0_commit", "scipy_commit", "simd_backend",
                         "simd_width", "fma", "threading", "pool_size",
                         "hardware_threads", "complex_path", "fp_contract",
                         ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(out, 0, Rf_mkString(ZFF_DUCC0_COMMIT));
  SET_VECTOR_ELT(out, 1, Rf_mkString(ZFF_SCIPY_COMMIT));
  SET_VECTOR_ELT(out, 2, Rf_mkString(zff_simd_backend()));
  SET_VECTOR_ELT(out, 3, Rf_ScalarInteger(zff_simd_width()));
  SET_VECTOR_ELT(out, 4, Rf_ScalarLogical(zff_fma()));
  SET_VECTOR_ELT(out, 5, Rf_mkString(zff_threading_mode()));
  SET_VECTOR_ELT(out, 6, Rf_ScalarReal((double) zff_pool_size()));
  SET_VECTOR_ELT(out, 7, Rf_ScalarReal((double) zff_hardware_threads()));
  SET_VECTOR_ELT(out, 8, Rf_mkString(zff_complex_path()));
  SET_VECTOR_ELT(out, 9, Rf_mkString(zff_fp_contract()));
  UNPROTECT(1);
  return out;
}

/* Stage 2 spikes (design §12.1, §12.2): internal entry points, not API. */

/* A dense column-major complex-to-complex transform of a plain complex
 * vector, unnormalised, through the shim. Exercises the complex path. */
static SEXP zff_scratch_c2c(SEXP z, SEXP forward) {
  if (TYPEOF(z) != CPLXSXP) Rf_error("internal: complex vector expected");
  R_xlen_t n = XLENGTH(z);
  SEXP out = PROTECT(Rf_allocVector(CPLXSXP, n));
  if (n > 0) {
    size_t shape = (size_t) n;
    zff_layout l = {1, &shape, NULL};
    int axis = 0;
    int st = zff_c2c(&l, (const double *) COMPLEX(z), &l, (double *) COMPLEX(out),
                     1, &axis, Rf_asLogical(forward), 1.0, 1);
    if (st != ZFF_OK) Rf_error("zufft engine error %d: %s", st, zff_message());
  }
  UNPROTECT(1);
  return out;
}

/* The Windows go/no-go stress loop; returns the checksum. */
static SEXP zff_stress(SEXP nthreads, SEXP pools, SEXP regions) {
  double checksum = 0;
  int st = zff_thread_stress(Rf_asInteger(nthreads), Rf_asInteger(pools),
                             Rf_asInteger(regions), &checksum);
  if (st != ZFF_OK) Rf_error("zufft thread stress failed (%d): %s", st, zff_message());
  return Rf_ScalarReal(checksum);
}


/* fft_next_len() / fft_prev_len(): n is a double vector of whole numbers in
 * 1..2^52, already checked in R. */
static SEXP zff_lengths(SEXP n, SEXP real, SEXP prev) {
  const R_xlen_t len = XLENGTH(n);
  const int r = Rf_asLogical(real), p = Rf_asLogical(prev);
  SEXP out = PROTECT(Rf_allocVector(REALSXP, len));
  const double *in = REAL(n);
  double *o = REAL(out);
  for (R_xlen_t i = 0; i < len; ++i) {
    size_t v = (size_t) in[i];
    o[i] = (double) (p ? zff_prev_good_size(v, r) : zff_good_size(v, r));
  }
  UNPROTECT(1);
  return out;
}

/* fft_workers(): mirror the session default where the C table can read it. */
static SEXP zff_set_workers(SEXP n) {
  zff_set_default_workers(Rf_asInteger(n));
  return R_NilValue;
}

const zufft_api *zff_api_v1(void);
int zff_status_probe(int what);

/* Test hook: the status each kind of failure maps to (design §10). */
static SEXP zff_probe(SEXP what) {
  int st = zff_status_probe(Rf_asInteger(what));
  return Rf_ScalarInteger(st);
}

int zff_pool_status_probe(int what);

/* Test hook: the condition a failure while the pool grows raises (#80). */
static SEXP zff_pool_probe(SEXP what) {
  int st = zff_pool_status_probe(Rf_asInteger(what));
  if (st != 0) zff_raise(st, zff_message());
  return R_NilValue;
}

int zff_api_resolve(int nthreads);

/* Test hook: the C table's resolved thread count (#72). */
static SEXP zff_resolve(SEXP n) {
  return Rf_ScalarInteger(zff_api_resolve(Rf_asInteger(n)));
}

int zff_gate_probe(int nthreads);

/* Test hook: a failure while the entry gate is held (#91). */
static SEXP zff_gate_probe_r(SEXP nthreads) {
  int st = zff_gate_probe(Rf_asInteger(nthreads));
  if (st != 0) zff_raise(st, zff_message());
  return R_NilValue;
}

static const R_CallMethodDef call_methods[] = {
  {"zff_info", (DL_FUNC) &zff_info, 0},
  {"zff_scratch_c2c_call", (DL_FUNC) &zff_scratch_c2c, 2},
  {"zff_stress_call", (DL_FUNC) &zff_stress, 3},
  {"zff_fft_call", (DL_FUNC) &zff_fft, 8},
  {"zff_r2r_call", (DL_FUNC) &zff_r2r, 9},
  {"zff_lengths_call", (DL_FUNC) &zff_lengths, 3},
  {"zff_set_workers_call", (DL_FUNC) &zff_set_workers, 1},
  {"zff_probe_call", (DL_FUNC) &zff_probe, 1},
  {"zff_pool_probe_call", (DL_FUNC) &zff_pool_probe, 1},
  {"zff_resolve_call", (DL_FUNC) &zff_resolve, 1},
  {"zff_gate_probe_call", (DL_FUNC) &zff_gate_probe_r, 1},
  {NULL, NULL, 0}
};

/* Joins the pool's threads before the shared object can go away
 * (design §6.5). R looks for it on every unload (DeleteDLL: from
 * library.dynam.unload(), from pkgload's dyn.unload() fallback, and so on),
 * first among the registered routines, then by dynamic lookup, which
 * R_init_zufft turns off. So it is registered, as a .C routine: R calls it
 * with the DllInfo, and .C ignores a return value, so a stray call from R
 * is harmless (#75, #86). */
void attribute_visible R_unload_zufft(DllInfo *dll) {
  (void) dll;
  zff_pool_shutdown();
}

static const R_CMethodDef c_methods[] = {
  {"R_unload_zufft", (DL_FUNC) &R_unload_zufft, 1, NULL},
  {NULL, NULL, 0, NULL}
};

void attribute_visible R_init_zufft(DllInfo *dll) {
  R_registerRoutines(dll, c_methods, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  /* A getter, not a data pointer: R_RegisterCCallable stores a DL_FUNC. */
  R_RegisterCCallable("zufft", "zufft_api_v1", (DL_FUNC) &zff_api_v1);
  R_forceSymbols(dll, TRUE);
}
