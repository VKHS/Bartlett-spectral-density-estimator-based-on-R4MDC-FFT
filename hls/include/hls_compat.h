// ---------------------------------------------------------------------------
// hls_compat.h -- use the Vitis HLS headers when they are on the include path
// (Vitis HLS csim / csynth / cosim), otherwise fall back to the minimal
// stand-ins in ap_compat/ so the kernel and its test bench also build and run
// with a plain g++/clang++ (smoke test, CI).
// Define BSDE_FORCE_COMPAT to force the stand-ins.
// ---------------------------------------------------------------------------
#ifndef BSDE_HLS_COMPAT_H
#define BSDE_HLS_COMPAT_H

#if !defined(BSDE_FORCE_COMPAT) && defined(__has_include)
#  if __has_include(<ap_int.h>) && __has_include(<hls_stream.h>)
#    define BSDE_USING_VITIS_HEADERS 1
#  endif
#endif

#if defined(__SYNTHESIS__) && !defined(BSDE_USING_VITIS_HEADERS)
#  define BSDE_USING_VITIS_HEADERS 1
#endif

#ifdef BSDE_USING_VITIS_HEADERS
#  include <ap_int.h>
#  include <hls_stream.h>
#else
#  include "ap_compat/ap_int.h"
#  include "ap_compat/hls_stream.h"
#endif

#endif  // BSDE_HLS_COMPAT_H
