// ===========================================================================
// bartlett_r4mdc_hls.h -- Vitis HLS kernel: Bartlett PSD estimator on a
// radix-4 multi-path delay commutator (R4MDC) FFT with modified safe scaling.
//
// Compile-time configuration (override with -D):
//   BSDE_LOG4N  number of radix-4 stages S          (N = 4^S, default 3 -> 64)
//   BSDE_W      data word length, Q1.(W-1)            (default 16)
//   BSDE_T      twiddle word length, Q1.(T-1)         (default 16)
// The Bartlett average runs over K = N segments, so the accumulator output is
// the PSD itself (LSB weight 2^-(2W-2)); see docs/theory.md.
// ===========================================================================
#ifndef BARTLETT_R4MDC_HLS_H
#define BARTLETT_R4MDC_HLS_H

#include "hls_compat.h"

#ifndef BSDE_LOG4N
#define BSDE_LOG4N 3
#endif
#ifndef BSDE_W
#define BSDE_W 16
#endif
#ifndef BSDE_T
#define BSDE_T 16
#endif
#define BSDE_N (1 << (2 * BSDE_LOG4N))

#if (BSDE_LOG4N < 2) || (BSDE_LOG4N > 5)
#error "BSDE_LOG4N must be 2..5 (N = 16 .. 1024)"
#endif

namespace bsde {
constexpr int S = BSDE_LOG4N;          // radix-4 stages
constexpr int N = BSDE_N;              // FFT length
constexpr int LOG2N = 2 * S;
constexpr int Q = N / 4;               // beats per frame / butterfly span of stage 0
constexpr int K = N;                   // averaged segments (K = N)
constexpr int W = BSDE_W;              // data word length
constexpr int T = BSDE_T;              // twiddle word length
constexpr int PW = 2 * W;              // |Y|^2 word length
constexpr int AW = 2 * W + LOG2N;      // accumulator / PSD word length
}  // namespace bsde

typedef ap_int<BSDE_W> bsde_data_t;
typedef ap_int<BSDE_T> bsde_coef_t;
typedef ap_uint<2 * BSDE_W + 2 * BSDE_LOG4N> bsde_acc_t;
typedef ap_uint<2 * BSDE_LOG4N> bsde_bin_t;
typedef ap_uint<2 * BSDE_LOG4N - 2> bsde_tau_t;

// One input sample (AXI4-Stream payload).
struct bsde_sample_t {
    bsde_data_t re;
    bsde_data_t im;
};

// One output beat of the PSD: four bins in parallel (one per R4MDC lane).
struct bsde_psd_beat_t {
    bsde_acc_t psd0, psd1, psd2, psd3;
    bsde_bin_t bin0, bin1, bin2, bin3;
    bool last;                         // last beat of an estimate
};

// One output beat of the FFT engine (debug / verification tap).
struct bsde_fft_beat_t {
    bsde_data_t re0, im0, re1, im1, re2, im2, re3, im3;
    bsde_tau_t tau;                    // beat index inside the frame
    bool last;                         // last beat of a frame
};

// Bartlett PSD estimator: consumes n_samples samples, emits N/4 beats per
// estimate (every N*N samples).  restart = true realigns frame and estimate
// boundaries to the first sample of this call.
void bartlett_r4mdc_psd(hls::stream<bsde_sample_t> &s_in,
                        hls::stream<bsde_psd_beat_t> &m_psd,
                        unsigned n_samples, bool restart);

// The safe-scaled R4MDC FFT engine alone (Y = DFT/N, hardware beat order).
void r4mdc_fft_stream(hls::stream<bsde_sample_t> &s_in,
                      hls::stream<bsde_fft_beat_t> &m_fft,
                      unsigned n_samples, bool restart);

#endif  // BARTLETT_R4MDC_HLS_H
