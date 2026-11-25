// ===========================================================================
// bartlett_r4mdc_hls.cpp -- Vitis HLS implementation of the Bartlett PSD
// estimator on a radix-4 multi-path delay commutator (R4MDC) FFT.
//
// Architecture (one input sample per loop iteration, II = 1):
//
//   x --> [tapped delay 3 x N/4] --> BF4(/4) --> xW --> [DC D1] --> BF4(/4) --> xW
//     --> ... --> [DC 1] --> BF4(/4) --> 4 lanes --> |.|^2 --> accumulator --> PSD
//
//   * stage 0 reads x[t-3N/4], x[t-N/2], x[t-N/4], x[t] from a tapped line;
//   * stage s >= 1 is preceded by a delay commutator: input delays 0,D,2D,3D,
//     a 4x4 rotating switch (output q <- input (c-q) mod 4), output delays
//     3D,2D,D,0 with D = N/4^(s+1);
//   * every butterfly divides its inputs by four (modified safe scaling), so
//     the engine returns X/N and, with K = N averaged frames, the accumulator
//     holds the Bartlett PSD itself -- no divider, no rescaling.
//
// The code follows the untimed schedule of python/bartlett_r4mdc/timing.py
// ("zero"): B_s = N - D_s, T_s = N - 4 D_s, first output at sample O = N - 1.
// Arithmetic is bit-identical to the Python golden model and the Verilog RTL.
// ===========================================================================
#include "bartlett_r4mdc_hls.h"

#if BSDE_T <= 16
typedef short bsde_tw_raw_t;
#else
typedef int bsde_tw_raw_t;
#endif
#include "bsde_twiddles.h"

namespace bsde {

struct cplx_t {
    bsde_data_t re;
    bsde_data_t im;
};

typedef ap_int<W + T> prod_t;      // exact product of a data and a twiddle word
typedef ap_int<W + T + 1> sum_t;   // exact sum of two products

// ---------------------------------------------------------------- delay line
// DelayLine<INST, ID, DEPTH>::run(x) returns the value passed DEPTH calls ago.
// INST separates the state of the two top functions, ID the lines of a stage.
template <int INST, int ID, int DEPTH>
struct DelayLine {
    static cplx_t run(const cplx_t &in) {
#pragma HLS INLINE
        static cplx_t buf[DEPTH];
// distance >= 2 iterations: the circular buffer has no loop-carried hazard
#pragma HLS DEPENDENCE variable=buf inter false
        static ap_uint<12> ptr = 0;
        const cplx_t out = buf[ptr];
        buf[ptr] = in;
        if (ptr == DEPTH - 1) {
            ptr = 0;
        } else {
            ptr = ptr + 1;
        }
        return out;
    }
};

template <int INST, int ID>
struct DelayLine<INST, ID, 1> {   // single register
    static cplx_t run(const cplx_t &in) {
#pragma HLS INLINE
        static cplx_t r;
        const cplx_t out = r;
        r = in;
        return out;
    }
};

template <int INST, int ID>
struct DelayLine<INST, ID, 0> {   // wire
    static cplx_t run(const cplx_t &in) {
#pragma HLS INLINE
        return in;
    }
};

// ------------------------------------------------- safe-scaled radix-4 BF
// Inputs are divided by four (arithmetic shift) before the adders: the
// outputs provably stay inside the W-bit range, no guard bits are needed.
static void r4_bf(const cplx_t &a, const cplx_t &b, const cplx_t &c, const cplx_t &d,
                  cplx_t x[4]) {
#pragma HLS INLINE
    const bsde_data_t ar = a.re >> 2, ai = a.im >> 2;
    const bsde_data_t br = b.re >> 2, bi = b.im >> 2;
    const bsde_data_t cr = c.re >> 2, ci = c.im >> 2;
    const bsde_data_t dr = d.re >> 2, di = d.im >> 2;
    const bsde_data_t t0r = ar + cr, t0i = ai + ci;    // a + c
    const bsde_data_t t1r = ar - cr, t1i = ai - ci;    // a - c
    const bsde_data_t t2r = br + dr, t2i = bi + di;    // b + d
    const bsde_data_t t3r = br - dr, t3i = bi - di;    // b - d
    x[0].re = t0r + t2r;  x[0].im = t0i + t2i;         // a + b + c + d
    x[1].re = t1r + t3i;  x[1].im = t1i - t3r;         // (a - c) - j(b - d)
    x[2].re = t0r - t2r;  x[2].im = t0i - t2i;         // a - b + c - d
    x[3].re = t1r - t3i;  x[3].im = t1i + t3r;         // (a - c) + j(b - d)
}

// ------------------------------------------------- twiddle multiplication
static bsde_data_t sat_w(const sum_t &v) {
#pragma HLS INLINE
    const long long hi = (1LL << (W - 1)) - 1;
    const long long lo = -(1LL << (W - 1));
    if (v > hi) return bsde_data_t(hi);
    if (v < lo) return bsde_data_t(lo);
    return bsde_data_t(v);
}

// y = x * w, products exact, sum rounded half up to W bits and saturated.
static cplx_t cmul_tw(const cplx_t &x, const bsde_coef_t &wr, const bsde_coef_t &wi) {
#pragma HLS INLINE
    const prod_t p_rr = x.re * wr;
    const prod_t p_ii = x.im * wi;
    const prod_t p_ri = x.re * wi;
    const prod_t p_ir = x.im * wr;
    const sum_t rnd = sum_t(1LL << (T - 2));
    const sum_t s_r = sum_t(p_rr) - sum_t(p_ii);
    const sum_t s_i = sum_t(p_ri) + sum_t(p_ir);
    const sum_t r_r = s_r + rnd;
    const sum_t r_i = s_i + rnd;
    const sum_t q_r = r_r >> (T - 1);
    const sum_t q_i = r_i >> (T - 1);
    cplx_t y;
    y.re = sat_w(q_r);
    y.im = sat_w(q_i);
    return y;
}

// Lanes 1..3 of stage S_IDX are multiplied by W_N^(n m 4^S_IDX); lane 0 and
// n = 0 (W^0 = 1) bypass the multipliers.  No multipliers in the last stage.
template <int S_IDX, bool HAS>
struct Twiddle {
    static void apply(cplx_t v[4], unsigned n) {
#pragma HLS INLINE
        bsde_tw_raw_t r1, i1, r2, i2, r3, i3;
        bsde_tw<S_IDX, 1>::get(n, r1, i1);
        bsde_tw<S_IDX, 2>::get(n, r2, i2);
        bsde_tw<S_IDX, 3>::get(n, r3, i3);
        if (n != 0) {
            v[1] = cmul_tw(v[1], bsde_coef_t(r1), bsde_coef_t(i1));
            v[2] = cmul_tw(v[2], bsde_coef_t(r2), bsde_coef_t(i2));
            v[3] = cmul_tw(v[3], bsde_coef_t(r3), bsde_coef_t(i3));
        }
    }
};

template <int S_IDX>
struct Twiddle<S_IDX, false> {
    static void apply(cplx_t *, unsigned) {}
};

// --------------------------------------- stages 1 .. S-1 (delay commutator)
template <int INST, int S_IDX>
struct Stage {
    static const int D = N >> (2 * S_IDX + 2);       // delay unit / butterfly span
    static const int LOG2D = 2 * (S - S_IDX - 1);
    static const bool LAST = (S_IDX == S - 1);
    static const int TREF = N - 4 * D;               // commutator reference sample
    static const int BREF = N - D;                   // butterfly reference sample

    static void run(cplx_t v[4], unsigned t) {
#pragma HLS INLINE
        cplx_t dl[4], sw[4], dc[4];
#pragma HLS ARRAY_PARTITION variable=dl complete
#pragma HLS ARRAY_PARTITION variable=sw complete
#pragma HLS ARRAY_PARTITION variable=dc complete
        // input delays 0, D, 2D, 3D
        dl[0] = v[0];
        dl[1] = DelayLine<INST, 8 * S_IDX + 1, D>::run(v[1]);
        dl[2] = DelayLine<INST, 8 * S_IDX + 2, 2 * D>::run(v[2]);
        dl[3] = DelayLine<INST, 8 * S_IDX + 3, 3 * D>::run(v[3]);
        // rotating 4x4 switch, state c = floor((t - T_s) / D) mod 4
        const unsigned c = (((t - TREF) & (N - 1)) >> LOG2D) & 3u;
        for (unsigned q = 0; q < 4; ++q) {
#pragma HLS UNROLL
            sw[q] = dl[(c - q) & 3u];
        }
        // output delays 3D, 2D, D, 0
        dc[0] = DelayLine<INST, 8 * S_IDX + 4, 3 * D>::run(sw[0]);
        dc[1] = DelayLine<INST, 8 * S_IDX + 5, 2 * D>::run(sw[1]);
        dc[2] = DelayLine<INST, 8 * S_IDX + 6, D>::run(sw[2]);
        dc[3] = sw[3];
        r4_bf(dc[0], dc[1], dc[2], dc[3], v);
        Twiddle<S_IDX, !LAST>::apply(v, (t - BREF) & (D - 1));
        Stage<INST, S_IDX + 1>::run(v, t);
    }
};

template <int INST>
struct Stage<INST, S> {   // recursion end
    static void run(cplx_t *, unsigned) {}
};

// ------------------------------------------- stage 0 (tapped delay line)
template <int INST>
struct Stage0 {
    static const int BREF = N - Q;                   // = 3N/4

    static void run(const cplx_t &x, cplx_t v[4], unsigned t) {
#pragma HLS INLINE
        const cplx_t t1 = DelayLine<INST, 1, Q>::run(x);     // x[t - N/4]
        const cplx_t t2 = DelayLine<INST, 2, Q>::run(t1);    // x[t - N/2]
        const cplx_t t3 = DelayLine<INST, 3, Q>::run(t2);    // x[t - 3N/4]
        r4_bf(t3, t2, t1, x, v);
        Twiddle<0, (S > 1)>::apply(v, (t - BREF) & (Q - 1));
        Stage<INST, 1>::run(v, t);
    }
};

// ------------------------------------------------- engine + frame timing
template <int INST>
struct Engine {
    static const int O = N - 1;                      // first output beat (sample index)

    static void step(const cplx_t &x, bool restart, cplx_t y[4], bool &valid, unsigned &tau) {
#pragma HLS INLINE
        static ap_uint<LOG2N> t = 0;                 // sample index mod N
        static ap_uint<LOG2N + 1> warm = 0;          // saturating sample count, <= O
        if (restart) {
            t = 0;
            warm = 0;
        }
        const unsigned tu = t.to_uint();
        Stage0<INST>::run(x, y, tu);
        const unsigned pos = (tu - O) & (N - 1);
        valid = (warm == O) && (pos < Q);
        tau = pos & (Q - 1);
        if (warm != O) warm = warm + 1;
        t = t + 1;
    }
};

static unsigned digit_reverse(unsigned v) {          // S-1 base-4 digits
#pragma HLS INLINE
    unsigned r = 0;
    for (int i = 0; i < S - 1; ++i) {
#pragma HLS UNROLL
        r = (r << 2) | (v & 3u);
        v >>= 2;
    }
    return r;
}

}  // namespace bsde

// =========================================================================
// Top function: Bartlett PSD estimator
// =========================================================================
void bartlett_r4mdc_psd(hls::stream<bsde_sample_t> &s_in,
                        hls::stream<bsde_psd_beat_t> &m_psd,
                        unsigned n_samples, bool restart) {
#pragma HLS INTERFACE axis port=s_in
#pragma HLS INTERFACE axis port=m_psd
#pragma HLS INTERFACE s_axilite port=n_samples
#pragma HLS INTERFACE s_axilite port=restart
#pragma HLS INTERFACE s_axilite port=return
    using namespace bsde;
    // four accumulator banks (one per lane), N/4 words each
    static bsde_acc_t acc[4][Q];
#pragma HLS ARRAY_PARTITION variable=acc complete dim=1
// each address is revisited once per N samples: no loop-carried hazard
#pragma HLS DEPENDENCE variable=acc inter false
    static ap_uint<LOG2N> frame = 0;                 // frame index inside the average (K = N)
    if (restart) frame = 0;

sample_loop:
    for (unsigned i = 0; i < n_samples; ++i) {
#pragma HLS PIPELINE II=1
        const bsde_sample_t s = s_in.read();
        cplx_t x;
        x.re = s.re;
        x.im = s.im;
        cplx_t y[4];
#pragma HLS ARRAY_PARTITION variable=y complete
        bool valid;
        unsigned tau;
        Engine<0>::step(x, restart && (i == 0), y, valid, tau);
        if (valid) {
            bsde_acc_t a[4];
#pragma HLS ARRAY_PARTITION variable=a complete
            for (int q = 0; q < 4; ++q) {
#pragma HLS UNROLL
                const ap_uint<PW> pr = y[q].re * y[q].re;    // |Y|^2 unit
                const ap_uint<PW> pi = y[q].im * y[q].im;
                const bsde_acc_t pw = bsde_acc_t(pr) + bsde_acc_t(pi);
                const bsde_acc_t prev = acc[q][tau];
                const bsde_acc_t sum = (frame == 0) ? pw : bsde_acc_t(prev + pw);
                acc[q][tau] = sum;
                a[q] = sum;
            }
            if (frame == K - 1) {                    // last frame: the sum is the PSD
                const unsigned r = digit_reverse(tau);
                bsde_psd_beat_t b;
                b.psd0 = a[0];
                b.psd1 = a[1];
                b.psd2 = a[2];
                b.psd3 = a[3];
                b.bin0 = 0 * Q + r;
                b.bin1 = 1 * Q + r;
                b.bin2 = 2 * Q + r;
                b.bin3 = 3 * Q + r;
                b.last = (tau == Q - 1);
                m_psd.write(b);
            }
            if (tau == Q - 1) frame = frame + 1;     // wraps after K = N frames
        }
    }
}

// =========================================================================
// Top function: FFT engine only (verification tap)
// =========================================================================
void r4mdc_fft_stream(hls::stream<bsde_sample_t> &s_in,
                      hls::stream<bsde_fft_beat_t> &m_fft,
                      unsigned n_samples, bool restart) {
#pragma HLS INTERFACE axis port=s_in
#pragma HLS INTERFACE axis port=m_fft
#pragma HLS INTERFACE s_axilite port=n_samples
#pragma HLS INTERFACE s_axilite port=restart
#pragma HLS INTERFACE s_axilite port=return
    using namespace bsde;
fft_loop:
    for (unsigned i = 0; i < n_samples; ++i) {
#pragma HLS PIPELINE II=1
        const bsde_sample_t s = s_in.read();
        cplx_t x;
        x.re = s.re;
        x.im = s.im;
        cplx_t y[4];
#pragma HLS ARRAY_PARTITION variable=y complete
        bool valid;
        unsigned tau;
        Engine<1>::step(x, restart && (i == 0), y, valid, tau);
        if (valid) {
            bsde_fft_beat_t b;
            b.re0 = y[0].re;  b.im0 = y[0].im;
            b.re1 = y[1].re;  b.im1 = y[1].im;
            b.re2 = y[2].re;  b.im2 = y[2].im;
            b.re3 = y[3].re;  b.im3 = y[3].im;
            b.tau = tau;
            b.last = (tau == Q - 1);
            m_fft.write(b);
        }
    }
}
