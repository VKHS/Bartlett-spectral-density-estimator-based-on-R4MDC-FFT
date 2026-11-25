// ---------------------------------------------------------------------------
// ap_compat/ap_int.h -- minimal stand-in for the Xilinx/AMD arbitrary-precision
// integer types, used ONLY when the kernel is compiled for C simulation with a
// plain C++ compiler (no Vitis HLS installation).  Under Vitis HLS the real
// <ap_int.h> is used instead (see hls_compat.h).
//
// Semantics reproduced (all the kernel relies on):
//   * ap_int<W>/ap_uint<W> store a W-bit two's-complement / unsigned value;
//     every construction and assignment wraps to W bits (truncation).
//   * Arithmetic is carried out in 64-bit integers through the implicit
//     conversion, which is exact for every width used by the kernel (<= 62 b),
//     exactly like the full-precision result types of the real library.
//   * >> on ap_int is arithmetic, on ap_uint logical.
// The kernel never left-shifts an ap_[u]int (whose real result keeps the
// operand width) and never mixes ap types in a ?: expression.
// ---------------------------------------------------------------------------
#ifndef BSDE_AP_COMPAT_AP_INT_H
#define BSDE_AP_COMPAT_AP_INT_H

#include <cstdint>

template <int W> class ap_uint;

template <int W>
class ap_int {
    static_assert(W >= 1 && W <= 64, "ap_int compat supports 1..64 bits");
    long long v_;

    static long long wrap(long long x) {
        if (W == 64) return x;
        const unsigned long long m = (W >= 64) ? ~0ULL : ((1ULL << (W % 64)) - 1ULL);
        unsigned long long u = static_cast<unsigned long long>(x) & m;
        if ((u >> (W - 1)) & 1ULL) u |= ~m;
        return static_cast<long long>(u);
    }

public:
    ap_int() : v_(0) {}
    ap_int(bool x) : v_(wrap(x ? 1 : 0)) {}
    ap_int(int x) : v_(wrap(x)) {}
    ap_int(unsigned x) : v_(wrap(static_cast<long long>(x))) {}
    ap_int(long x) : v_(wrap(x)) {}
    ap_int(unsigned long x) : v_(wrap(static_cast<long long>(x))) {}
    ap_int(long long x) : v_(wrap(x)) {}
    ap_int(unsigned long long x) : v_(wrap(static_cast<long long>(x))) {}
    template <int W2> ap_int(const ap_int<W2> &o) : v_(wrap(o.to_int64())) {}
    template <int W2> ap_int(const ap_uint<W2> &o) : v_(wrap(static_cast<long long>(o.to_uint64()))) {}

    operator long long() const { return v_; }
    long long to_int64() const { return v_; }
    int to_int() const { return static_cast<int>(v_); }

    ap_int &operator+=(long long x) { v_ = wrap(v_ + x); return *this; }
    ap_int &operator-=(long long x) { v_ = wrap(v_ - x); return *this; }
    ap_int &operator++() { v_ = wrap(v_ + 1); return *this; }
    ap_int operator++(int) { ap_int t(*this); v_ = wrap(v_ + 1); return t; }
};

template <int W>
class ap_uint {
    static_assert(W >= 1 && W <= 64, "ap_uint compat supports 1..64 bits");
    unsigned long long v_;

    static unsigned long long wrap(unsigned long long x) {
        if (W >= 64) return x;
        return x & ((1ULL << (W % 64)) - 1ULL);
    }

public:
    ap_uint() : v_(0) {}
    ap_uint(bool x) : v_(x ? 1ULL : 0ULL) {}
    ap_uint(int x) : v_(wrap(static_cast<unsigned long long>(static_cast<long long>(x)))) {}
    ap_uint(unsigned x) : v_(wrap(x)) {}
    ap_uint(long x) : v_(wrap(static_cast<unsigned long long>(static_cast<long long>(x)))) {}
    ap_uint(unsigned long x) : v_(wrap(x)) {}
    ap_uint(long long x) : v_(wrap(static_cast<unsigned long long>(x))) {}
    ap_uint(unsigned long long x) : v_(wrap(x)) {}
    template <int W2> ap_uint(const ap_uint<W2> &o) : v_(wrap(o.to_uint64())) {}
    template <int W2> ap_uint(const ap_int<W2> &o) : v_(wrap(static_cast<unsigned long long>(o.to_int64()))) {}

    // Values used by the kernel stay below 2^63, so a signed view is exact.
    operator long long() const { return static_cast<long long>(v_); }
    unsigned long long to_uint64() const { return v_; }
    long long to_int64() const { return static_cast<long long>(v_); }
    unsigned to_uint() const { return static_cast<unsigned>(v_); }

    ap_uint &operator+=(unsigned long long x) { v_ = wrap(v_ + x); return *this; }
    ap_uint &operator++() { v_ = wrap(v_ + 1ULL); return *this; }
    ap_uint operator++(int) { ap_uint t(*this); v_ = wrap(v_ + 1ULL); return t; }
};

#endif  // BSDE_AP_COMPAT_AP_INT_H
