// ---------------------------------------------------------------------------
// ap_compat/hls_stream.h -- minimal stand-in for hls::stream<T> (C simulation
// with a plain C++ compiler only; Vitis HLS uses its own <hls_stream.h>).
// ---------------------------------------------------------------------------
#ifndef BSDE_AP_COMPAT_HLS_STREAM_H
#define BSDE_AP_COMPAT_HLS_STREAM_H

#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <string>

namespace hls {

template <typename T>
class stream {
    std::deque<T> q_;
    std::string name_;

public:
    stream() : name_("stream") {}
    explicit stream(const char *name) : name_(name) {}

    void write(const T &v) { q_.push_back(v); }
    T read() {
        if (q_.empty()) {
            std::fprintf(stderr, "hls::stream '%s': read while empty\n", name_.c_str());
            std::abort();
        }
        T v = q_.front();
        q_.pop_front();
        return v;
    }
    bool read_nb(T &v) {
        if (q_.empty()) return false;
        v = read();
        return true;
    }
    bool empty() const { return q_.empty(); }
    bool full() const { return false; }
    std::size_t size() const { return q_.size(); }
    void operator<<(const T &v) { write(v); }
    void operator>>(T &v) { v = read(); }
};

}  // namespace hls

#endif  // BSDE_AP_COMPAT_HLS_STREAM_H
