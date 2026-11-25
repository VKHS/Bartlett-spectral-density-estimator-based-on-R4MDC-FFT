// ===========================================================================
// tb_bartlett_r4mdc_hls.cpp -- C test bench for the HLS kernel.
//
// Streams the golden stimulus through both top functions and compares, bit
// for bit, every FFT beat (r4mdc_fft_stream) and every PSD beat
// (bartlett_r4mdc_psd) with the vectors written by
// python/scripts/gen_vectors.py.  Returns 0 on success (Vitis HLS csim
// convention), 1 on mismatch, 2 on missing vectors.
//
//   ./tb_bartlett_r4mdc_hls <vector-dir>     e.g. build/vectors/N64_W16_T16
// ===========================================================================
#include "bartlett_r4mdc_hls.h"

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

static bool read_table(const std::string &path, int cols, std::vector<long long> &out) {
    std::ifstream f(path.c_str());
    if (!f) {
        std::fprintf(stderr, "cannot open %s\n", path.c_str());
        return false;
    }
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        for (int c = 0; c < cols; ++c) {
            long long v;
            if (!(ss >> v)) {
                std::fprintf(stderr, "%s: malformed line '%s'\n", path.c_str(), line.c_str());
                return false;
            }
            out.push_back(v);
        }
    }
    return true;
}

int main(int argc, char **argv) {
    using namespace bsde;
    const std::string dir = (argc > 1) ? argv[1] : "vectors";
    std::vector<long long> in, fft, psd;
    if (!read_table(dir + "/in.txt", 2, in) || !read_table(dir + "/exp_fft.txt", 5, fft) ||
        !read_table(dir + "/exp_psd.txt", 5, psd)) {
        return 2;
    }
    const size_t n_samp = in.size() / 2;
    const size_t flush = N + 64;                      // drains the last frame
    std::printf("HLS C-sim: N=%d W=%d T=%d K=%d, %zu samples from %s\n", N, W, T, K, n_samp,
                dir.c_str());

    // ------------------------------------------------------------- FFT tap
    long fft_err = 0;
    size_t fft_beats_exp = fft.size() / 5 / 4;
    {
        hls::stream<bsde_sample_t> s_in("s_in_fft");
        hls::stream<bsde_fft_beat_t> m_fft("m_fft");
        for (size_t i = 0; i < n_samp + flush; ++i) {
            bsde_sample_t s;
            s.re = (i < n_samp) ? in[2 * i] : 0;
            s.im = (i < n_samp) ? in[2 * i + 1] : 0;
            s_in.write(s);
        }
        r4mdc_fft_stream(s_in, m_fft, static_cast<unsigned>(n_samp + flush), true);
        for (size_t b = 0; b < fft_beats_exp; ++b) {
            if (m_fft.empty()) {
                std::printf("  FFT: missing beat %zu\n", b);
                ++fft_err;
                break;
            }
            const bsde_fft_beat_t beat = m_fft.read();
            const long long got[8] = {beat.re0.to_int64(), beat.im0.to_int64(), beat.re1.to_int64(),
                                      beat.im1.to_int64(), beat.re2.to_int64(), beat.im2.to_int64(),
                                      beat.re3.to_int64(), beat.im3.to_int64()};
            for (int lane = 0; lane < 4; ++lane) {
                const size_t row = (b * 4 + lane) * 5;
                const long long er = fft[row + 3], ei = fft[row + 4];
                if (got[2 * lane] != er || got[2 * lane + 1] != ei ||
                    static_cast<long long>(beat.tau.to_uint64()) != fft[row + 1]) {
                    if (fft_err < 8)
                        std::printf("  FFT mismatch frame %lld tau %lld lane %d: got (%lld,%lld) exp (%lld,%lld)\n",
                                    fft[row], fft[row + 1], lane, got[2 * lane], got[2 * lane + 1], er, ei);
                    ++fft_err;
                }
            }
        }
    }

    // ------------------------------------------------------------ PSD path
    long psd_err = 0;
    size_t psd_beats_exp = psd.size() / 5 / 4;
    size_t psd_beats_got = 0;
    {
        hls::stream<bsde_sample_t> s_in("s_in_psd");
        hls::stream<bsde_psd_beat_t> m_psd("m_psd");
        for (size_t i = 0; i < n_samp + flush; ++i) {
            bsde_sample_t s;
            s.re = (i < n_samp) ? in[2 * i] : 0;
            s.im = (i < n_samp) ? in[2 * i + 1] : 0;
            s_in.write(s);
        }
        bartlett_r4mdc_psd(s_in, m_psd, static_cast<unsigned>(n_samp + flush), true);
        psd_beats_got = m_psd.size();
        for (size_t b = 0; b < psd_beats_exp; ++b) {
            if (m_psd.empty()) {
                std::printf("  PSD: missing beat %zu\n", b);
                ++psd_err;
                break;
            }
            const bsde_psd_beat_t beat = m_psd.read();
            const unsigned long long gv[4] = {beat.psd0.to_uint64(), beat.psd1.to_uint64(),
                                              beat.psd2.to_uint64(), beat.psd3.to_uint64()};
            const unsigned long long gb[4] = {beat.bin0.to_uint64(), beat.bin1.to_uint64(),
                                              beat.bin2.to_uint64(), beat.bin3.to_uint64()};
            for (int lane = 0; lane < 4; ++lane) {
                const size_t row = (b * 4 + lane) * 5;
                if (static_cast<long long>(gv[lane]) != psd[row + 4] ||
                    static_cast<long long>(gb[lane]) != psd[row + 3]) {
                    if (psd_err < 8)
                        std::printf("  PSD mismatch est %lld tau %lld lane %d: got bin %llu val %llu, exp bin %lld val %lld\n",
                                    psd[row], psd[row + 1], lane, gb[lane], gv[lane], psd[row + 3], psd[row + 4]);
                    ++psd_err;
                }
            }
            const bool exp_last = ((b + 1) % (N / 4)) == 0;
            if (beat.last != exp_last) {
                if (psd_err < 8) std::printf("  PSD 'last' flag wrong at beat %zu\n", b);
                ++psd_err;
            }
        }
        if (!m_psd.empty()) {
            std::printf("  PSD: %zu unexpected extra beats\n", m_psd.size());
            ++psd_err;
        }
    }

    // ------------------------------------- PSD path, input split over calls
    // The kernel keeps its state between calls (static), so feeding the same
    // samples in irregular chunks with restart only on the first call must
    // give identical beats.
    long chunk_err = 0;
    {
        hls::stream<bsde_sample_t> s_in("s_in_chunks");
        hls::stream<bsde_psd_beat_t> m_psd("m_psd_chunks");
        size_t i = 0, call = 0;
        const size_t total = n_samp + flush;
        while (i < total) {
            const size_t len = std::min(total - i, static_cast<size_t>(1 + (call * 7919u) % 997u));
            for (size_t j = 0; j < len; ++j, ++i) {
                bsde_sample_t s;
                s.re = (i < n_samp) ? in[2 * i] : 0;
                s.im = (i < n_samp) ? in[2 * i + 1] : 0;
                s_in.write(s);
            }
            bartlett_r4mdc_psd(s_in, m_psd, static_cast<unsigned>(len), call == 0);
            ++call;
        }
        if (m_psd.size() != psd_beats_exp) ++chunk_err;
        for (size_t b = 0; b < psd_beats_exp && !m_psd.empty(); ++b) {
            const bsde_psd_beat_t beat = m_psd.read();
            const unsigned long long gv[4] = {beat.psd0.to_uint64(), beat.psd1.to_uint64(),
                                              beat.psd2.to_uint64(), beat.psd3.to_uint64()};
            for (int lane = 0; lane < 4; ++lane)
                if (static_cast<long long>(gv[lane]) != psd[(b * 4 + lane) * 5 + 4]) ++chunk_err;
        }
        std::printf("  PSD output, input split over %zu calls: %ld mismatches\n", call, chunk_err);
    }

    std::printf("  FFT engine : %zu beats compared, %ld mismatches\n", fft_beats_exp, fft_err);
    std::printf("  PSD output : %zu/%zu beats, %ld mismatches\n", psd_beats_got, psd_beats_exp, psd_err);
    const bool ok = (fft_err == 0) && (psd_err == 0) && (chunk_err == 0) && (psd_beats_got == psd_beats_exp);
    std::printf("%s\n", ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
