`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// bartlett_psd_r4mdc -- top level: Bartlett power-spectral-density estimator
// on a safe-scaled radix-4 multi-path delay commutator FFT.
//
//   in_re/in_im --> R4MDC FFT (Y = X/N) --> |.|^2 --> accumulator --> PSD
//
// Parameters
//   LOG4N    number of radix-4 stages S; FFT length N = 4^S (S = 2..5)
//   W        data word length, Q1.(W-1) input, W-bit datapath (no growth)
//   T        twiddle word length, Q1.(T-1)
//   TW_FILE  twiddle ROM image tw_N<N>_T<T>.mem
//   GATE_IDLE  0 (default): every register follows in_valid, as in the plain
//              R4MDC.  1: butterflies and coefficient registers are enabled
//              only in the N/4 cycles per frame in which their operands are
//              valid; every output beat is bit-identical, the arithmetic
//              stops toggling in between (docs/experiments.md, E9).
//
// The estimate averages K = N non-overlapping N-sample segments, i.e. one PSD
// per N^2 input samples.  It leaves in N/4 beats of four bins:
//   out_bin [q*LOG2N +: LOG2N]   bin index k of lane q
//   out_psd [q*AW +: AW]         P_B[k], unsigned, AW = 2W + 2*LOG4N bits,
//                                LSB weight 2^-(2W-2) (|x|^2 units)
//   out_last                     last beat of an estimate
// out_valid is high for exactly one clock per beat.
//
// in_valid is the global clock enable (no back-pressure).  The FFT tap
// (fft_y, fft_valid, fft_tau) carries the engine output; a beat is valid in
// cycles with in_valid = 1 and fft_valid = 1.
// =============================================================================
module bartlett_psd_r4mdc #(
    parameter integer LOG4N   = 3,
    parameter integer W       = 16,
    parameter integer T       = 16,
    parameter         TW_FILE = "tw_N64_T16.mem",
    parameter integer GATE_IDLE = 0
) (
    input  wire                        clk,
    input  wire                        rst,
    input  wire                        in_valid,
    input  wire signed [W-1:0]         in_re,
    input  wire signed [W-1:0]         in_im,
    output wire                        out_valid,
    output wire                        out_last,
    output wire [4*2*LOG4N-1:0]        out_bin,
    output wire [4*(2*W+2*LOG4N)-1:0]  out_psd,
    output wire [8*W-1:0]              fft_y,
    output wire                        fft_valid,
    output wire [2*LOG4N-3:0]          fft_tau
);

    wire ce = in_valid;

    r4mdc_fft #(.LOG4N(LOG4N), .W(W), .T(T), .TW_FILE(TW_FILE), .GATE_IDLE(GATE_IDLE)) u_fft (
        .clk(clk), .rst(rst), .ce(ce),
        .x_re(in_re), .x_im(in_im),
        .y(fft_y), .y_valid(fft_valid), .y_tau(fft_tau));

    bartlett_accumulator #(.LOG4N(LOG4N), .W(W)) u_acc (
        .clk(clk), .rst(rst), .ce(ce),
        .y(fft_y), .y_valid(fft_valid), .y_tau(fft_tau),
        .psd_valid(out_valid), .psd_last(out_last),
        .psd_bin(out_bin), .psd(out_psd));

endmodule
`default_nettype wire
