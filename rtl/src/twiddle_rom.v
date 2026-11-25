`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// twiddle_rom -- synchronous twiddle ROM, N entries {wr[T-1:0], wi[T-1:0]},
// W_N^e = exp(-j 2 pi e / N) in Q1.(T-1).  Contents from TW_FILE
// (rtl/mem/tw_N<N>_T<T>.mem, written by python/scripts/gen_twiddles.py).
//
// Each multiplier owns one ROM.  Its address e = n * m * 4^s has constant-zero
// low bits and a bounded range, so synthesis trims the ROM to the D_s entries
// that multiplier actually reads.  Read latency: 1 cycle.
// =============================================================================
module twiddle_rom #(
    parameter integer LOG2N   = 6,
    parameter integer T       = 16,
    parameter         TW_FILE = "tw_N64_T16.mem"
) (
    input  wire                clk,
    input  wire                ce,
    input  wire [LOG2N-1:0]    addr,
    output wire signed [T-1:0] wr,
    output wire signed [T-1:0] wi
);

    localparam integer N = 1 << LOG2N;

    reg [2*T-1:0] rom [0:N-1];
    reg [2*T-1:0] q;

    initial $readmemh(TW_FILE, rom);

    always @(posedge clk) begin
        if (ce) q <= rom[addr];
    end

    assign wr = q[2*T-1:T];
    assign wi = q[T-1:0];

endmodule
`default_nettype wire
