`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// r4mdc_stage0 -- first R4MDC stage: tapped input delay line, safe-scaled
// radix-4 butterfly and three twiddle multipliers.
//
// The serial input is split into the four butterfly operands by a tapped
// delay line (three cascaded N/4 delays):
//      a = x[t-3N/4], b = x[t-N/2], c = x[t-N/4], d = x[t]
// During the last quarter of every frame these are x[n], x[n+N/4], x[n+N/2],
// x[n+3N/4] (n = 0..N/4-1).  This is functionally the classic R4MDC input
// commutator with delays 3N/4, N/2, N/4, but needs 3N/4 instead of 3N/2 words.
//
// Timing (cycle t counts enabled cycles from reset, x = registered sample x[t-1]):
//      butterfly inputs of frame 0, n = 0 in cycle B0 = 3N/4 + 1
//      twiddle index n = (t - B0) mod N/4;  outputs valid in cycle B0 + 3.
//
// The operands are a valid butterfly set only while (t - B0) mod N < N/4.
// GATE_IDLE = 1 enables the butterfly and the coefficient registers in that
// window only, so the arithmetic holds its last value for the other 3N/4
// cycles instead of processing data that nobody reads.
// =============================================================================
module r4mdc_stage0 #(
    parameter integer LOG4N   = 3,
    parameter integer W       = 16,
    parameter integer T       = 16,
    parameter         TW_FILE = "tw_N64_T16.mem",
    parameter integer GATE_IDLE = 0
) (
    input  wire               clk,
    input  wire               rst,
    input  wire               ce,
    input  wire [2*W-1:0]     x,
    output wire [2*W-1:0]     y0,
    output wire [2*W-1:0]     y1,
    output wire [2*W-1:0]     y2,
    output wire [2*W-1:0]     y3
);

    localparam integer LOG2N = 2*LOG4N;
    localparam integer N     = 1 << LOG2N;
    localparam integer Q     = N / 4;        // D_0
    localparam integer B0    = N - Q + 1;    // butterfly-input reference cycle

    // ---- tapped delay line
    wire [2*W-1:0] tap1, tap2, tap3;
    delay_line #(.WIDTH(2*W), .DEPTH(Q)) u_tap1 (.clk(clk), .ce(ce), .din(x),    .dout(tap1));
    delay_line #(.WIDTH(2*W), .DEPTH(Q)) u_tap2 (.clk(clk), .ce(ce), .din(tap1), .dout(tap2));
    delay_line #(.WIDTH(2*W), .DEPTH(Q)) u_tap3 (.clk(clk), .ce(ce), .din(tap2), .dout(tap3));

    // ---- schedule: phase (t - B0) mod N, twiddle index n = (t - B0) mod N/4,
    //      operand window
    reg [LOG2N-1:0] t_bf;
    always @(posedge clk) begin
        if (rst)     t_bf <= -B0;
        else if (ce) t_bf <= t_bf + 1'b1;
    end
    wire [LOG2N-1:0] n_idx  = t_bf & (Q - 1);
    wire             active = (t_bf[LOG2N-1:LOG2N-2] == 2'b00);
    wire             ce_op  = ce && (active || (GATE_IDLE == 0));

    // ---- safe-scaled radix-4 butterfly
    wire [2*W-1:0] bf0, bf1, bf2, bf3;
    r4_butterfly #(.W(W)) u_bf (
        .clk(clk), .ce(ce_op), .a(tap3), .b(tap2), .c(tap1), .d(x),
        .x0(bf0), .x1(bf1), .x2(bf2), .x3(bf3));

    r4_twiddle_stage #(.LOG2N(LOG2N), .W(W), .T(T), .STAGE(0), .TW_FILE(TW_FILE)) u_tw (
        .clk(clk), .rst(rst), .ce(ce), .ce_op(ce_op), .n_idx(n_idx),
        .x0(bf0), .x1(bf1), .x2(bf2), .x3(bf3),
        .y0(y0), .y1(y1), .y2(y2), .y3(y3));

endmodule
`default_nettype wire
