`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// r4_twiddle_stage -- twiddle multiplication behind the butterfly of stage s.
//
//   lane 0      : W^0 = 1, delayed two cycles to stay aligned
//   lane m=1..3 : X_m * W_N^(n m 4^s), n = butterfly index inside the
//                 current sub-transform; bypassed when n = 0
//
// This is where the R4MDC's 3 (log4 N - 1) complex multipliers live.
// Timing: n_idx is presented in the cycle in which the butterfly INPUTS are
// valid (the synchronous ROMs then deliver the twiddles together with the
// registered butterfly outputs x*); y* is valid two cycles after x*.
// ce_op enables the coefficient registers (ROM output, bypass flag): it equals
// ce in the default design and the gated enable of the butterfly when idle
// gating is on (see GATE_IDLE in bartlett_psd_r4mdc).
// =============================================================================
module r4_twiddle_stage #(
    parameter integer LOG2N   = 6,
    parameter integer W       = 16,
    parameter integer T       = 16,
    parameter integer STAGE   = 0,
    parameter         TW_FILE = "tw_N64_T16.mem"
) (
    input  wire             clk,
    input  wire             rst,
    input  wire             ce,
    input  wire             ce_op,
    input  wire [LOG2N-1:0] n_idx,
    input  wire [2*W-1:0]   x0,
    input  wire [2*W-1:0]   x1,
    input  wire [2*W-1:0]   x2,
    input  wire [2*W-1:0]   x3,
    output wire [2*W-1:0]   y0,
    output wire [2*W-1:0]   y1,
    output wire [2*W-1:0]   y2,
    output wire [2*W-1:0]   y3
);

    localparam integer LOG2D = LOG2N - 2*STAGE - 2;
    localparam integer D     = 1 << LOG2D;                    // n = 0 .. D-1
    localparam integer N0    = ((D - 1)*(4*STAGE + 1)) % D;   // n after reset = (-B_s) mod D

    // 3n is a counter of its own (step 3, back to 0 together with n), so that every ROM
    // address is a register output and no adder sits in front of the table
    reg [LOG2D+1:0] n3;
    always @(posedge clk) begin
        if (rst)     n3 <= 3*N0;
        else if (ce) n3 <= (n_idx[LOG2D-1:0] == {LOG2D{1'b1}}) ? {(LOG2D+2){1'b0}} : n3 + 2'd3;
    end

    // ROM addresses e_m = n * m * 4^STAGE  (all below 3N/4)
    wire [LOG2N-1:0] e1 = n_idx << (2*STAGE);
    wire [LOG2N-1:0] e2 = n_idx << (2*STAGE + 1);
    wire [LOG2N-1:0] e3 = {{(2*STAGE){1'b0}}, n3} << (2*STAGE);

    // W^0 bypass flag, aligned with the butterfly outputs
    reg bypass_q;
    always @(posedge clk) begin
        if (ce_op) bypass_q <= (n_idx == {LOG2N{1'b0}});
    end

    // lane 0: no multiplier, match the two-cycle multiplier latency
    reg [2*W-1:0] l0_d1;
    reg [2*W-1:0] l0_d2;
    always @(posedge clk) begin
        if (ce) begin
            l0_d1 <= x0;
            l0_d2 <= l0_d1;
        end
    end
    assign y0 = l0_d2;

    wire signed [T-1:0] w1r, w1i, w2r, w2i, w3r, w3i;

    twiddle_rom #(.LOG2N(LOG2N), .T(T), .TW_FILE(TW_FILE)) u_rom1 (
        .clk(clk), .ce(ce_op), .addr(e1), .wr(w1r), .wi(w1i));
    twiddle_rom #(.LOG2N(LOG2N), .T(T), .TW_FILE(TW_FILE)) u_rom2 (
        .clk(clk), .ce(ce_op), .addr(e2), .wr(w2r), .wi(w2i));
    twiddle_rom #(.LOG2N(LOG2N), .T(T), .TW_FILE(TW_FILE)) u_rom3 (
        .clk(clk), .ce(ce_op), .addr(e3), .wr(w3r), .wi(w3i));

    cmul_twiddle #(.W(W), .T(T)) u_mul1 (
        .clk(clk), .ce(ce), .x(x1), .wr(w1r), .wi(w1i), .bypass(bypass_q), .y(y1));
    cmul_twiddle #(.W(W), .T(T)) u_mul2 (
        .clk(clk), .ce(ce), .x(x2), .wr(w2r), .wi(w2i), .bypass(bypass_q), .y(y2));
    cmul_twiddle #(.W(W), .T(T)) u_mul3 (
        .clk(clk), .ce(ce), .x(x3), .wr(w3r), .wi(w3i), .bypass(bypass_q), .y(y3));

endmodule
`default_nettype wire
