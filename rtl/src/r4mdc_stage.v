`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// r4mdc_stage -- R4MDC stage s >= 1: delay commutator, safe-scaled radix-4
// butterfly and (except in the last stage) three twiddle multipliers.
//
//   D_s   = N / 4^(s+1)                      delay unit / butterfly span
//   T_s   = N - 4 D_s + 4 s                  commutator reference cycle
//   B_s   = N - D_s + 4 s + 1  (= T_s + 3 D_s + 1)  butterfly reference cycle
//   sel   = floor((t - T_s) / D_s) mod 4     switch state
//   n     = (t - B_s) mod D_s                twiddle index
// Outputs are valid in cycle B_s + 3 (B_s + 1 for the last stage).
// GATE_IDLE = 1 enables the butterfly and the coefficient registers only while
// the operands are valid, i.e. while (t - B_s) mod N < N/4.
// =============================================================================
module r4mdc_stage #(
    parameter integer LOG4N   = 3,
    parameter integer W       = 16,
    parameter integer T       = 16,
    parameter integer STAGE   = 1,
    parameter         TW_FILE = "tw_N64_T16.mem",
    parameter integer GATE_IDLE = 0
) (
    input  wire               clk,
    input  wire               rst,
    input  wire               ce,
    input  wire [2*W-1:0]     x0,
    input  wire [2*W-1:0]     x1,
    input  wire [2*W-1:0]     x2,
    input  wire [2*W-1:0]     x3,
    output wire [2*W-1:0]     y0,
    output wire [2*W-1:0]     y1,
    output wire [2*W-1:0]     y2,
    output wire [2*W-1:0]     y3
);

    localparam integer LOG2N = 2*LOG4N;
    localparam integer N     = 1 << LOG2N;
    localparam integer LOG2D = 2*(LOG4N - STAGE - 1);
    localparam integer D     = 1 << LOG2D;
    localparam integer TS    = N - 4*D + 4*STAGE;
    localparam integer BS    = N - D + 4*STAGE + 1;

    // ---- phases (t - T_s) mod N and (t - B_s) mod N
    reg [LOG2N-1:0] t_dc;
    reg [LOG2N-1:0] t_bf;
    always @(posedge clk) begin
        if (rst) begin
            t_dc <= -TS;
            t_bf <= -BS;
        end else if (ce) begin
            t_dc <= t_dc + 1'b1;
            t_bf <= t_bf + 1'b1;
        end
    end

    // ---- delay commutator
    wire [1:0]       sel  = t_dc[LOG2D+1:LOG2D];
    wire [2*W-1:0]   c0, c1, c2, c3;
    delay_commutator #(.WIDTH(2*W), .D(D)) u_dc (
        .clk(clk), .ce(ce), .sel(sel),
        .in0(x0), .in1(x1), .in2(x2), .in3(x3),
        .out0(c0), .out1(c1), .out2(c2), .out3(c3));

    // ---- operand window of the butterfly
    wire             active = (t_bf[LOG2N-1:LOG2N-2] == 2'b00);
    wire             ce_op  = ce && (active || (GATE_IDLE == 0));

    // ---- safe-scaled radix-4 butterfly on elements n, n+D, n+2D, n+3D
    wire [2*W-1:0] bf0, bf1, bf2, bf3;
    r4_butterfly #(.W(W)) u_bf (
        .clk(clk), .ce(ce_op), .a(c0), .b(c1), .c(c2), .d(c3),
        .x0(bf0), .x1(bf1), .x2(bf2), .x3(bf3));

    generate
        if (STAGE < LOG4N - 1) begin : g_twiddle
            wire [LOG2N-1:0] n_idx = t_bf & (D - 1);
            r4_twiddle_stage #(.LOG2N(LOG2N), .W(W), .T(T), .STAGE(STAGE), .TW_FILE(TW_FILE)) u_tw (
                .clk(clk), .rst(rst), .ce(ce), .ce_op(ce_op), .n_idx(n_idx),
                .x0(bf0), .x1(bf1), .x2(bf2), .x3(bf3),
                .y0(y0), .y1(y1), .y2(y2), .y3(y3));
        end else begin : g_last
            // size-4 sub-transforms: no twiddles after the last butterfly
            assign y0 = bf0;
            assign y1 = bf1;
            assign y2 = bf2;
            assign y3 = bf3;
        end
    endgenerate

endmodule
`default_nettype wire
