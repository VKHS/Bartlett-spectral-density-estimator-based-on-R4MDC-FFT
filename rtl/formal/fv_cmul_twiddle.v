`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// fv_cmul_twiddle -- proof obligation for cmul_twiddle.
//
//   Two cycles after the operands, y equals
//        clamp( floor( (x * w) / 2^(T-1) + 1/2 ) )      to [-2^(W-1), 2^(W-1)-1]
//   per component, or x itself when bypass was set.
//
// The reference forms its own products and compares with the limits instead of
// inspecting sign bits.  Multipliers are hard for a SAT solver, so
// rtl/scripts/run_formal.py first merges the identical products of design and
// reference and then replaces them by free values within the range of a W x T
// multiplier, |p| <= 2^(W-1) 2^(T-1).  The property is thus proved for every
// value the multipliers can deliver.  The bound matters: with four arbitrary
// (W+T)-bit numbers the sum plus the rounding constant would not fit into the
// W+T+1 bits of the design.
// =============================================================================
module fv_cmul_twiddle #(
    parameter integer W = 16,
    parameter integer T = 16
) (
    input wire                clk,
    input wire [2*W-1:0]      x,
    input wire signed [T-1:0] wr,
    input wire signed [T-1:0] wi,
    input wire                bypass
);
    wire [2*W-1:0] y;
    cmul_twiddle #(.W(W), .T(T)) dut (.clk(clk), .ce(1'b1), .x(x), .wr(wr), .wi(wi), .bypass(bypass), .y(y));

    localparam integer G = W + T + 3;
    localparam signed [G-1:0] HALF = 1 <<< (T-2);
    localparam signed [G-1:0] MAXV = (1 <<< (W-1)) - 1;
    localparam signed [G-1:0] MINV = -(1 <<< (W-1));

    wire signed [W-1:0]   xr = x[2*W-1:W], xi = x[W-1:0];
    wire signed [W+T-1:0] m_rr = xr * wr, m_ii = xi * wi, m_ri = xr * wi, m_ir = xi * wr;

    localparam signed [G-1:0] PMAX = 1 <<< (W+T-2);     // (-2^(W-1)) * (-2^(T-1))
    always @* begin
        assume (m_rr <= PMAX);  assume (m_rr >= -PMAX);
        assume (m_ii <= PMAX);  assume (m_ii >= -PMAX);
        assume (m_ri <= PMAX);  assume (m_ri >= -PMAX);
        assume (m_ir <= PMAX);  assume (m_ir >= -PMAX);
    end

    reg signed [G-1:0] s_r, s_i;
    reg [2*W-1:0]      x_d, x_dd;
    reg                b_d, b_dd;
    reg signed [G-1:0] q_r, q_i;
    reg [1:0]          seen = 2'd0;
    always @(posedge clk) begin
        if (seen != 2'd2) seen <= seen + 1'b1;
        s_r <= m_rr - m_ii;             s_i <= m_ri + m_ir;
        x_d <= x;                       b_d <= bypass;
        q_r <= (s_r + HALF) >>> (T-1);  q_i <= (s_i + HALF) >>> (T-1);
        x_dd <= x_d;                    b_dd <= b_d;
    end
    wire signed [G-1:0] c_r = (q_r > MAXV) ? MAXV : (q_r < MINV) ? MINV : q_r;
    wire signed [G-1:0] c_i = (q_i > MAXV) ? MAXV : (q_i < MINV) ? MINV : q_i;

    always @* if (seen == 2'd2) begin
        assert (y == (b_dd ? x_dd : {c_r[W-1:0], c_i[W-1:0]}));
    end
endmodule
`default_nettype wire
