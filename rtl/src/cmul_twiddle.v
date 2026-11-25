`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// cmul_twiddle -- y = x * w for a W-bit data word and a T-bit twiddle factor.
//
//   cycle 1 : four exact products        p = x * w            (W+T bits)
//   cycle 2 : s = p_rr - p_ii, p_ri + p_ir                    (W+T+1 bits)
//             q = (s + 2^(T-2)) >>> (T-1)  (round half up to Q1.(W-1))
//             y = saturate_W(q), or y = x when bypass (w = W^0 = 1)
//
// The twiddle W^0 = 1 is not representable in Q1.(T-1); the bypass input
// passes the data through instead, so the n = 0 butterfly outputs are exact.
// Saturation guards inputs outside the unit circle (|x| > 1), where a rotation
// can grow a component by up to sqrt(2); quantised twiddles may exceed unit
// magnitude by a fraction of an LSB, so full-scale data on the unit circle can
// (rarely) clip by one LSB.  Latency: 2 cycles.
// =============================================================================
module cmul_twiddle #(
    parameter integer W = 16,
    parameter integer T = 16
) (
    input  wire                clk,
    input  wire                ce,
    input  wire [2*W-1:0]      x,
    input  wire signed [T-1:0] wr,
    input  wire signed [T-1:0] wi,
    input  wire                bypass,
    output reg  [2*W-1:0]      y
);

    wire signed [W-1:0] xr = x[2*W-1:W];
    wire signed [W-1:0] xi = x[W-1:0];

    // ---- cycle 1: exact products (maps onto DSP48 multipliers)
    reg signed [W+T-1:0] p_rr;
    reg signed [W+T-1:0] p_ii;
    reg signed [W+T-1:0] p_ri;
    reg signed [W+T-1:0] p_ir;
    reg        [2*W-1:0] x_d;
    reg                  bypass_d;
    always @(posedge clk) begin
        if (ce) begin
            p_rr     <= xr * wr;
            p_ii     <= xi * wi;
            p_ri     <= xr * wi;
            p_ir     <= xi * wr;
            x_d      <= x;
            bypass_d <= bypass;
        end
    end

    // ---- cycle 2: sum, round half up, saturate
    wire signed [W+T:0] s_r = p_rr - p_ii;
    wire signed [W+T:0] s_i = p_ri + p_ir;
    wire signed [W+T:0] rnd = {{(W+2){1'b0}}, 1'b1, {(T-2){1'b0}}};   // 2^(T-2)
    wire signed [W+T:0] q_r = (s_r + rnd) >>> (T-1);
    wire signed [W+T:0] q_i = (s_i + rnd) >>> (T-1);

    // q fits in W bits iff its bits [W+T : W-1] are all equal
    wire ok_r = (q_r[W+T:W-1] == {(T+2){1'b0}}) || (q_r[W+T:W-1] == {(T+2){1'b1}});
    wire ok_i = (q_i[W+T:W-1] == {(T+2){1'b0}}) || (q_i[W+T:W-1] == {(T+2){1'b1}});
    localparam [W-1:0] POS_MAX = {1'b0, {(W-1){1'b1}}};
    localparam [W-1:0] NEG_MIN = {1'b1, {(W-1){1'b0}}};
    wire [W-1:0] sat_r = ok_r ? q_r[W-1:0] : (q_r[W+T] ? NEG_MIN : POS_MAX);
    wire [W-1:0] sat_i = ok_i ? q_i[W-1:0] : (q_i[W+T] ? NEG_MIN : POS_MAX);

    always @(posedge clk) begin
        if (ce) y <= bypass_d ? x_d : {sat_r, sat_i};
    end

endmodule
`default_nettype wire
