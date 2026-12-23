`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// r4_butterfly_variants -- the scaler variants compared in E6.
//
//   MODE 0  floor_in   a/4 truncated before W-bit adders      (rtl/src/r4_butterfly.v)
//   MODE 1  round_in   a/4 rounded half up before the adders, outputs saturated
//   MODE 2  floor_out  (W+2)-bit adders, output/4 truncated
//   MODE 3  round_out  (W+2)-bit adders, output/4 rounded half up, saturated
//   MODE 4  carry_in   MODE 0 with a carry-in of 1 on the last adder of X0: cancels
//                      1 of the 1.5 LSB that truncation takes from X0, for free
//
// Same ports and latency (one register stage) as the butterfly of the design.
// Used for resource counts only; the estimator in rtl/src is MODE 0.
// =============================================================================
module r4_butterfly_variants #(
    parameter integer W    = 16,
    parameter integer MODE = 0
) (
    input  wire           clk,
    input  wire           ce,
    input  wire [2*W-1:0] a,
    input  wire [2*W-1:0] b,
    input  wire [2*W-1:0] c,
    input  wire [2*W-1:0] d,
    output reg  [8*W-1:0] y          // {X3, X2, X1, X0}, each {re, im}
);
    localparam integer G = W + 3;    // wide enough for every intermediate value

    // ---- input side: scale or sign-extend
    function signed [G-1:0] prep(input [W-1:0] v);
        reg signed [G-1:0] e;
        begin
            e = {{(G-W){v[W-1]}}, v};
            prep = ((MODE == 0) || (MODE == 4)) ? (e >>> 2) : (MODE == 1) ? ((e + 2) >>> 2) : e;
        end
    endfunction

    // ---- output side: scale, saturate
    localparam signed [G-1:0] HI = (1 <<< (W-1)) - 1;
    localparam signed [G-1:0] LO = -(1 <<< (W-1));
    function [W-1:0] post(input signed [G-1:0] v);
        reg signed [G-1:0] s;
        begin
            s = (MODE == 2) ? (v >>> 2) : (MODE == 3) ? ((v + 2) >>> 2) : v;
            if ((MODE == 1) || (MODE == 3))
                s = (s > HI) ? HI : (s < LO) ? LO : s;
            post = s[W-1:0];
        end
    endfunction

    wire signed [G-1:0] ar = prep(a[2*W-1:W]), ai = prep(a[W-1:0]);
    wire signed [G-1:0] br = prep(b[2*W-1:W]), bi = prep(b[W-1:0]);
    wire signed [G-1:0] cr = prep(c[2*W-1:W]), ci = prep(c[W-1:0]);
    wire signed [G-1:0] dr = prep(d[2*W-1:W]), di = prep(d[W-1:0]);

    wire signed [G-1:0] t0r = ar + cr, t0i = ai + ci, t1r = ar - cr, t1i = ai - ci;
    wire signed [G-1:0] t2r = br + dr, t2i = bi + di, t3r = br - dr, t3i = bi - di;

    always @(posedge clk) begin
        if (ce) begin
            // p - ~q = p + q + 1: the "+ 1" is the carry input of the chain
            y[0*W +: W] <= (MODE == 4) ? post(t0i - ~t2i) : post(t0i + t2i);
            y[1*W +: W] <= (MODE == 4) ? post(t0r - ~t2r) : post(t0r + t2r);
            y[2*W +: W] <= post(t1i - t3r);
            y[3*W +: W] <= post(t1r + t3i);
            y[4*W +: W] <= post(t0i - t2i);
            y[5*W +: W] <= post(t0r - t2r);
            y[6*W +: W] <= post(t1i + t3r);
            y[7*W +: W] <= post(t1r - t3i);
        end
    end
endmodule
`default_nettype wire
