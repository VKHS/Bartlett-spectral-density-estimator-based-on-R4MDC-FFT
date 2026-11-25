`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// r4_butterfly -- radix-4 DIF butterfly with the safe scaler in front.
//
//   a' = a/4, b' = b/4, c' = c/4, d' = d/4          (arithmetic shift by two)
//   X0 = a'+b'+c'+d'          X1 = (a'-c') - j(b'-d')
//   X2 = (a'+c')-(b'+d')      X3 = (a'-c') + j(b'-d')
//
// Built as two radix-2 levels; the -j / +j factors are operand swaps and sign
// changes, so the butterfly has no multiplier.  After the /4 scaler every
// component lies in [-2^(W-3), 2^(W-3)-1] and each output component is a sum
// of four such terms with at most two negations, hence it stays inside
// [-2^(W-1), 2^(W-1)-2]: the W-bit adders can never overflow and no guard bits
// are needed.  One register stage (outputs valid one cycle after the inputs).
//
// Complex words are packed {re[W-1:0], im[W-1:0]}.
// =============================================================================
module r4_butterfly #(
    parameter integer W = 16
) (
    input  wire           clk,
    input  wire           ce,
    input  wire [2*W-1:0] a,
    input  wire [2*W-1:0] b,
    input  wire [2*W-1:0] c,
    input  wire [2*W-1:0] d,
    output reg  [2*W-1:0] x0,
    output reg  [2*W-1:0] x1,
    output reg  [2*W-1:0] x2,
    output reg  [2*W-1:0] x3
);

    wire signed [W-1:0] ar = a[2*W-1:W];
    wire signed [W-1:0] ai = a[W-1:0];
    wire signed [W-1:0] br = b[2*W-1:W];
    wire signed [W-1:0] bi = b[W-1:0];
    wire signed [W-1:0] cr = c[2*W-1:W];
    wire signed [W-1:0] ci = c[W-1:0];
    wire signed [W-1:0] dr = d[2*W-1:W];
    wire signed [W-1:0] di = d[W-1:0];

    // ---- safe scaler: divide by four
    wire signed [W-1:0] qar = ar >>> 2;
    wire signed [W-1:0] qai = ai >>> 2;
    wire signed [W-1:0] qbr = br >>> 2;
    wire signed [W-1:0] qbi = bi >>> 2;
    wire signed [W-1:0] qcr = cr >>> 2;
    wire signed [W-1:0] qci = ci >>> 2;
    wire signed [W-1:0] qdr = dr >>> 2;
    wire signed [W-1:0] qdi = di >>> 2;

    // ---- first radix-2 level
    wire signed [W-1:0] t0r = qar + qcr;   // a + c
    wire signed [W-1:0] t0i = qai + qci;
    wire signed [W-1:0] t1r = qar - qcr;   // a - c
    wire signed [W-1:0] t1i = qai - qci;
    wire signed [W-1:0] t2r = qbr + qdr;   // b + d
    wire signed [W-1:0] t2i = qbi + qdi;
    wire signed [W-1:0] t3r = qbr - qdr;   // b - d
    wire signed [W-1:0] t3i = qbi - qdi;

    // ---- second radix-2 level (-j(b-d) = (t3i, -t3r))
    wire signed [W-1:0] y0r = t0r + t2r;
    wire signed [W-1:0] y0i = t0i + t2i;
    wire signed [W-1:0] y1r = t1r + t3i;
    wire signed [W-1:0] y1i = t1i - t3r;
    wire signed [W-1:0] y2r = t0r - t2r;
    wire signed [W-1:0] y2i = t0i - t2i;
    wire signed [W-1:0] y3r = t1r - t3i;
    wire signed [W-1:0] y3i = t1i + t3r;

    always @(posedge clk) begin
        if (ce) begin
            x0 <= {y0r, y0i};
            x1 <= {y1r, y1i};
            x2 <= {y2r, y2i};
            x3 <= {y3r, y3i};
        end
    end

endmodule
`default_nettype wire
