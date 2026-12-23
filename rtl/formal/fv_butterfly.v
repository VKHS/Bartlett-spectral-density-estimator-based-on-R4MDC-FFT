`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// fv_butterfly -- proof obligation for r4_butterfly.
//
//   For ALL operands the four outputs equal the radix-4 DIF butterfly of the
//   operands divided by four (floor), evaluated with three guard bits.  The
//   W-bit adders of the design therefore never overflow.
//
// Checked by rtl/scripts/run_formal.py (Yosys sat).
// =============================================================================
module fv_butterfly #(
    parameter integer W = 16
) (
    input wire           clk,
    input wire [2*W-1:0] a,
    input wire [2*W-1:0] b,
    input wire [2*W-1:0] c,
    input wire [2*W-1:0] d
);
    wire [2*W-1:0] x0, x1, x2, x3;
    r4_butterfly #(.W(W)) dut (
        .clk(clk), .ce(1'b1), .a(a), .b(b), .c(c), .d(d), .x0(x0), .x1(x1), .x2(x2), .x3(x3));

    localparam integer G = W + 3;                     // guard bits: no overflow possible here
    wire signed [W-1:0] ar = a[2*W-1:W], ai = a[W-1:0], br = b[2*W-1:W], bi = b[W-1:0];
    wire signed [W-1:0] cr = c[2*W-1:W], ci = c[W-1:0], dr = d[2*W-1:W], di = d[W-1:0];
    wire signed [G-1:0] qar = ar >>> 2, qai = ai >>> 2, qbr = br >>> 2, qbi = bi >>> 2;
    wire signed [G-1:0] qcr = cr >>> 2, qci = ci >>> 2, qdr = dr >>> 2, qdi = di >>> 2;

    reg signed [G-1:0] e0r, e0i, e1r, e1i, e2r, e2i, e3r, e3i;
    reg                seen = 1'b0;
    always @(posedge clk) begin
        seen <= 1'b1;
        e0r <= qar + qbr + qcr + qdr;   e0i <= qai + qbi + qci + qdi;      // a + b + c + d
        e1r <= qar + qbi - qcr - qdi;   e1i <= qai - qbr - qci + qdr;      // a - jb - c + jd
        e2r <= qar - qbr + qcr - qdr;   e2i <= qai - qbi + qci - qdi;      // a - b + c - d
        e3r <= qar - qbi - qcr + qdi;   e3i <= qai + qbr - qci - qdr;      // a + jb - c - jd
    end

    wire signed [W-1:0] y0r = x0[2*W-1:W], y0i = x0[W-1:0], y1r = x1[2*W-1:W], y1i = x1[W-1:0];
    wire signed [W-1:0] y2r = x2[2*W-1:W], y2i = x2[W-1:0], y3r = x3[2*W-1:W], y3i = x3[W-1:0];
    always @* if (seen) begin
        assert (y0r == e0r);  assert (y0i == e0i);
        assert (y1r == e1r);  assert (y1i == e1i);
        assert (y2r == e2r);  assert (y2i == e2i);
        assert (y3r == e3r);  assert (y3i == e3i);
    end
endmodule
`default_nettype wire
