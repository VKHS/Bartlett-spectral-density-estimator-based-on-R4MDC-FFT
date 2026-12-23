`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// fv_delay_commutator -- proof obligation for delay_commutator.
//
//   Let ph count the cycles of a block of 4 D cycles and sel = floor(ph / D).
//   The unit transposes the 4 x 4 array of D-word chunks: the word that enters
//   lane p at offset i of chunk c leaves lane c at offset i of chunk p, and the
//   whole block is delayed by 3 D + 1 cycles.  Equivalently, at output time
//        out_c(t) = in_p(t - (3 D + 1) - (p - c) D),
//        p = floor((t - 3 D - 1) / D) mod 4.
//   The delays lie between 1 and 6 D + 1, so the reference is four tapped
//   shift registers and a multiplexer.  The unit only moves words, hence the
//   proof for WIDTH = 1 carries over to every width.
//
//   Second property: with ce = 0 no output changes.
// =============================================================================
module fv_delay_commutator #(
    parameter integer WIDTH = 1,
    parameter integer D     = 4,
    parameter integer STALL = 0          // 0: transposition with ce = 1; 1: hold with ce = 0
) (
    input wire             clk,
    input wire             ce,
    input wire [WIDTH-1:0] in0,
    input wire [WIDTH-1:0] in1,
    input wire [WIDTH-1:0] in2,
    input wire [WIDTH-1:0] in3
);
    localparam integer L = 6*D + 1;                       // longest delay
    reg  [15:0] ph = 16'd0;                               // cycle within the block of 4 D
    wire [1:0]  sel = ph / D;
    wire        en  = (STALL == 0) ? 1'b1 : ce;
    always @(posedge clk) if (en) ph <= (ph == 4*D - 1) ? 16'd0 : ph + 1'b1;

    wire [WIDTH-1:0] o0, o1, o2, o3;
    delay_commutator #(.WIDTH(WIDTH), .D(D)) dut (
        .clk(clk), .ce(en), .sel(sel), .in0(in0), .in1(in1), .in2(in2), .in3(in3),
        .out0(o0), .out1(o1), .out2(o2), .out3(o3));

    // history: h?[k*WIDTH +: WIDTH] = in?(t - 1 - k)
    reg [L*WIDTH-1:0] h0, h1, h2, h3;
    reg [15:0]        age = 16'd0;
    always @(posedge clk) begin
        h0 <= {h0, in0};  h1 <= {h1, in1};  h2 <= {h2, in2};  h3 <= {h3, in3};
        if (age != L) age <= age + 1'b1;
    end
    wire [WIDTH-1:0] po0 = o0, po1 = o1, po2 = o2, po3 = o3;
    reg  [WIDTH-1:0] pq0, pq1, pq2, pq3;
    reg              pce = 1'b1, seen = 1'b0;
    always @(posedge clk) begin
        pq0 <= po0;  pq1 <= po1;  pq2 <= po2;  pq3 <= po3;  pce <= en;  seen <= 1'b1;
    end

    // chunk index at the output, p = floor((t - 3 D - 1) / D) mod 4 = floor((t + D - 1) / D) mod 4
    wire [15:0] po = (ph + D - 1) / D;
    wire [1:0]  p  = po[1:0];

    // delay 3 D + 1 + (p - c) D = history index 3 D + (p - c) D
    function [WIDTH-1:0] past(input [1:0] pi, input integer c);
        integer pp;
        begin
            past = {WIDTH{1'b0}};
            for (pp = 0; pp < 4; pp = pp + 1)
                if (pi == pp)
                    case (pp)
                        0: past = h0[(3*D + (0 - c)*D)*WIDTH +: WIDTH];
                        1: past = h1[(3*D + (1 - c)*D)*WIDTH +: WIDTH];
                        2: past = h2[(3*D + (2 - c)*D)*WIDTH +: WIDTH];
                        default: past = h3[(3*D + (3 - c)*D)*WIDTH +: WIDTH];
                    endcase
        end
    endfunction

    generate
        if (STALL == 0) begin : g_transpose
            always @* begin
                assume (ph < 4*D);
                if (age == L) begin
                    assert (o0 == past(p, 0));
                    assert (o1 == past(p, 1));
                    assert (o2 == past(p, 2));
                    assert (o3 == past(p, 3));
                end
            end
        end else begin : g_hold
            always @* if (seen && !pce) begin
                assert ({o0, o1, o2, o3} == {pq0, pq1, pq2, pq3});
            end
        end
    endgenerate
endmodule
`default_nettype wire
