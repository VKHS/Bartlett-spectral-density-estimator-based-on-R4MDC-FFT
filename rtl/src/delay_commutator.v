`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// delay_commutator -- the data-reordering unit between two R4MDC stages.
//
//                              +--------+
//   in0 ---------------------->|        |---[3D]---> out0
//   in1 ---[ D]--------------->|  4x4   |---[2D]---> out1
//   in2 ---[2D]--------------->| rotate |---[ D]---> out2
//   in3 ---[3D]--------------->| switch |----------> out3
//                              +--------+
//                          output q <- input (sel - q) mod 4
//
// With sel = floor((t - T_s)/D) mod 4 the unit transposes every 4 x 4 block
// of D-sample chunks: lane p carries chunk c of sub-transform p on input and
// lane c carries chunk p of it on output, so the next butterfly sees elements
// n, n+D, n+2D, n+3D of one sub-transform at the same time.  Every path is
// delayed by 3D + 1 cycles (the +1 is the switch register).  Storage: 12 D
// words + 4 switch registers.
// =============================================================================
module delay_commutator #(
    parameter integer WIDTH = 32,
    parameter integer D     = 4
) (
    input  wire             clk,
    input  wire             ce,
    input  wire [1:0]       sel,
    input  wire [WIDTH-1:0] in0,
    input  wire [WIDTH-1:0] in1,
    input  wire [WIDTH-1:0] in2,
    input  wire [WIDTH-1:0] in3,
    output wire [WIDTH-1:0] out0,
    output wire [WIDTH-1:0] out1,
    output wire [WIDTH-1:0] out2,
    output wire [WIDTH-1:0] out3
);

    // ---- input delays 0, D, 2D, 3D
    wire [WIDTH-1:0] d0, d1, d2, d3;
    assign d0 = in0;
    delay_line #(.WIDTH(WIDTH), .DEPTH(D))   u_in1 (.clk(clk), .ce(ce), .din(in1), .dout(d1));
    delay_line #(.WIDTH(WIDTH), .DEPTH(2*D)) u_in2 (.clk(clk), .ce(ce), .din(in2), .dout(d2));
    delay_line #(.WIDTH(WIDTH), .DEPTH(3*D)) u_in3 (.clk(clk), .ce(ce), .din(in3), .dout(d3));

    // ---- rotating 4x4 switch (registered)
    reg [WIDTH-1:0] s0, s1, s2, s3;
    always @(posedge clk) begin
        if (ce) begin
            case (sel)
                2'd0: begin s0 <= d0; s1 <= d3; s2 <= d2; s3 <= d1; end
                2'd1: begin s0 <= d1; s1 <= d0; s2 <= d3; s3 <= d2; end
                2'd2: begin s0 <= d2; s1 <= d1; s2 <= d0; s3 <= d3; end
                default: begin s0 <= d3; s1 <= d2; s2 <= d1; s3 <= d0; end
            endcase
        end
    end

    // ---- output delays 3D, 2D, D, 0
    delay_line #(.WIDTH(WIDTH), .DEPTH(3*D)) u_out0 (.clk(clk), .ce(ce), .din(s0), .dout(out0));
    delay_line #(.WIDTH(WIDTH), .DEPTH(2*D)) u_out1 (.clk(clk), .ce(ce), .din(s1), .dout(out1));
    delay_line #(.WIDTH(WIDTH), .DEPTH(D))   u_out2 (.clk(clk), .ce(ce), .din(s2), .dout(out2));
    assign out3 = s3;

endmodule
`default_nettype wire
