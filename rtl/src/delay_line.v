`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// delay_line -- DEPTH-cycle delay: clock-enabled shift register without reset.
//
// DEPTH = 0 degenerates to a wire.  Having no reset and a single clock enable,
// the shift register maps onto SRL16/SRL32 primitives on 7-series FPGAs
// (one LUT per bit for up to 32 stages).
// =============================================================================
module delay_line #(
    parameter integer WIDTH = 32,
    parameter integer DEPTH = 4
) (
    input  wire             clk,
    input  wire             ce,
    input  wire [WIDTH-1:0] din,
    output wire [WIDTH-1:0] dout
);

    generate
        if (DEPTH == 0) begin : g_wire
            assign dout = din;
        end else begin : g_srl
            reg [WIDTH-1:0] sr [0:DEPTH-1];
            integer i;
            always @(posedge clk) begin
                if (ce) begin
                    sr[0] <= din;
                    for (i = 1; i < DEPTH; i = i + 1)
                        sr[i] <= sr[i-1];
                end
            end
            assign dout = sr[DEPTH-1];
        end
    endgenerate

endmodule
`default_nettype wire
