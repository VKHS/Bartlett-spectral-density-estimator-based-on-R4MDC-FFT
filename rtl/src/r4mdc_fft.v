`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// r4mdc_fft -- N-point radix-4 multi-path delay commutator FFT, N = 4^LOG4N,
// with the modified safe scaling of the Bartlett estimator (every butterfly
// divides its inputs by four, so Y = DFT{x} / N).
//
//   x --> [in reg] --> stage 0 --> stage 1 --> ... --> stage S-1 --> 4 lanes
//
// One complex sample enters per clock-enabled cycle (ce = input valid); the
// whole pipeline, counters included, advances only when ce is high, so gaps
// in the input stream are absorbed without control logic.
//
// Output protocol: in cycles with ce = 1 and y_valid = 1, lane q carries
//      Y[k],  k = q * N/4 + digitrev4(y_tau)          (y_tau = 0 .. N/4-1)
// i.e. a frame leaves in N/4 consecutive beats of four bins each.
// Latency: the first beat of frame 0 is presented N + 4*LOG4N - 3 cycles after
// sample 0 of frame 0 (cycle t counts clock-enabled cycles from reset).
// =============================================================================
module r4mdc_fft #(
    parameter integer LOG4N   = 3,
    parameter integer W       = 16,
    parameter integer T       = 16,
    parameter         TW_FILE = "tw_N64_T16.mem",
    parameter integer GATE_IDLE = 0
) (
    input  wire                 clk,
    input  wire                 rst,
    input  wire                 ce,
    input  wire signed [W-1:0]  x_re,
    input  wire signed [W-1:0]  x_im,
    output wire [8*W-1:0]       y,         // lane q at y[q*2W +: 2W] = {re, im}
    output wire                 y_valid,
    output wire [2*LOG4N-3:0]   y_tau
);

    localparam integer LOG2N = 2*LOG4N;
    localparam integer N     = 1 << LOG2N;
    localparam integer LW    = 2*W;
    localparam integer LAT   = N + 4*LOG4N - 3;

    // ---- control: every unit owns a modulo-N phase counter that reset presets
    //      to minus its reference cycle, so "t - reference" is a register output
    //      and no subtractor sits in front of the switches and the twiddle ROMs.
    //      Here: phase of the output frame and start-up counter.
    reg [LOG2N-1:0] pos;      // (t - LAT) mod N
    reg [LOG2N:0]   warm;     // min(t, LAT)
    always @(posedge clk) begin
        if (rst) begin
            pos  <= -LAT;
            warm <= {(LOG2N+1){1'b0}};
        end else if (ce) begin
            pos <= pos + 1'b1;
            if (warm != LAT) warm <= warm + 1'b1;
        end
    end

    // ---- input register
    reg [LW-1:0] x_q;
    always @(posedge clk) begin
        if (ce) x_q <= {x_re, x_im};
    end

    // ---- stage chain: stage s drives chain[(4s+q)*LW +: LW], q = 0..3
    wire [LOG4N*4*LW-1:0] chain;

    genvar s;
    generate
        for (s = 0; s < LOG4N; s = s + 1) begin : g_stage
            if (s == 0) begin : g_first
                r4mdc_stage0 #(.LOG4N(LOG4N), .W(W), .T(T), .TW_FILE(TW_FILE), .GATE_IDLE(GATE_IDLE)) u_stage (
                    .clk(clk), .rst(rst), .ce(ce), .x(x_q),
                    .y0(chain[0*LW +: LW]), .y1(chain[1*LW +: LW]),
                    .y2(chain[2*LW +: LW]), .y3(chain[3*LW +: LW]));
            end else begin : g_next
                r4mdc_stage #(.LOG4N(LOG4N), .W(W), .T(T), .STAGE(s), .TW_FILE(TW_FILE), .GATE_IDLE(GATE_IDLE)) u_stage (
                    .clk(clk), .rst(rst), .ce(ce),
                    .x0(chain[((s-1)*4+0)*LW +: LW]), .x1(chain[((s-1)*4+1)*LW +: LW]),
                    .x2(chain[((s-1)*4+2)*LW +: LW]), .x3(chain[((s-1)*4+3)*LW +: LW]),
                    .y0(chain[(s*4+0)*LW +: LW]),     .y1(chain[(s*4+1)*LW +: LW]),
                    .y2(chain[(s*4+2)*LW +: LW]),     .y3(chain[(s*4+3)*LW +: LW]));
            end
        end
    endgenerate

    assign y = chain[(LOG4N-1)*4*LW +: 4*LW];

    // ---- frame window of the last stage: N/4 beats out of every N cycles
    assign y_valid = (warm == LAT) && (pos < (N/4));
    assign y_tau   = pos[LOG2N-3:0];

endmodule
`default_nettype wire
