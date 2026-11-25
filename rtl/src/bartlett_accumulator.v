`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// bartlett_accumulator -- the two units the Bartlett estimator adds to the
// FFT engine: a |.|^2 unit and an accumulator, four lanes wide.
//
//   P0  FFT beat (4 lanes)        frame f of the running average, beat tau
//   P1  squares Yr^2, Yi^2        accumulator read  mem_q[tau]
//   P2  |Y|^2 = Yr^2 + Yi^2       sum = (f == 0) ? |Y|^2 : mem_q[tau] + |Y|^2
//                                 mem_q[tau] <= sum
//   P3  output register           valid when f == K-1  (K = N)
//
// With the safe-scaled engine (Y = X/N) and K = N frames, sum = 1/(K N) *
// sum_i |X_i[k]|^2 is the Bartlett PSD itself: no divider, no rescaling.  The
// first frame overwrites the memory, so there is no clear phase and the next
// estimate starts in the very next frame (no dead time).
//
// Lane q, beat tau holds bin k = q * N/4 + digitrev4(tau).  Each lane owns an
// N/4-word bank of 2W + log2(N) bits.
// =============================================================================
module bartlett_accumulator #(
    parameter integer LOG4N = 3,
    parameter integer W     = 16
) (
    input  wire                        clk,
    input  wire                        rst,
    input  wire                        ce,
    input  wire [8*W-1:0]              y,
    input  wire                        y_valid,
    input  wire [2*LOG4N-3:0]          y_tau,
    output reg                         psd_valid,
    output reg                         psd_last,
    output wire [4*2*LOG4N-1:0]        psd_bin,   // lane q at [q*LOG2N +: LOG2N]
    output wire [4*(2*W+2*LOG4N)-1:0]  psd        // lane q at [q*AW +: AW]
);

    localparam integer LOG2N = 2*LOG4N;
    localparam integer N     = 1 << LOG2N;
    localparam integer Q     = N / 4;
    localparam integer TW    = LOG2N - 2;        // beat-index width
    localparam integer PW    = 2*W;              // |Y|^2 width
    localparam integer AW    = 2*W + LOG2N;      // accumulator width

    // ---- frame counter of the running average (K = N frames)
    reg [LOG2N-1:0] frame;
    always @(posedge clk) begin
        if (rst)
            frame <= {LOG2N{1'b0}};
        else if (ce && y_valid && (y_tau == {TW{1'b1}}))
            frame <= frame + 1'b1;
    end
    wire first = (frame == {LOG2N{1'b0}});
    wire last  = (frame == {LOG2N{1'b1}});

    // ---- control pipeline P0 -> P1 -> P2
    reg          v1, v2;
    reg          f1, f2, l1, l2;
    reg [TW-1:0] tau1, tau2;
    always @(posedge clk) begin
        if (rst) begin
            v1 <= 1'b0;
            v2 <= 1'b0;
        end else if (ce) begin
            v1 <= y_valid;
            v2 <= v1;
        end
    end
    always @(posedge clk) begin
        if (ce) begin
            f1   <= first;
            f2   <= f1;
            l1   <= last;
            l2   <= l1;
            tau1 <= y_tau;
            tau2 <= tau1;
        end
    end

    // ---- base-4 digit reversal of the beat index (bin = q*N/4 + rev(tau))
    wire [TW-1:0] tau_rev;
    genvar g;
    generate
        for (g = 0; g < LOG4N - 1; g = g + 1) begin : g_rev
            assign tau_rev[2*g +: 2] = tau2[2*(LOG4N-2-g) +: 2];
        end
    endgenerate

    // ---- four lanes: |.|^2 unit + accumulator bank
    genvar q;
    generate
        for (q = 0; q < 4; q = q + 1) begin : g_lane
            wire signed [W-1:0] yr = y[q*2*W + W +: W];
            wire signed [W-1:0] yi = y[q*2*W     +: W];

            // P1: squares
            reg [PW-1:0] sq_r;
            reg [PW-1:0] sq_i;
            always @(posedge clk) begin
                if (ce) begin
                    sq_r <= yr * yr;
                    sq_i <= yi * yi;
                end
            end

            // P1 -> P2: power word, synchronous bank read
            reg [PW-1:0] pw;
            reg [AW-1:0] mem [0:Q-1];
            reg [AW-1:0] rd;
            always @(posedge clk) begin
                if (ce) begin
                    pw <= sq_r + sq_i;
                    rd <= mem[tau1];
                end
            end

            // P2: accumulate; the first frame of an estimate overwrites
            wire [AW-1:0] pw_ext = {{(AW-PW){1'b0}}, pw};
            wire [AW-1:0] sum    = f2 ? pw_ext : (rd + pw_ext);
            always @(posedge clk) begin
                if (ce && v2) mem[tau2] <= sum;
            end

            // P3: output register
            reg [AW-1:0]    psd_q;
            reg [LOG2N-1:0] bin_q;
            always @(posedge clk) begin
                if (ce) begin
                    psd_q <= sum;
                    bin_q <= q*Q + tau_rev;
                end
            end
            assign psd[q*AW +: AW]          = psd_q;
            assign psd_bin[q*LOG2N +: LOG2N] = bin_q;
        end
    endgenerate

    // ---- output strobes (one clock per beat, also when ce has gaps)
    always @(posedge clk) begin
        if (rst) begin
            psd_valid <= 1'b0;
            psd_last  <= 1'b0;
        end else begin
            psd_valid <= ce && v2 && l2;
            psd_last  <= ce && v2 && l2 && (tau2 == {TW{1'b1}});
        end
    end

endmodule
`default_nettype wire
