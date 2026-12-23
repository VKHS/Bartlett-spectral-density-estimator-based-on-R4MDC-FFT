`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// tb_bartlett_psd_r4mdc -- self-checking test bench.
//
// Reads the golden vectors written by python/scripts/gen_vectors.py from the
// current directory (rtl/scripts/run_iverilog.sh stages them):
//      in.mem       stimulus {re, im}
//      exp_fft.mem  every FFT beat (4 lanes) of every frame
//      exp_psd.mem  every PSD beat (4 lanes) of every estimate
//      exp_bin.mem  bin indices of the N/4 beats
//      twiddle.mem  twiddle ROM image for (N, T)
// and checks, bit for bit, the FFT tap and the PSD output.  GAPS = g (0 .. 7)
// de-asserts the input valid pseudo-randomly in g of 8 cycles to exercise the
// clock-enable path; GATE_IDLE is passed to the design.  Prints PASS / FAIL.
//
// Waveforms: compile with -DDUMP_VCD (add -DDUMP_STOP=<n> to stop dumping
// after n input samples).
// =============================================================================
module tb_bartlett_psd_r4mdc;

    parameter integer LOG4N = 3;
    parameter integer W     = 16;
    parameter integer T     = 16;
    parameter integer NEST  = 2;     // Bartlett estimates in the vector set
    parameter integer GAPS  = 1;     // idle eighths of in_valid (0 .. 7)
    parameter integer GATE_IDLE = 0; // operand gating of the arithmetic units

    localparam integer LOG2N  = 2*LOG4N;
    localparam integer N      = 1 << LOG2N;
    localparam integer Q      = N / 4;
    localparam integer AW     = 2*W + LOG2N;
    localparam integer NSAMP  = NEST*N*N;
    localparam integer NFBEAT = NEST*N*Q;
    localparam integer NPBEAT = NEST*Q;
    localparam integer FLUSH  = N + 64;
    localparam integer LAT    = N + 4*LOG4N - 3;

    // ---- clock (125 MHz) and reset
    reg clk = 1'b0;
    always #4 clk = ~clk;
    reg rst = 1'b1;

    // ---- DUT
    reg                 in_valid = 1'b0;
    reg  signed [W-1:0] in_re    = {W{1'b0}};
    reg  signed [W-1:0] in_im    = {W{1'b0}};
    wire                out_valid, out_last;
    wire [4*LOG2N-1:0]  out_bin;
    wire [4*AW-1:0]     out_psd;
    wire [8*W-1:0]      fft_y;
    wire                fft_valid;
    wire [LOG2N-3:0]    fft_tau;

    bartlett_psd_r4mdc #(.LOG4N(LOG4N), .W(W), .T(T), .TW_FILE("twiddle.mem"), .GATE_IDLE(GATE_IDLE)) dut (
        .clk(clk), .rst(rst),
        .in_valid(in_valid), .in_re(in_re), .in_im(in_im),
        .out_valid(out_valid), .out_last(out_last), .out_bin(out_bin), .out_psd(out_psd),
        .fft_y(fft_y), .fft_valid(fft_valid), .fft_tau(fft_tau));

    // ---- golden vectors
    reg [2*W-1:0]     in_mem  [0:NSAMP-1];
    reg [8*W-1:0]     fft_mem [0:NFBEAT-1];
    reg [4*AW-1:0]    psd_mem [0:NPBEAT-1];
    reg [4*LOG2N-1:0] bin_mem [0:Q-1];
    initial begin
        $readmemh("in.mem", in_mem);
        $readmemh("exp_fft.mem", fft_mem);
        $readmemh("exp_psd.mem", psd_mem);
        $readmemh("exp_bin.mem", bin_mem);
`ifdef DUMP_VCD
        $dumpfile("tb_bartlett_psd_r4mdc.vcd");
        $dumpvars(0, tb_bartlett_psd_r4mdc);
`ifdef DUMP_STOP
        wait (k_in >= `DUMP_STOP);
        $dumpoff;
`endif
`endif
    end

    // ---- stimulus: one sample per enabled cycle, optional idle cycles
    integer    k_in = 0;
    reg [15:0] lfsr = 16'hACE1;
    always @(posedge clk) begin
        if (rst) begin
            in_valid <= 1'b0;
        end else begin
            lfsr <= {lfsr[14:0], lfsr[15] ^ lfsr[13] ^ lfsr[12] ^ lfsr[10]};
            if ((k_in < NSAMP + FLUSH) && (lfsr[2:0] >= GAPS)) begin
                in_valid <= 1'b1;
                if (k_in < NSAMP) begin
                    in_re <= in_mem[k_in][2*W-1:W];
                    in_im <= in_mem[k_in][W-1:0];
                end else begin
                    in_re <= {W{1'b0}};
                    in_im <= {W{1'b0}};
                end
                k_in <= k_in + 1;
            end else begin
                in_valid <= 1'b0;
            end
        end
    end

    // ---- checkers
    integer ce_cycles = 0;       // clock-enabled cycles since reset
    integer clk_cycles = 0;      // clock cycles since reset
    integer clk_first = -1;      // clock cycle of the first FFT beat
    integer clk_last = 0;        // clock cycle of the last PSD beat
    integer fb = 0, pb = 0;      // FFT / PSD beats seen
    integer fft_err = 0, psd_err = 0;
    integer fft_first = -1;      // ce-cycle of the first FFT beat
    always @(posedge clk) begin
        if (!rst) begin
            if (in_valid && fft_valid) begin
                if (fft_first < 0) begin
                    fft_first = ce_cycles;
                    clk_first = clk_cycles;
                end
                if (fb < NFBEAT) begin
                    if ((fft_y !== fft_mem[fb]) || (fft_tau !== (fb % Q))) begin
                        if (fft_err < 8)
                            $display("FFT mismatch beat %0d (frame %0d, tau %0d): got %h exp %h",
                                     fb, fb / Q, fb % Q, fft_y, fft_mem[fb]);
                        fft_err = fft_err + 1;
                    end
                end
                fb = fb + 1;
            end
            if (out_valid) begin
                if (pb < NPBEAT) begin
                    if ((out_psd !== psd_mem[pb]) || (out_bin !== bin_mem[pb % Q]) ||
                        (out_last !== ((pb % Q) == (Q - 1)))) begin
                        if (psd_err < 8)
                            $display("PSD mismatch beat %0d: got bins %h psd %h, exp bins %h psd %h",
                                     pb, out_bin, out_psd, bin_mem[pb % Q], psd_mem[pb]);
                        psd_err = psd_err + 1;
                    end
                end
                pb = pb + 1;
                clk_last = clk_cycles;
            end
            if (in_valid) ce_cycles = ce_cycles + 1;
            clk_cycles = clk_cycles + 1;
        end
    end

    // ---- run control
    initial begin
        repeat (5) @(posedge clk);
        rst <= 1'b0;
        wait (k_in == NSAMP + FLUSH);
        repeat (16) @(posedge clk);
        $display("R4MDC Bartlett PSD RTL test: N=%0d W=%0d T=%0d K=%0d, %0d samples, gaps=%0d, gate_idle=%0d",
                 N, W, T, N, NSAMP, GAPS, GATE_IDLE);
        $display("  FFT latency : %0d cycles (expected %0d)", fft_first, LAT);
        $display("  FFT beats   : %0d checked, %0d mismatches", (fb < NFBEAT) ? fb : NFBEAT, fft_err);
        $display("  PSD beats   : %0d/%0d, %0d mismatches", pb, NPBEAT, psd_err);
        $display("  clocks      : first FFT beat at %0d, last PSD beat at %0d", clk_first, clk_last);
        if ((fft_err == 0) && (psd_err == 0) && (fb >= NFBEAT) && (pb == NPBEAT) && (fft_first == LAT))
            $display("PASS");
        else
            $display("FAIL");
        $finish;
    end

    // ---- watchdog
    initial begin
        #(64.0 * (NSAMP + FLUSH + 1000) * 8);
        $display("FAIL: watchdog timeout");
        $finish;
    end

endmodule
`default_nettype wire
