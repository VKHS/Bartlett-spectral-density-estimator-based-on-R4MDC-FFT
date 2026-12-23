`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// tb_trace_n16 -- register-level trace of the N = 16 estimator.
//
// Prints one line per clock with the contents of EVERY register between the
// input port and the PSD output (delay lines word by word), sampled just
// before the rising edge, i.e. the values the logic works on in that cycle.
// The first line names the columns; all values are hexadecimal.
//
// rtl/scripts/trace_n16.py writes in.mem / twiddle.mem, runs this bench and
// parses trace.txt.  The figures of docs/functional_description.md are drawn
// from that trace.
//
//   NSAMP  samples in in.mem;  IDLE_AT / IDLE_LEN  an input gap: in_valid is
//   low for IDLE_LEN clocks before sample IDLE_AT (IDLE_LEN = 0: no gap)
// =============================================================================
module tb_trace_n16;

    parameter integer W         = 16;
    parameter integer T         = 16;
    parameter integer NSAMP     = 256;
    parameter integer NCLK      = 300;
    parameter integer IDLE_AT   = 0;
    parameter integer IDLE_LEN  = 0;
    parameter integer GATE_IDLE = 0;

    localparam integer AW = 2*W + 4;

    reg clk = 1'b0;
    always #4 clk = ~clk;
    reg                 rst      = 1'b1;
    reg                 in_valid = 1'b0;
    reg  signed [W-1:0] in_re    = {W{1'b0}};
    reg  signed [W-1:0] in_im    = {W{1'b0}};
    wire                out_valid, out_last, fft_valid;
    wire [15:0]         out_bin;
    wire [4*AW-1:0]     out_psd;
    wire [8*W-1:0]      fft_y;
    wire [1:0]          fft_tau;

    bartlett_psd_r4mdc #(.LOG4N(2), .W(W), .T(T), .TW_FILE("twiddle.mem"), .GATE_IDLE(GATE_IDLE)) dut (
        .clk(clk), .rst(rst), .in_valid(in_valid), .in_re(in_re), .in_im(in_im),
        .out_valid(out_valid), .out_last(out_last), .out_bin(out_bin), .out_psd(out_psd),
        .fft_y(fft_y), .fft_valid(fft_valid), .fft_tau(fft_tau));

    reg [2*W-1:0] in_mem [0:NSAMP-1];
    integer fd, k, gap, c;
    integer t_en;                     // enabled cycles since reset

    `define S0 dut.u_fft.g_stage[0].g_first.u_stage
    `define S1 dut.u_fft.g_stage[1].g_next.u_stage
    `define AC dut.u_acc

    initial begin
        $readmemh("in.mem", in_mem);
        fd = $fopen("trace.txt", "w");
        $fwrite(fd, "clk in_valid in t pos warm bf_ph0 dc_ph1 bf_ph1 x_q ");
        $fwrite(fd, "tap1_0 tap1_1 tap1_2 tap1_3 tap2_0 tap2_1 tap2_2 tap2_3 tap3_0 tap3_1 tap3_2 tap3_3 ");
        $fwrite(fd, "bf0_0 bf0_1 bf0_2 bf0_3 n_idx0 bypass0 rom1 rom2 rom3 m_0 m_1 m_2 m_3 tw_0 tw_1 tw_2 tw_3 ");
        $fwrite(fd, "sel in1_0 in2_0 in2_1 in3_0 in3_1 in3_2 sw_0 sw_1 sw_2 sw_3 out0_0 out0_1 out0_2 out1_0 out1_1 out2_0 ");
        $fwrite(fd, "bf1_0 bf1_1 bf1_2 bf1_3 y_valid y_tau frame ");
        $fwrite(fd, "sqr_0 sqi_0 pw_0 pw_1 pw_2 pw_3 rd_0 rd_1 rd_2 rd_3 ");
        $fwrite(fd, "mem0_0 mem0_1 mem0_2 mem0_3 mem1_0 mem1_1 mem1_2 mem1_3 ");
        $fwrite(fd, "mem2_0 mem2_1 mem2_2 mem2_3 mem3_0 mem3_1 mem3_2 mem3_3 ");
        $fwrite(fd, "out_valid out_last out_bin psd_0 psd_1 psd_2 psd_3\n");
        repeat (3) @(posedge clk);
        #1 rst = 1'b0;
        k = 0;
        gap = IDLE_LEN;
        t_en = 0;
        for (c = 0; c < NCLK; c = c + 1) begin
            // drive the inputs of cycle c
            if ((k == IDLE_AT) && (gap > 0)) begin
                in_valid = 1'b0;
                gap = gap - 1;
            end else begin
                in_valid = 1'b1;
                in_re = (k < NSAMP) ? in_mem[k][2*W-1:W] : {W{1'b0}};
                in_im = (k < NSAMP) ? in_mem[k][W-1:0]   : {W{1'b0}};
                k = k + 1;
            end
            #6;                       // settle; sample before the rising edge
            $fwrite(fd, "%0h %h %h %0h %h %h %h %h %h %h ", c, in_valid, {in_re, in_im}, t_en, dut.u_fft.pos, dut.u_fft.warm,
                    `S0.t_bf, `S1.t_dc, `S1.t_bf, dut.u_fft.x_q);
            $fwrite(fd, "%h %h %h %h ", `S0.u_tap1.g_srl.sr[0], `S0.u_tap1.g_srl.sr[1], `S0.u_tap1.g_srl.sr[2], `S0.u_tap1.g_srl.sr[3]);
            $fwrite(fd, "%h %h %h %h ", `S0.u_tap2.g_srl.sr[0], `S0.u_tap2.g_srl.sr[1], `S0.u_tap2.g_srl.sr[2], `S0.u_tap2.g_srl.sr[3]);
            $fwrite(fd, "%h %h %h %h ", `S0.u_tap3.g_srl.sr[0], `S0.u_tap3.g_srl.sr[1], `S0.u_tap3.g_srl.sr[2], `S0.u_tap3.g_srl.sr[3]);
            $fwrite(fd, "%h %h %h %h %h %h ", `S0.u_bf.x0, `S0.u_bf.x1, `S0.u_bf.x2, `S0.u_bf.x3, `S0.n_idx, `S0.u_tw.bypass_q);
            $fwrite(fd, "%h %h %h ", `S0.u_tw.u_rom1.q, `S0.u_tw.u_rom2.q, `S0.u_tw.u_rom3.q);
            $fwrite(fd, "%h %h %h %h ", `S0.u_tw.l0_d1, `S0.u_tw.u_mul1.x_d, `S0.u_tw.u_mul2.x_d, `S0.u_tw.u_mul3.x_d);
            $fwrite(fd, "%h %h %h %h ", `S0.u_tw.l0_d2, `S0.u_tw.u_mul1.y, `S0.u_tw.u_mul2.y, `S0.u_tw.u_mul3.y);
            $fwrite(fd, "%h %h %h %h %h %h %h ", `S1.sel, `S1.u_dc.u_in1.g_srl.sr[0], `S1.u_dc.u_in2.g_srl.sr[0], `S1.u_dc.u_in2.g_srl.sr[1],
                    `S1.u_dc.u_in3.g_srl.sr[0], `S1.u_dc.u_in3.g_srl.sr[1], `S1.u_dc.u_in3.g_srl.sr[2]);
            $fwrite(fd, "%h %h %h %h ", `S1.u_dc.s0, `S1.u_dc.s1, `S1.u_dc.s2, `S1.u_dc.s3);
            $fwrite(fd, "%h %h %h %h %h %h ", `S1.u_dc.u_out0.g_srl.sr[0], `S1.u_dc.u_out0.g_srl.sr[1], `S1.u_dc.u_out0.g_srl.sr[2],
                    `S1.u_dc.u_out1.g_srl.sr[0], `S1.u_dc.u_out1.g_srl.sr[1], `S1.u_dc.u_out2.g_srl.sr[0]);
            $fwrite(fd, "%h %h %h %h %h %h %h ", `S1.u_bf.x0, `S1.u_bf.x1, `S1.u_bf.x2, `S1.u_bf.x3, fft_valid, fft_tau, `AC.frame);
            $fwrite(fd, "%h %h %h %h %h %h ", `AC.g_lane[0].sq_r, `AC.g_lane[0].sq_i, `AC.g_lane[0].pw, `AC.g_lane[1].pw, `AC.g_lane[2].pw, `AC.g_lane[3].pw);
            $fwrite(fd, "%h %h %h %h ", `AC.g_lane[0].rd, `AC.g_lane[1].rd, `AC.g_lane[2].rd, `AC.g_lane[3].rd);
            $fwrite(fd, "%h %h %h %h ", `AC.g_lane[0].mem[0], `AC.g_lane[0].mem[1], `AC.g_lane[0].mem[2], `AC.g_lane[0].mem[3]);
            $fwrite(fd, "%h %h %h %h ", `AC.g_lane[1].mem[0], `AC.g_lane[1].mem[1], `AC.g_lane[1].mem[2], `AC.g_lane[1].mem[3]);
            $fwrite(fd, "%h %h %h %h ", `AC.g_lane[2].mem[0], `AC.g_lane[2].mem[1], `AC.g_lane[2].mem[2], `AC.g_lane[2].mem[3]);
            $fwrite(fd, "%h %h %h %h ", `AC.g_lane[3].mem[0], `AC.g_lane[3].mem[1], `AC.g_lane[3].mem[2], `AC.g_lane[3].mem[3]);
            $fwrite(fd, "%h %h %h %h %h %h %h\n", out_valid, out_last, out_bin, out_psd[0*AW +: AW], out_psd[1*AW +: AW], out_psd[2*AW +: AW], out_psd[3*AW +: AW]);
            if (in_valid) t_en = t_en + 1;
            @(posedge clk);
            #1;
        end
        $fclose(fd);
        $finish;
    end

endmodule
`default_nettype wire
