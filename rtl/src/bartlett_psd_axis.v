`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// bartlett_psd_axis -- AXI4-Stream wrapper of the Bartlett PSD estimator.
//
//   s_axis (one complex sample per beat)  -->  estimator  -->  N-word buffer
//                                              m_axis (one bin per beat, k = 0 .. N-1, tlast on N-1)
//
// Input beat   tdata = {im, re}, each component sign-extended to SB = 8*ceil(W/8) bits,
//              real part in the low half (the order of the AMD FFT and DDS cores).
// Output beat  tdata = P_B[k], unsigned, LSB weight 2^-(2W-2), zero-extended to 64 bits;
//              tuser = k, tlast = (k == N-1).  Bins leave in natural order.
//
// Continuous use: keep tlast low.  One estimate per N^2 samples, no dead time.
// Packet use:     send M * N^2 samples and set tlast on the last one.  The wrapper then
//                 pushes the pipeline empty by itself, delivers all M estimates and
//                 restarts the estimator, so the next packet starts from a clean state.
//                 Samples after the last complete estimate of a packet are discarded.
//
// Back-pressure: the buffer holds one estimate.  If it has not been read when the next
// one is about to leave the estimator, tready goes low and the estimator waits; no
// data are lost.  tready never depends on tvalid.
// =============================================================================
module bartlett_psd_axis #(
    parameter integer LOG4N     = 3,
    parameter integer W         = 16,
    parameter integer T         = 16,
    parameter         TW_FILE   = "tw_N64_T16.mem",
    parameter integer GATE_IDLE = 0,
    // derived, do not override
    parameter integer SB        = 8*((W + 7)/8),
    parameter integer L         = 2*LOG4N
) (
    input  wire              aclk,
    input  wire              aresetn,
    input  wire [2*SB-1:0]   s_axis_tdata,
    input  wire              s_axis_tvalid,
    output wire              s_axis_tready,
    input  wire              s_axis_tlast,
    output reg  [63:0]       m_axis_tdata,
    output reg  [L-1:0]      m_axis_tuser,
    output reg               m_axis_tvalid,
    input  wire              m_axis_tready,
    output reg               m_axis_tlast
);

    localparam integer N     = 1 << L;
    localparam integer AW    = 2*W + L;
    localparam integer FLUSH = N/4 + 4*LOG4N;       // enabled cycles that empty the pipeline

    // ---- packet control: take samples, then flush with zeros, then restart
    localparam [1:0] ST_RUN = 2'd0, ST_FLUSH = 2'd1, ST_RESTART = 2'd2;
    reg  [1:0]   state;
    reg  [L:0]   flush_cnt;
    reg          full;                              // the buffer holds an unread estimate
    reg  [L-1:0] frame;                             // FFT frame within the current estimate
    wire         fft_valid;
    wire [L-3:0] fft_tau;

    // the last frame of an estimate is at the FFT output: three enabled cycles later its
    // sums are written to the buffer, so wait here until the buffer is free
    wire hold = full && fft_valid && (frame == {L{1'b1}});

    assign s_axis_tready = (state == ST_RUN) && !hold;
    wire take  = s_axis_tvalid && s_axis_tready;
    wire push  = (state == ST_FLUSH) && !hold;
    wire ce    = take || push;
    wire rst_i = !aresetn || (state == ST_RESTART);

    always @(posedge aclk) begin
        if (!aresetn) begin
            state     <= ST_RUN;
            flush_cnt <= {(L+1){1'b0}};
        end else begin
            case (state)
                ST_RUN:   if (take && s_axis_tlast) begin
                              state     <= ST_FLUSH;
                              flush_cnt <= {(L+1){1'b0}};
                          end
                ST_FLUSH: if (push) begin
                              flush_cnt <= flush_cnt + 1'b1;
                              if (flush_cnt == FLUSH - 1) state <= ST_RESTART;
                          end
                default:  state <= ST_RUN;
            endcase
        end
    end

    always @(posedge aclk) begin
        if (rst_i)                                          frame <= {L{1'b0}};
        else if (ce && fft_valid && (fft_tau == {(L-2){1'b1}})) frame <= frame + 1'b1;
    end

    // ---- estimator
    wire signed [W-1:0] in_re = (state == ST_RUN) ? s_axis_tdata[W-1:0]     : {W{1'b0}};
    wire signed [W-1:0] in_im = (state == ST_RUN) ? s_axis_tdata[SB +: W]   : {W{1'b0}};
    wire                out_valid, out_last;
    wire [4*L-1:0]      out_bin;
    wire [4*AW-1:0]     out_psd;
    /* verilator lint_off PINCONNECTEMPTY */
    bartlett_psd_r4mdc #(.LOG4N(LOG4N), .W(W), .T(T), .TW_FILE(TW_FILE), .GATE_IDLE(GATE_IDLE)) u_psd (
        .clk(aclk), .rst(rst_i), .in_valid(ce), .in_re(in_re), .in_im(in_im),
        .out_valid(out_valid), .out_last(out_last), .out_bin(out_bin), .out_psd(out_psd),
        .fft_y(), .fft_valid(fft_valid), .fft_tau(fft_tau));
    /* verilator lint_on PINCONNECTEMPTY */

    // ---- buffer: lane q owns the bins q*N/4 .. q*N/4 + N/4-1, so four banks take a beat at once
    reg  [L-1:0] k;                                 // next bin to send
    wire [AW-1:0] bank_q [0:3];
    genvar q;
    generate
        for (q = 0; q < 4; q = q + 1) begin : g_bank
            reg [AW-1:0] mem [0:N/4-1];
            wire [L-3:0] wa = out_bin[q*L +: L-2];
            always @(posedge aclk) if (out_valid) mem[wa] <= out_psd[q*AW +: AW];
            assign bank_q[q] = mem[k[L-3:0]];
        end
    endgenerate

    // ---- output register; the buffer is free as soon as the last bin has been copied here
    wire load = full && (!m_axis_tvalid || m_axis_tready);
    always @(posedge aclk) begin
        if (!aresetn) begin
            full          <= 1'b0;
            k             <= {L{1'b0}};
            m_axis_tvalid <= 1'b0;
            m_axis_tlast  <= 1'b0;
        end else begin
            if (load) begin
                m_axis_tvalid <= 1'b1;
                m_axis_tlast  <= (k == {L{1'b1}});
                k             <= k + 1'b1;
            end else if (m_axis_tready) begin
                m_axis_tvalid <= 1'b0;
            end
            if (out_valid && out_last)            full <= 1'b1;
            else if (load && (k == {L{1'b1}}))    full <= 1'b0;
        end
    end
    always @(posedge aclk) begin
        if (load) begin
            m_axis_tdata <= {{(64-AW){1'b0}}, bank_q[k[L-1:L-2]]};
            m_axis_tuser <= k;
        end
    end

endmodule
`default_nettype wire
