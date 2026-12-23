`timescale 1ns / 1ps
`default_nettype none
// =============================================================================
// tb_bartlett_psd_axis -- self-checking bench of the AXI4-Stream wrapper.
//
// Uses the golden vectors of tb_bartlett_psd_r4mdc.  Sent in this order:
//   packet 0   all NEST estimates in one packet, tlast on the last sample
//   packet 1   half an estimate + tlast        -> must produce nothing
//   packet 2   all NEST estimates again        -> clean restart after a cut-off packet
//   stream     all NEST estimates without tlast, followed by zeros (continuous use)
// tvalid and tready are random; during packet 2 the output is blocked long enough to
// force the wrapper to stall its input.
//
// Checked: every bin value, natural bin order (tuser), tlast, number of beats, stable
// output while tready is low, no output for the cut-off packet, a stall did occur.
// =============================================================================
module tb_bartlett_psd_axis;

    parameter integer LOG4N = 3;
    parameter integer W     = 16;
    parameter integer T     = 16;
    parameter integer NEST  = 2;
    parameter integer GATE_IDLE = 0;

    localparam integer L    = 2*LOG4N;
    localparam integer N    = 1 << L;
    localparam integer AW   = 2*W + L;
    localparam integer SB   = 8*((W + 7)/8);
    localparam integer NS   = NEST*N*N;
    localparam integer SENT = 3*NS + N*N/2 + N;            // three full sets, the cut-off packet, zeros

    reg  aclk = 1'b0;
    always #4 aclk = ~aclk;
    reg             aresetn = 1'b0;
    reg  [2*SB-1:0] s_tdata = 0;
    reg             s_tvalid = 1'b0, s_tlast = 1'b0;
    wire            s_tready;
    wire [63:0]     m_tdata;
    wire [L-1:0]    m_tuser;
    wire            m_tvalid, m_tlast;
    reg             m_tready = 1'b0;

    bartlett_psd_axis #(.LOG4N(LOG4N), .W(W), .T(T), .TW_FILE("twiddle.mem"), .GATE_IDLE(GATE_IDLE)) dut (
        .aclk(aclk), .aresetn(aresetn),
        .s_axis_tdata(s_tdata), .s_axis_tvalid(s_tvalid), .s_axis_tready(s_tready), .s_axis_tlast(s_tlast),
        .m_axis_tdata(m_tdata), .m_axis_tuser(m_tuser), .m_axis_tvalid(m_tvalid), .m_axis_tready(m_tready),
        .m_axis_tlast(m_tlast));

    reg [2*W-1:0]    in_mem  [0:NS-1];
    reg [4*AW-1:0]   psd_mem [0:NEST*N/4-1];
    reg [4*L-1:0]    bin_mem [0:N/4-1];
    reg [AW-1:0]     exp_psd [0:NEST*N-1];                 // natural order
    integer e, b, q;
    initial begin
        $readmemh("in.mem", in_mem);
        $readmemh("exp_psd.mem", psd_mem);
        $readmemh("exp_bin.mem", bin_mem);
        for (e = 0; e < NEST; e = e + 1)
            for (b = 0; b < N/4; b = b + 1)
                for (q = 0; q < 4; q = q + 1)
                    exp_psd[e*N + ((bin_mem[b] >> (q*L)) & (N-1))] = psd_mem[e*N/4 + b] >> (q*AW);
        repeat (4) @(posedge aclk);
        #1 aresetn = 1'b1;
    end

    // ---- driver: position in the sequence of all samples
    integer    pos = 0;
    integer    idx;
    reg [15:0] lfsr = 16'hBEEF;
    reg        is_last;
    reg [2*W-1:0] smp;
    always @(posedge aclk) begin
        lfsr <= {lfsr[14:0], lfsr[15] ^ lfsr[13] ^ lfsr[12] ^ lfsr[10]};
        if (!aresetn) begin
            s_tvalid <= 1'b0;
        end else if (!s_tvalid || s_tready) begin
            if ((pos < SENT) && (lfsr[2:0] != 3'd0)) begin
                idx     = (pos < NS) ? pos : (pos < NS + N*N/2) ? pos - NS : (pos < 2*NS + N*N/2) ? pos - NS - N*N/2
                          : pos - 2*NS - N*N/2;
                smp     = (idx < NS) ? in_mem[idx] : {(2*W){1'b0}};
                is_last = (pos == NS-1) || (pos == NS + N*N/2 - 1) || (pos == 2*NS + N*N/2 - 1);
                s_tdata  <= {{(SB-W){smp[W-1]}}, smp[W-1:0], {(SB-W){smp[2*W-1]}}, smp[2*W-1:W]};
                s_tlast  <= is_last;
                s_tvalid <= 1'b1;
                pos      <= pos + 1;
            end else begin
                s_tvalid <= 1'b0;
                s_tlast  <= 1'b0;
            end
        end
    end

    // ---- monitor
    integer    beats = 0, errors = 0, stalls = 0, block = 0;
    reg        held = 1'b0;
    reg [63:0] h_data;
    reg [L-1:0] h_user;
    reg        h_last;
    always @(posedge aclk) begin
        if (aresetn) begin
            // block the output for 2.5 estimates in the middle of the first estimate of packet 2
            if ((beats >= NEST*N + N/2) && (block < 5*N*N/2)) begin
                block    <= block + 1;
                m_tready <= 1'b0;
            end else begin
                m_tready <= (lfsr[7:5] != 3'd0);
            end
            if (held && (!m_tvalid || (m_tdata != h_data) || (m_tuser != h_user) || (m_tlast != h_last))) begin
                errors = errors + 1;
                if (errors < 10) $display("  output changed while tready was low, beat %0d", beats);
            end
            held   <= m_tvalid && !m_tready;
            h_data <= m_tdata;
            h_user <= m_tuser;
            h_last <= m_tlast;
            if (dut.hold && s_tvalid) stalls = stalls + 1;
            if (m_tvalid && m_tready) begin
                if (m_tdata != {{(64-AW){1'b0}}, exp_psd[beats % (NEST*N)]}) begin
                    errors = errors + 1;
                    if (errors < 10) $display("  beat %0d: PSD %h, expected %h", beats, m_tdata, exp_psd[beats % (NEST*N)]);
                end
                if (m_tuser != (beats % N)) begin
                    errors = errors + 1;
                    if (errors < 10) $display("  beat %0d: tuser %0d", beats, m_tuser);
                end
                if (m_tlast != ((beats % N) == N-1)) begin
                    errors = errors + 1;
                    if (errors < 10) $display("  beat %0d: tlast %b", beats, m_tlast);
                end
                beats = beats + 1;
            end
        end
    end

    // ---- end of test: all samples sent, then enough time for the output
    integer idle = 0;
    always @(posedge aclk) begin
        idle <= ((pos == SENT) && !s_tvalid && !m_tvalid) ? idle + 1 : 0;
        if (idle == 4*N + 64) begin
            $display("AXI4-Stream wrapper  N=%0d W=%0d T=%0d GATE_IDLE=%0d", N, W, T, GATE_IDLE);
            $display("  samples     : %0d in three packets and one open stream", SENT);
            $display("  PSD bins    : %0d received, %0d expected", beats, 3*NEST*N);
            $display("  input stalls: %0d clocks caused by back-pressure", stalls);
            if ((errors == 0) && (beats == 3*NEST*N) && (stalls > 0)) $display("PASS");
            else $display("FAIL (%0d errors)", errors);
            $finish;
        end
    end

endmodule
`default_nettype wire
