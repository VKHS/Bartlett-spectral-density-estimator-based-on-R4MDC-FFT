# =============================================================================
# Vivado non-project flow: out-of-context synthesis + implementation of the
# Bartlett PSD estimator (rtl/src) on an Artix-7 device.
#
#   vivado -mode batch -source rtl/vivado/synth_artix7.tcl \
#          -tclargs [LOG4N] [W] [T] [PART] [PERIOD_NS]
#   defaults: 3 16 16 xc7a100tcsg324-1 8.0     (N = 64, 125 MHz)
#
# Reports go to build/vivado/N<N>_W<W>_T<T>/: utilization, timing summary,
# power estimate (vectorless) and a post-route checkpoint.
# =============================================================================
set root [file normalize [file join [file dirname [info script]] .. ..]]

proc arg {i default} {
    global argv
    if {[llength $argv] > $i} { return [lindex $argv $i] }
    return $default
}
set LOG4N  [arg 0 3]
set W      [arg 1 16]
set T      [arg 2 16]
set PART   [arg 3 xc7a100tcsg324-1]
set PERIOD [arg 4 8.0]
set N      [expr {1 << (2 * $LOG4N)}]
set tag    N${N}_W${W}_T${T}
set out    [file join $root build vivado $tag]
set rom    [file join $root rtl mem tw_N${N}_T${T}.mem]
file mkdir $out

if {![file exists $rom]} {
    puts "ERROR: $rom missing -- run: python3 python/scripts/gen_twiddles.py --mem $N:$T"
    exit 1
}

# clock constraint, applied before synthesis (timing-driven synthesis)
set xdc [file join $out clock.xdc]
set fh [open $xdc w]
puts $fh "create_clock -period $PERIOD -name clk \[get_ports clk\]"
close $fh

read_verilog [glob [file join $root rtl src *.v]]
read_mem $rom
read_xdc $xdc
synth_design -top bartlett_psd_r4mdc -part $PART -mode out_of_context \
    -generic LOG4N=$LOG4N -generic W=$W -generic T=$T \
    -generic "TW_FILE=\"$rom\""
write_checkpoint -force [file join $out post_synth.dcp]
report_utilization -file [file join $out utilization_synth.rpt]

opt_design
place_design
phys_opt_design
route_design
write_checkpoint -force [file join $out post_route.dcp]
report_utilization    -file [file join $out utilization_impl.rpt]
report_timing_summary -file [file join $out timing_summary.rpt]
report_power          -file [file join $out power.rpt]

set wns [get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -setup]]
puts "=== $tag on $PART @ ${PERIOD} ns: worst setup slack $wns ns ==="
