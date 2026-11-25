# =============================================================================
# Vitis HLS flow for the Bartlett PSD estimator kernel.
#
#   vitis_hls -f hls/run_hls.tcl -tclargs [LOG4N] [W] [T] [PART] [COSIM]
#   defaults: 3 16 16 xc7a100tcsg324-1 0       (N = 64, 125 MHz target)
#
# Steps: C simulation against the golden vectors (generate them first with
# python3 python/scripts/gen_vectors.py --cfg N:W:T), C synthesis, optional
# C/RTL co-simulation (COSIM = 1), export as Vivado IP.
# =============================================================================
set root [file normalize [file join [file dirname [info script]] ..]]

proc arg {i default} {
    global argv
    if {[llength $argv] > $i} { return [lindex $argv $i] }
    return $default
}
set LOG4N [arg 0 3]
set W     [arg 1 16]
set T     [arg 2 16]
set PART  [arg 3 xc7a100tcsg324-1]
set COSIM [arg 4 0]
set N     [expr {1 << (2 * $LOG4N)}]
set tag   N${N}_W${W}_T${T}
set vec   [file join $root build vectors $tag]

set cflags "-std=c++14 -I[file join $root hls include] -I[file join $root hls generated] \
-DBSDE_LOG4N=$LOG4N -DBSDE_W=$W -DBSDE_T=$T"

open_project -reset [file join $root build vitis_hls bartlett_r4mdc_$tag]
set_top bartlett_r4mdc_psd
add_files [file join $root hls src bartlett_r4mdc_hls.cpp] -cflags $cflags
add_files -tb [file join $root hls tb tb_bartlett_r4mdc_hls.cpp] -cflags $cflags

open_solution -reset solution1 -flow_target vivado
set_part $PART
create_clock -period 8 -name default

csim_design -argv $vec
csynth_design
if {$COSIM} {
    cosim_design -argv $vec -trace_level none
}
export_design -format ip_catalog -description "Bartlett PSD estimator, R4MDC FFT, N=$N W=$W T=$T" \
    -vendor vkhs -library dsp -version 1.0
exit
