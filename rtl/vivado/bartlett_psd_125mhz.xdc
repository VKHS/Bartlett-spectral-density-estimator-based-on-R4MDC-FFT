# Clock constraint for out-of-context implementation of bartlett_psd_r4mdc.
# 8.000 ns = 125 MHz, the clock rate reported for the R4MDC Bartlett estimator
# in the ICEE 2019 paper (Artix-7).  Tighten the period to explore Fmax.
create_clock -period 8.000 -name clk [get_ports clk]
