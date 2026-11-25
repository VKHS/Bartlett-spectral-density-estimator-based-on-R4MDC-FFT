function w = twiddle_table(n, t)
%TWIDDLE_TABLE  Quantised twiddle ROM W_N^e = exp(-j*2*pi*e/N), e = 0..N-1.
%   w = twiddle_table(N, T) returns an N x 1 complex column of integers in
%   Q1.(T-1): round half up, saturated to [-2^(T-1), 2^(T-1)-1].  Identical
%   to the RTL ROM image rtl/mem/tw_N<N>_T<T>.mem and to the HLS tables.
%   W^0 = 1 saturates to 2^(T-1)-1; the datapath bypasses it (n = 0).

e = (0:n-1).';
scale = 2^(t-1);
wr = floor(cos(2*pi*e/n) * scale + 0.5);
wi = floor(-sin(2*pi*e/n) * scale + 0.5);
wr = min(max(wr, -scale), scale - 1);
wi = min(max(wi, -scale), scale - 1);
w = complex(wr, wi);
end
