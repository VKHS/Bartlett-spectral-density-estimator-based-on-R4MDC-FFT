function cfg = r4mdc_config(n, w, t)
%R4MDC_CONFIG  Parameter set of the R4MDC Bartlett PSD estimator.
%   cfg = r4mdc_config(N, W, T)
%     N  FFT length, a power of four (16, 64, 256, 1024)      default 64
%     W  data word length, Q1.(W-1) input and datapath         default 16
%     T  twiddle word length, Q1.(T-1)                         default 16
%   The Bartlett average runs over K = N segments: the safe-scaled FFT
%   returns X/N, so the accumulator of |X/N|^2 over N frames equals the
%   Bartlett PSD 1/(K*N) * sum |X_i|^2 without any rescaling.
%
%   See also R4_FFT_SAFE, BARTLETT_PSD_FIXED, SMOKE_TEST_MATLAB.

if nargin < 1 || isempty(n), n = 64; end
if nargin < 2 || isempty(w), w = 16; end
if nargin < 3 || isempty(t), t = 16; end
s = round(log(n) / log(4));
if 4^s ~= n || s < 2 || s > 5
    error('r4mdc_config:N', 'N must be 16, 64, 256 or 1024');
end
if w < 4 || w > 24 || t < 4 || t > 24
    error('r4mdc_config:wl', 'word lengths must be in 4..24');
end
cfg.n = n;                      % FFT length
cfg.log4n = s;                  % radix-4 stages S
cfg.log2n = 2 * s;
cfg.w = w;
cfg.t = t;
cfg.k = n;                      % averaged segments (K = N)
cfg.acc_bits = 2 * w + 2 * s;   % accumulator / PSD word length
cfg.psd_frac_bits = 2 * w - 2;  % PSD LSB weight 2^-(2W-2)
cfg.rtl_latency = n + 4 * s - 3;
cfg.tag = sprintf('N%d_W%d_T%d', n, w, t);
end
