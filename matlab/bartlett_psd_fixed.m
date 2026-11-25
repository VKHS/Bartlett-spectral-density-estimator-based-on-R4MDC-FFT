function [acc, y] = bartlett_psd_fixed(x, cfg, natural)
%BARTLETT_PSD_FIXED  Integer Bartlett accumulator of the R4MDC estimator.
%   acc = bartlett_psd_fixed(x, cfg) takes a complex integer vector x (W-bit
%   components, at least N^2 samples) and returns the N x n_est accumulator
%   of |Y|^2 over K = N consecutive frames, exactly as the hardware forms it.
%   Rows are in POSITION (= hardware) order; bartlett_psd_fixed(x, cfg, true)
%   returns natural bin order.  acc / 2^(2W-2) is the Bartlett PSD in |x|^2
%   units (x scaled to [-1, 1)), because the safe-scaled FFT returns X/N and
%   K = N:  sum_i |X_i/N|^2 = 1/(K*N) * sum_i |X_i|^2.
%   [acc, y] = ... also returns the FFT frames.

if nargin < 3, natural = false; end
n = cfg.n; k = cfg.k;
n_est = floor(numel(x) / (k * n));
if n_est < 1
    error('bartlett_psd_fixed:len', 'need at least N^2 = %d samples', k * n);
end
frames = reshape(x(1:n_est * k * n), n, k * n_est);
y = r4_fft_safe(frames, cfg);
p = real(y).^2 + imag(y).^2;                       % |.|^2 unit
acc = reshape(sum(reshape(p, n, k, n_est), 2), n, n_est);
if any(acc(:) >= 2^cfg.acc_bits)
    error('bartlett_psd_fixed:overflow', 'accumulator overflow');
end
if natural
    acc = acc(digit_reverse4(0:n-1, cfg.log4n) + 1, :);
end
end
