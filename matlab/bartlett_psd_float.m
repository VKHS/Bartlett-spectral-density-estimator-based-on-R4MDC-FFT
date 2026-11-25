function p = bartlett_psd_float(x, n, k)
%BARTLETT_PSD_FLOAT  Floating-point Bartlett PSD estimate (natural bin order).
%   p = bartlett_psd_float(x, N, K) splits x into K non-overlapping segments
%   of N samples per estimate and averages their periodograms |X_i|^2 / N.
%   Returns N x n_est.  Default K = N (the hardware operating point).

if nargin < 3, k = n; end
n_est = floor(numel(x) / (k * n));
frames = reshape(x(1:n_est * k * n), n, k * n_est);
pxx = abs(fft(frames)).^2 / n;
p = reshape(mean(reshape(pxx, n, k, n_est), 2), n, n_est);
end
