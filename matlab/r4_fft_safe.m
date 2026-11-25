function y = r4_fft_safe(x, cfg)
%R4_FFT_SAFE  Bit-accurate safe-scaled radix-4 DIF FFT of the R4MDC engine.
%   y = r4_fft_safe(x, cfg) transforms every column of x (N x F complex
%   integers with W-bit components) exactly as the hardware does:
%     1. safe scaler   every butterfly input is divided by four, floor(a/4)
%     2. radix-4 BF    X0 = a+b+c+d, X1 = (a-c)-j(b-d),
%                      X2 = (a+c)-(b+d), X3 = (a-c)+j(b-d)
%     3. twiddles      lanes m = 1..3 of stages s = 0..S-2 are multiplied by
%                      W_N^(n*m*4^s); round half up to W bits, saturate;
%                      bypassed for n = 0
%   y = DFT(x)/N up to quantisation, in POSITION (= hardware) order: row
%   4*tau + q + 1 is output beat tau, lane q.  Natural order is
%   y(digit_reverse4(0:N-1, S) + 1, :).
%
%   All values are integers carried in doubles (exact below 2^53).

n = cfg.n; S = cfg.log4n; w = cfg.w; t = cfg.t;
[rows, f] = size(x);
if rows ~= n
    error('r4_fft_safe:size', 'expected %d rows (one frame per column)', n);
end
lo = -2^(w-1); hi = 2^(w-1) - 1;
xr = real(x); xi = imag(x);
if any(xr(:) < lo | xr(:) > hi | xi(:) < lo | xi(:) > hi)
    error('r4_fft_safe:range', 'input exceeds the %d-bit range', w);
end
tw = twiddle_table(n, t);
v = complex(double(xr), double(xi));
for s = 0:S-1
    ns = n / 4^s;            % sub-transform size N_s
    d = ns / 4;              % butterfly span D_s
    nb = 4^s;                % number of sub-transforms
    v = reshape(v, d, 4, nb, f);
    a = floor(v(:, 1, :, :) / 4);          % safe scaler (floor of real & imag)
    b = floor(v(:, 2, :, :) / 4);
    c = floor(v(:, 3, :, :) / 4);
    e = floor(v(:, 4, :, :) / 4);
    t0 = a + c;  t1 = a - c;  t2 = b + e;  t3 = b - e;
    x0 = t0 + t2;
    x1 = t1 - 1j * t3;
    x2 = t0 - t2;
    x3 = t1 + 1j * t3;
    if s < S - 1
        nidx = (0:d-1).';
        x1 = twiddle_lane(x1, tw(nidx * 1 * 4^s + 1), w, t);
        x2 = twiddle_lane(x2, tw(nidx * 2 * 4^s + 1), w, t);
        x3 = twiddle_lane(x3, tw(nidx * 3 * 4^s + 1), w, t);
    end
    v = reshape(cat(2, x0, x1, x2, x3), n, f);
end
y = v;
end

function y = twiddle_lane(x, wv, w, t)
% x: D x 1 x B x F lane, wv: D x 1 twiddles (row 1 = W^0 is bypassed)
p = x .* wv;                               % exact complex products
rnd = 2^(t-2);
yr = floor((real(p) + rnd) / 2^(t-1));     % round half up
yi = floor((imag(p) + rnd) / 2^(t-1));
lo = -2^(w-1); hi = 2^(w-1) - 1;
y = complex(min(max(yr, lo), hi), min(max(yi, lo), hi));
y(1, :, :, :) = x(1, :, :, :);
end
