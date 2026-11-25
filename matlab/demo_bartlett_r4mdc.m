function demo_bartlett_r4mdc(out_dir)
%DEMO_BARTLETT_R4MDC  Bartlett PSD of a random process with the bit-accurate
%   R4MDC estimator model, and the effect of the data word length.
%
%   demo_bartlett_r4mdc            show the figures
%   demo_bartlett_r4mdc(out_dir)   also save them as PNG files in out_dir
%
%   Figure 1: true PSD of a narrow-band AR(4) process, the floating-point
%             Bartlett estimate, the hardware model (W = 16) and a single
%             periodogram (variance without averaging).
%   Figure 2: hardware-model PSD for W = 8, 10, 12, 16 (the quantisation
%             noise floor rises by about 6 dB per removed bit).
%   Runs in MATLAB and GNU Octave.

if nargin < 1, out_dir = ''; end
seed_rng(2019);
cfg = r4mdc_config(64, 16, 16);
n = cfg.n;

% ---- narrow-band AR(4) process (Percival & Walden), scaled into [-1, 1)
a = [1 -2.7607 3.8106 -2.6535 0.9238];
burn = 4096;
e = randn(n * n + burn, 1);
x = filter(1, a, e);
x = x(burn + 1:end);
g = 0.95 / max(abs(x));
x = g * x;
wgrid = 2 * pi * (0:n-1).' / n;
A = exp(-1j * wgrid * (0:numel(a)-1)) * a(:);
p_true = g^2 ./ abs(A).^2;

p_float = bartlett_psd_float(x, n);
p_hw = bartlett_psd_fixed(quantize(x, cfg.w), cfg, true) / 2^cfg.psd_frac_bits;
p_one = abs(fft(x(1:n))).^2 / n;

f = (0:n/2).' / n;
half = 1:n/2 + 1;
h1 = figure('Name', 'Bartlett PSD on the R4MDC FFT');
plot(f, 10*log10(p_true(half)), 'k-', 'LineWidth', 1.5); hold on;
plot(f, 10*log10(p_one(half)), '-', 'Color', [0.65 0.65 0.65]);
plot(f, 10*log10(p_float(half)), 'b-', 'LineWidth', 1.2);
plot(f, 10*log10(p_hw(half)), 'ro', 'MarkerSize', 4);
grid on; xlabel('normalised frequency (cycles/sample)'); ylabel('PSD (dB)');
legend('true AR(4) PSD', 'single periodogram', 'Bartlett, double', ...
       sprintf('Bartlett, R4MDC model W=%d', cfg.w), 'Location', 'southwest');
title(sprintf('N = %d, K = %d segments (%d samples)', n, cfg.k, n * cfg.k));

% ---- word-length sweep on white-plus-tone input
wls = [8 10 12 16];
h2 = figure('Name', 'Word length');
t = (0:n * n - 1).';
y = 0.5 * cos(2 * pi * 10.3 / n * t) + 0.05 * randn(n * n, 1);
y = 0.95 * y / max(abs(y));
ref = bartlett_psd_float(y, n);
plot(f, 10*log10(ref(half)), 'k-', 'LineWidth', 1.5); hold on;
names = {'double'};
for i = 1:numel(wls)
    c = r4mdc_config(n, wls(i), 16);
    p = bartlett_psd_fixed(quantize(y, c.w), c, true) / 2^c.psd_frac_bits;
    plot(f, 10*log10(max(p(half), 1e-12)), '-');
    names{end+1} = sprintf('W = %d', wls(i)); %#ok<AGROW>
end
grid on; xlabel('normalised frequency (cycles/sample)'); ylabel('PSD (dB)');
legend(names{:}, 'Location', 'northeast');
title('Bartlett PSD of a tone in noise for several data word lengths');

if ~isempty(out_dir)
    if exist(out_dir, 'dir') ~= 7, mkdir(out_dir); end
    print(h1, fullfile(out_dir, 'demo_psd_ar4.png'), '-dpng', '-r150');
    print(h2, fullfile(out_dir, 'demo_word_length.png'), '-dpng', '-r150');
end
end

function q = quantize(v, w)
% real value in [-1, 1) -> complex integer Q1.(w-1), round half up, saturate
s = 2^(w-1);
q = complex(min(max(floor(v * s + 0.5), -s), s - 1), 0);
end

function seed_rng(seed)
if exist('rng', 'file') == 2 || exist('rng', 'builtin') == 5
    rng(seed);
else
    randn('state', seed); %#ok<RAND>
end
end
