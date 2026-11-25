function ok = smoke_test_matlab(vec_root)
%SMOKE_TEST_MATLAB  Bit-exact check of the MATLAB model against the golden vectors.
%   ok = smoke_test_matlab() looks for vector sets N<N>_W<W>_T<T> under
%   ../build/vectors (written by python/scripts/gen_vectors.py) and checks
%   for each of them, bit for bit:
%     - the twiddle ROM computed here against the RTL ROM image,
%     - every FFT output beat of every frame (r4_fft_safe),
%     - every PSD bin of every estimate and its bin index (bartlett_psd_fixed).
%   Works in MATLAB and GNU Octave:
%     octave --no-gui --eval "cd matlab; exit(~smoke_test_matlab())"

here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(vec_root)
    vec_root = fullfile(here, '..', 'build', 'vectors');
end
d = dir(fullfile(vec_root, 'N*_W*_T*'));
ok = true;
ntested = 0;
fprintf('MATLAB/Octave model vs golden vectors (%s)\n', vec_root);
for i = 1:numel(d)
    if ~d(i).isdir, continue; end
    tok = regexp(d(i).name, '^N(\d+)_W(\d+)_T(\d+)$', 'tokens', 'once');
    if isempty(tok), continue; end
    cfg = r4mdc_config(str2double(tok{1}), str2double(tok{2}), str2double(tok{3}));
    [pass, msg] = check_one(cfg, fullfile(vec_root, d(i).name));
    fprintf('  %-14s %-4s %s\n', d(i).name, pass_str(pass), msg);
    ok = ok && pass;
    ntested = ntested + 1;
end
if ntested == 0
    fprintf('  no vector sets found -- run python3 python/scripts/gen_vectors.py\n');
    ok = false;
end
fprintf('%s\n', pass_str(ok));
end

function [pass, msg] = check_one(cfg, vdir)
n = cfg.n;
stim = load(fullfile(vdir, 'in.txt'));
x = complex(stim(:, 1), stim(:, 2));
ef = load(fullfile(vdir, 'exp_fft.txt'));     % frame tau lane re im
ep = load(fullfile(vdir, 'exp_psd.txt'));     % estimate tau lane bin psd

% twiddle ROM vs the RTL image
rom = fullfile(vdir, sprintf('tw_N%d_T%d.mem', n, cfg.t));
rom_err = 0;
if exist(rom, 'file') == 2
    rom_err = sum(read_twiddle_mem(rom, cfg.t) ~= twiddle_table(n, cfg.t));
end

% FFT engine, every beat of every frame
y = r4_fft_safe(reshape(x, n, []), cfg);
pos = 4 * ef(:, 2) + ef(:, 3) + 1;
idx = sub2ind(size(y), pos, ef(:, 1) + 1);
fft_err = sum(real(y(idx)) ~= ef(:, 4) | imag(y(idx)) ~= ef(:, 5));

% Bartlett PSD, every bin of every estimate, and the bin indices
acc = bartlett_psd_fixed(x, cfg);
perm = digit_reverse4((0:n-1).', cfg.log4n);
pos = 4 * ep(:, 2) + ep(:, 3) + 1;
idx = sub2ind(size(acc), pos, ep(:, 1) + 1);
psd_err = sum(acc(idx) ~= ep(:, 5));
bin_err = sum(perm(pos) ~= ep(:, 4));

pass = (rom_err == 0) && (fft_err == 0) && (psd_err == 0) && (bin_err == 0);
msg = sprintf('ROM %d, FFT %d/%d, PSD %d/%d, bins %d mismatches', rom_err, ...
              fft_err, size(ef, 1), psd_err, size(ep, 1), bin_err);
end

function s = pass_str(b)
if b
    s = 'PASS';
else
    s = 'FAIL';
end
end
