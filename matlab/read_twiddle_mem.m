function w = read_twiddle_mem(path, t)
%READ_TWIDDLE_MEM  Read an RTL twiddle ROM image ($readmemh format).
%   w = read_twiddle_mem('rtl/mem/tw_N64_T16.mem', 16) returns the complex
%   column {wr, wi} of T-bit two's-complement words.

fid = fopen(path, 'r');
if fid < 0
    error('read_twiddle_mem:open', 'cannot open %s', path);
end
words = {};
line = fgetl(fid);
while ischar(line)
    line = strtrim(line);
    if ~isempty(line) && ~(numel(line) >= 2 && strcmp(line(1:2), '//'))
        words{end+1, 1} = line; %#ok<AGROW>
    end
    line = fgetl(fid);
end
fclose(fid);
u = hex2dec(words);
wr = floor(u / 2^t);
wi = mod(u, 2^t);
wr(wr >= 2^(t-1)) = wr(wr >= 2^(t-1)) - 2^t;
wi(wi >= 2^(t-1)) = wi(wi >= 2^(t-1)) - 2^t;
w = complex(wr, wi);
end
