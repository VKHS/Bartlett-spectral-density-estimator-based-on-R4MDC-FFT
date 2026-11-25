function r = digit_reverse4(i, ndigits)
%DIGIT_REVERSE4  Reverse the base-4 digits of the integers in i.
%   r = digit_reverse4(i, S) treats every element of i as an S-digit base-4
%   number.  digit_reverse4(0:N-1, log4(N)) maps the R4MDC output position
%   4*tau + q (beat tau, lane q) to the natural bin index k; it is its own
%   inverse.

v = double(i);
r = zeros(size(v));
for d = 1:ndigits
    r = r * 4 + mod(v, 4);
    v = floor(v / 4);
end
end
