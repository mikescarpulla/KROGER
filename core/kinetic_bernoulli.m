function [B, dB] = kinetic_bernoulli(x)
% Bernoulli function B(x) = x/(exp(x)-1) and its derivative dB/dx.
% Used in the Scharfetter-Gummel flux.  Robust for all real x:
%   large positive x : B -> x*exp(-x) -> 0
%   large negative x : B -> -x
%   small |x|        : Taylor series
% Identity used for the derivative:  B'(x) = B(x)*(1 - x - B(x))/x
B = zeros(size(x));
dB = zeros(size(x));
small = abs(x) < 1e-4;
xs = x(small);
B(small) = 1 - xs/2 + xs.^2/12;
dB(small) = -0.5 + xs/6;
big = ~small;
xb = x(big);
em1 = expm1(xb);
Bb = xb./em1;
Bb(isinf(em1)) = 0;
B(big) = Bb;
dB(big) = Bb.*(1 - xb - Bb)./xb;
end
