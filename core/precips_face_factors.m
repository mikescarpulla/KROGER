function [g1, g2, dl1, dl2] = precips_face_factors(s, h)
% Exponential-fitting (Scharfetter-Gummel) factors of the size-space flux
% across a face of spacing h between two cells, for per-step attachment
% and detachment frequencies A and B (s = ln(B/A)):
%   up-flux   U = g1(s)*A*f_lo,   g1 = h*(e^s - 1)/(e^(h*s) - 1)
%   down-flux D = g2(s)*B*f_hi,   g2 = g1*e^((h-1)*s)
% (units per time; the number of precipitates crossing is (U - D)/h).
% U = D exactly when f_hi/f_lo = (A/B)^h (detailed balance), and for
% h = 1 g1 = g2 = 1, the discrete master equation.  dl1, dl2 = d ln g / ds.
s = max(min(s, 700), -700);
g1 = ones(size(s));
g2 = ones(size(s));
dl1 = zeros(size(s));
dl2 = zeros(size(s));
sm = abs(h.*s) < 1e-6;
g1(sm) = 1 + (1 - h(sm)).*s(sm)/2;
g2(sm) = 1 + (h(sm) - 1).*s(sm)/2;
dl1(sm) = (1 - h(sm))/2 + (1 - h(sm).^2).*s(sm)/12;
dl2(sm) = dl1(sm) + (h(sm) - 1);
L = ~sm;
sL = s(L);
hL = h(L);
lg1 = log(hL) + local_lem1(sL) - local_lem1(hL.*sL);
g1(L) = exp(lg1);
g2(L) = exp(lg1 + (hL - 1).*sL);
dl1(L) = -1./expm1(-sL) + hL./expm1(-hL.*sL);
dl2(L) = dl1(L) + (hL - 1);
end


function v = local_lem1(y)
% ln|e^y - 1|, stable for any sign and size of y
v = zeros(size(y));
pos = y > 0;
v(pos) = y(pos) + log(-expm1(-y(pos)));
v(~pos) = log(-expm1(y(~pos)));
end
