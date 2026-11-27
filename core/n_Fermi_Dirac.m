function [nFD, dnFD_deta] = n_Fermi_Dirac(eta, Nc3D)
% function [nFD, dnFD_deta] = n_Fermi_Dirac(eta, Nc3D)
% Carrier density for a parabolic 3D density of states using the complete
% Fermi-Dirac integral of order 1/2:
%   nFD = Nc3D*F_{1/2}(eta),  F_j(eta) = 1/Gamma(j+1) * Int_0^Inf x^j/(1+exp(x-eta)) dx
%   eta = (EF-Ec)/kBT for electrons  (use eta = (Ev-EF)/kBT for holes)
% Second output: dnFD/deta = Nc3D*F_{-1/2}(eta), needed for Newton
% iterations and Jacobians.
%
% eta can be a scalar or an array of any shape; Nc3D is a scalar or an
% array of the same size as eta.  Outputs have the shape of eta.
% Nc3D = (1e-6)*2*((2*pi*mstar*kBeV*q*T)/h^2)^(3/2)  (#/cm3)
%
% Method (vectorized):
%   eta <  -2 : alternating series  F_j = sum_k (-1)^(k+1) exp(k*eta)/k^(j+1)
%               (exact; 40 terms give full double precision)
%   eta >= -2 : the half-order Fermi-Dirac algorithm of Mohankumar and
%               Natarajan (trapezoidal rule in y with x = y^2 plus residue
%               correction for the poles), as in the previous scalar
%               version of this file; 14-digit accuracy for eta in [-5, 25].
%               N. Mohankumar & A. Natarajan, Phys. Stat. Sol. (b) 188,
%               635-644 (1995).
sz = size(eta);
eta = eta(:);
isScalarN = isscalar(Nc3D);
if ~isScalarN
    Nc3D = Nc3D(:);
end
F12 = zeros(size(eta));
Fm12 = zeros(size(eta));

lo = eta < -2;
hasLo = any(lo);
if hasLo
    e1 = exp(eta(lo));
    s1 = zeros(size(e1));
    s2 = zeros(size(e1));
    tk = e1;
    for k = 1:40
        s1 = s1 + tk/k^1.5;
        s2 = s2 + tk/sqrt(k);
        tk = -tk.*e1;
    end
    F12(lo) = s1;
    Fm12(lo) = s2;
end

hi = ~lo;
hasHi = any(hi);
if hasHi
    eh = eta(hi);
    F12(hi) = local_MN(0.5, eh)*2/sqrt(pi);
    Fm12(hi) = local_MN(-0.5, eh)/sqrt(pi);
end

nFD = reshape(Nc3D.*F12, sz);
dnFD_deta = reshape(Nc3D.*Fm12, sz);
end


function FD_int = local_MN(aj, eta)
% Vectorized Mohankumar-Natarajan evaluation of
%   Int_0^Inf x^aj/(1+exp(x-eta)) dx   (no 1/Gamma(1+aj) factor)
% for aj = 1/2 or -1/2.  Same steps as the original scalar routine.
h = 0.5;
range = 8*ones(size(eta));
pos = eta > 0;
range(pos) = sqrt(eta(pos) + 64);
nmax = floor(range/h);
sumT = zeros(size(eta));
isMinusHalf = aj == -0.5;
if isMinusHalf
    sumT = 1./(1 + exp(-eta));
end
for i = 1:max(nmax)
    u = i*h;
    ff = 2*(u^(2*aj + 1))./(1 + exp(u*u - eta));
    use = i <= nmax;
    sumT(use) = sumT(use) + ff(use);
end

% residue (pole) correction
pol = zeros(size(eta));
active = true(size(eta));
npole = 0;
while any(active)
    npole = npole + 1;
    bk = (2*npole - 1)*pi;
    rho = sqrt(eta.^2 + bk^2);
    tk = zeros(size(eta));
    neg = eta < 0;
    zer = eta == 0;
    pst = eta > 0;
    tk(neg) = -aj*(atan(-bk./eta(neg)) + pi);
    tk(zer) = 0.5*pi*aj;
    tk(pst) = aj*atan(bk./eta(pst));
    rk = -(rho.^aj);
    rk(neg) = -rk(neg);
    ak = (2*pi/h)*sqrt(0.5*(rho + eta));
    bk1 = (2*pi/h)*sqrt(0.5*(rho - eta));
    active = bk1 <= 14*pi;
    gama = exp(bk1(active));
    t1 = gama.*sin(ak(active) + tk(active)) - sin(tk(active));
    t2 = 1 - 2*gama.*cos(ak(active)) + gama.^2;
    pol(active) = pol(active) + 4*pi*rk(active).*t1./t2;
end
FD_int = sumT*h + pol;
end
