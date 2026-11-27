function [eta] = eta_Fermi_Dirac(n, Nc3D)
% function [eta] = eta_Fermi_Dirac(n, Nc3D)
% Inverts the Fermi-Dirac integral of order 1/2 for a 3D density of states
% dos = c*sqrt(E-Ec): finds eta = (EF-Ec)/kBT with n = Nc3D*F_{1/2}(eta)
% (see n_Fermi_Dirac.m).  eta is positive if EF is above Ec and negative if
% it is in the gap.  This works for holes too - it is up to the user to
% turn eta into EF relative to the right band.
%
% n can be a scalar or an array of any shape; Nc3D is a scalar or an array
% of the same size.  n = 0 gives eta = -Inf.
%
% Method (vectorized):
%   r = n/Nc3D < exp(-2): exact series eta = ln(r) + sum_k A_k r^k from the
%       inversion of the series of F_{1/2} (the first four A_k are the
%       Joyce-Dixon coefficients); 7 terms give full double precision here
%   otherwise: Newton iteration on ln(F_{1/2}) (concave, monotone), started
%       from the series or from the degenerate limit (3*sqrt(pi)*r/4)^(2/3)
isBadN = any(n(:) < 0) || ~isreal(n);
if isBadN
    error('n must be a non-negative real number');
end
isBadNc = any(Nc3D(:) < 0) || ~isreal(Nc3D);
if isBadNc
    error('Nc3D must be a non-negative real number');
end
sz = size(n);
r = n(:)./Nc3D(:);
eta = -Inf(size(r));
A = [0.35355339059327376 -0.0049500897298752548 0.00014838577128872334 -4.4256301189967067e-6 1.0063616447483109e-7 -4.2724054185732815e-10 -1.1749265319309478e-10];

ser = (r > 0) & (r < exp(-2));
hasSer = any(ser);
if hasSer
    rs = r(ser);
    rk = rs;
    ds = zeros(size(rs));
    for k = 1:numel(A)
        ds = ds + A(k)*rk;
        rk = rk.*rs;
    end
    eta(ser) = log(rs) + ds;
end

nw = r >= exp(-2);
hasNw = any(nw);
if hasNw
    rn = r(nw);
    lr = log(rn);
    en = (3*sqrt(pi)*rn/4).^(2/3);
    small = rn < 1;
    en(small) = lr(small) + rn(small)/sqrt(8);
    for it = 1:60
        [F, Fm] = n_Fermi_Dirac(en, 1);
        step = (log(F) - lr).*F./Fm;
        step = max(min(step, 5), -5);
        en = en - step;
        stepmax = max(abs(step));
        isDone = stepmax < 1e-13;
        if isDone
            break
        end
    end
    eta(nw) = en;
end
eta = reshape(eta, sz);
end
