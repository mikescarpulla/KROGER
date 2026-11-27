function Phi = carrier_potential(EF, kBT, Ec, Ev, Nc, Nv, conditions)
% Carrier part of the convex potential of the KROGER equilibrium problem:
%   Phi = sum over carriers of kBT * integral of c d(eta),
% so that dPhi/dEF = -(net carrier charge) = -sum_k q_k*c_k (units of e*cm^-3,
% Phi in eV*cm^-3).  Consistent with carrier_concentrations.m for every
% statistics option (Boltzmann, Fermi-Dirac, Hybrid, localized carriers):
% the integral is taken numerically from 30 kBT into the Boltzmann tail,
% where Phi = kBT*c exactly.  EF is a scalar.
cl = carrier_list(Ec, Ev, Nc, Nv, conditions);
Phi = 0;
[xg, wg] = local_gauss8();
for k = 1:cl.K
    E = cl.E(k);
    if cl.q(k) < 0
        % electron-like: c grows with EF; Phi = integral from -Inf to EF of c dE
        E0 = E - 30*kBT;
        if EF <= E0
            c = carrier_concentrations(EF, kBT, Ec, Ev, Nc, Nv, conditions);
            Phi = Phi + kBT*c(k);
            continue
        end
        a = E0;
        b = EF;
    else
        % hole-like: c falls with EF; Phi = integral from EF to +Inf of c dE
        E1 = E + 30*kBT;
        if EF >= E1
            c = carrier_concentrations(EF, kBT, Ec, Ev, Nc, Nv, conditions);
            Phi = Phi + kBT*c(k);
            continue
        end
        a = EF;
        b = E1;
    end
    np = max(1, ceil((b - a)/kBT));
    h = (b - a)/np;
    mid = a + h*((1:np) - 0.5);
    nodes = mid(:)' + 0.5*h*xg(:);
    nodes = nodes(:)';
    w = repmat(0.5*h*wg(:), np, 1);
    edge = E0;
    if cl.q(k) > 0
        edge = E1;
    end
    c = carrier_concentrations([edge nodes], kBT, Ec, Ev, Nc, Nv, conditions);
    Phi = Phi + kBT*c(k, 1) + sum(w(:)'.*c(k, 2:end));
end
end


function [x, w] = local_gauss8()
persistent xs ws
if isempty(xs)
    n = 8;
    b = 0.5./sqrt(1 - (2*(1:n-1)).^(-2));
    Tm = diag(b, 1) + diag(b, -1);
    [V, D] = eig(Tm);
    [xs, ix] = sort(diag(D));
    ws = 2*V(1, ix)'.^2;
end
x = xs;
w = ws;
end
