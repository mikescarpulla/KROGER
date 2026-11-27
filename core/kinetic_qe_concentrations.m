function [c, dcdEF] = kinetic_qe_concentrations(model, conditions, T, EFloc, Cfam)
% Electronic quasi-equilibrium concentrations.
%   EFloc : 1 x J local Fermi level measured from the local band edges on
%           the KROGER scale, i.e. EF_abs + psi (eV)
%   Cfam  : nfam x J (or nfam x 1) frozen family totals (cm^-3)
% Each family's chargestates are Boltzmann-distributed at EFloc with fixed
% family total; all electronic carriers (core/carrier_concentrations.m:
% band carriers and self-trapped carriers) follow EFloc.
% T must be the temperature the model was built at.
% Returns c (Ns x J) and dc/dEFloc (Ns x J, per eV).
kT = conditions.kB*T;
b = model.bands;
J = numel(EFloc);
Ns = model.Ns;
nfam = numel(model.fam_names);
isCol = size(Cfam, 2) == 1;
if isCol
    Cfam = repmat(Cfam, 1, J);
end
c = zeros(Ns, J);
dcdEF = zeros(Ns, J);
for f = 1:nfam
    mem = model.fam_members{f};
    lw = model.lnN(mem) - (model.g(mem) + model.q(mem)*EFloc)/kT;
    mx = max(lw, [], 1);
    w = exp(lw - mx);
    w = w./sum(w, 1);
    c(mem, :) = Cfam(f, :).*w;
    qbar = sum(model.q(mem).*w, 1);
    dcdEF(mem, :) = -c(mem, :).*(model.q(mem) - qbar)/kT;
end
% electronic carriers (band and self-trapped) follow EFloc
[cc, ~, dcc] = carrier_concentrations(EFloc, kT, b.Ec, b.Ev, b.Nc, b.Nv, conditions);
c(model.icar, :) = cc;
dcdEF(model.icar, :) = dcc;
end
