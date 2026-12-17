function [c, dcdEF] = D3RP_profile_qe_concentrations(model, conditions, T, EFloc, Cfam)
% core/kinetic_qe_concentrations.m with the band profile of the model
% (D3RP_band_profile.m): each family Boltzmann-distributed at the local
% Fermi level EFloc (1 x J) with the totals Cfam (nfam x J), the carriers at
% EFloc with the local levels and densities of states.
% Returns c and dc/dEFloc (Ns x J).
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (profile_qe_concentrations).
profile = model.band_profile;
kT = conditions.kB*T;
EFloc = EFloc(:)';
J = numel(EFloc);
if size(Cfam, 2) == 1
    Cfam = repmat(Cfam, 1, J);
end
g = model.g(:) + profile.shift_g;
lnN = model.lnN(:) + profile.shift_lnN;
c = zeros(model.Ns, J);
dcdEF = zeros(model.Ns, J);
for f = 1:numel(model.fam_names)
    members = model.fam_members{f};
    lw = lnN(members, :) - (g(members, :) + model.q(members)*EFloc)/kT;
    w = exp(lw - max(lw, [], 1));
    w = w./sum(w, 1);
    c(members, :) = Cfam(f, :).*w;
    q_mean = sum(model.q(members).*w, 1);
    dcdEF(members, :) = -c(members, :).*(model.q(members) - q_mean)/kT;
end
icar = model.icar;
eta = -(g(icar, :) + model.q(icar)*EFloc)/kT;
if strcmpi(conditions.Boltz_or_FD_flag, 'boltz')
    x = eta;
else
    x = carrier_lnr_from_eta(eta, model.car_is_band, model.car_degen, conditions);
end
c(icar, :) = exp(lnN(icar, :) + x);
[~, dd] = carrier_degeneracy(x, model.car_is_band, model.car_degen, conditions);
dcdEF(icar, :) = c(icar, :).*model.car_sgn(:)./(1 + dd)/kT;
end
