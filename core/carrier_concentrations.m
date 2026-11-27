function [c, cl, dc_dEF] = carrier_concentrations(EF, kBT, Ec, Ev, Nc, Nv, conditions)
% Concentrations of all electronic carriers (carrier_list.m) at Fermi
% level(s) EF and temperature kBT.
%   EF        : 1 x J Fermi levels (eV, KROGER scale), or a scalar
%   kBT       : kB*T (eV)
%   Ec, Ev    : band edges at this T (eV)
%   Nc, Nv    : effective densities of states of the reference CB and VB
%   conditions: carrier specification (see carrier_list.m) and the
%               statistics flag Boltz_or_FD_flag ('Boltz', 'FD', 'Hybrid')
% Returns
%   c      : K x J concentrations (cm^-3), one row per carrier
%   cl     : the carrier list (names, charges cl.q, kinds, levels, ...)
%   dc_dEF : K x J derivatives dc/dEF (cm^-3/eV); computed only when
%            this third output is requested
% The net carrier charge density is sum(cl.q.*c, 1) (units of e).
%
% Statistics: band carriers Fermi-Dirac F_1/2 (n = N*F_1/2(eta)), localized
% carriers lattice gas (c = N_sites*g*e^eta/(1+g*e^eta), bounded by the
% site density); 'Boltz' uses c = N*exp(eta) for all.
cl = carrier_list(Ec, Ev, Nc, Nv, conditions);
EF = EF(:)';
J = numel(EF);
eta = (cl.sgn*EF - repmat(cl.sgn.*cl.E, 1, J))/kBT;
isBoltz = strcmpi(conditions.Boltz_or_FD_flag, 'Boltz');
if isBoltz
    x = eta;
else
    x = carrier_lnr_from_eta(eta, cl.is_band, cl.degen, conditions);
end
c = repmat(cl.N, 1, J).*exp(x);
wantDeriv = nargout > 2;
if wantDeriv
    [~, dd] = carrier_degeneracy(x, cl.is_band, cl.degen, conditions);
    dc_dEF = c.*repmat(cl.sgn, 1, J)./(1 + dd)/kBT;
end
end
