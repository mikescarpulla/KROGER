function [Ef, Eb, rate, Rp, gross, sR] = kinetic_reaction_rates(rx, c, lnc, delcar)
% Mass-action rates of the reaction network of kinetic_network, for one or
% many points (columns).  Shared by the 1D model KROGER.D3RP1D and the 0D
% kinetic SQ (KROGER.DK.m).
%   c, lnc  : Ns x J concentrations and their logs
%   delcar  : K x J degeneracy corrections of the electronic carriers
%             (core/carrier_degeneracy.m); each direction is reduced by
%             exp(-delta) for every carrier it produces
% Returns the forward and backward rates Ef, Eb (R x J), net rates, the
% species production rates Rp = S*rate (Ns x J), the gross turnover
% |S|*(Ef + Eb) used for row scaling, and the mediated-diffusion factors sR
% (rx.nmed x J, empty when none).
tiny = 1e-300;
lf = rx.lkf + rx.Mf*lnc - rx.Cb*delcar;
lb = rx.lkb + rx.Mb*lnc - rx.Cf*delcar;
% diffusion-limited reactions of mediated species: kf, kb scale with s
sR = [];
hasMedR = rx.nmed > 0;
if hasMedR
    sR = max(rx.medB0 + rx.medB*c, tiny);
    lsR = log(sR);
    lf(rx.medR, :) = lf(rx.medR, :) + lsR;
    lb(rx.medR, :) = lb(rx.medR, :) + lsR;
end
lf = min(lf, 690);
lb = min(lb, 690);
Ef = exp(lf);
Eb = exp(lb);
rate = Ef - Eb;
Rp = rx.S*rate;
gross = rx.Sabs*(Ef + Eb);
end
