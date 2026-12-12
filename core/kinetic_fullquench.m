function fq = kinetic_fullquench(model, conditions, T, Cfam, fixed_charge)
% KROGER-type "full quench": the total concentration of every defect family
% (all chargestates of a defect) is frozen at Cfam (one entry per family in
% model.fam_names; ignored for electronic families such as STH), while the
% chargestate distribution of each family, the carriers and the STH
% re-equilibrate with a common Fermi level at the model temperature.
% fixed_charge (optional): net fixed ionized doping N_D - N_A (cm^-3) added to
% the charge balance (default 0; a layer of a layered wafer, D3RP_layers.m).
if nargin < 5
    fixed_charge = 0;
end
b = model.bands;
EF_lo = b.Ev - 2.5;
EF_hi = b.Ec + 2.5;
Q_lo = local_charge(EF_lo, model, conditions, T, Cfam, fixed_charge);
Q_hi = local_charge(EF_hi, model, conditions, T, Cfam, fixed_charge);
bracketOK = (Q_lo > 0) && (Q_hi < 0);
if ~bracketOK
    error('kinetic_fullquench: charge balance is not bracketed')
end
for it = 1:200
    EF = 0.5*(EF_lo + EF_hi);
    Q = local_charge(EF, model, conditions, T, Cfam, fixed_charge);
    if Q > 0
        EF_lo = EF;
    else
        EF_hi = EF;
    end
    isDone = (EF_hi - EF_lo) < 1e-13;
    if isDone
        break
    end
end
EF = 0.5*(EF_lo + EF_hi);
[Q, c] = local_charge(EF, model, conditions, T, Cfam, fixed_charge);
fq.EF = EF;
fq.c = c;
fq.charge_residual = Q;
end


function [Q, c] = local_charge(EF, model, conditions, T, Cfam, fixed_charge)
c = kinetic_qe_concentrations(model, conditions, T, EF, Cfam(:));
Q = sum(model.q.*c) + fixed_charge;
end
