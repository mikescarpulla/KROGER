function eq = kinetic_equilibrium(model, conditions, T, mu, fixed_el, fixed_tot, fixed_charge)
% Full (KROGER-type) defect equilibrium in the bulk at the model temperature.
%   mu        : 1 x nel element chemical potentials (eV); use NaN for elements
%               whose total concentration is fixed and -Inf for elements absent
%   fixed_el  : indices of elements with fixed total concentration (e.g. Sn)
%   fixed_tot : their total concentrations (cm^-3)
%   fixed_charge (optional): net fixed ionized doping N_D - N_A (cm^-3) added
%               to the charge balance (default 0; a layer of a layered
%               wafer, D3RP_layers.m)
% Solves charge neutrality for EF (bisection, robust) with the mu of fixed
% elements found at each EF by Newton iteration.  Carriers use the same
% Boltzmann/FD/Hybrid statistics as the transport model.
if nargin < 7
    fixed_charge = 0;
end
kT = conditions.kB*T;
b = model.bands;
Ns = model.Ns;
isDef = model.carrier == 0;
mu_known = mu;
mu_known(fixed_el) = 0;
absent = isinf(mu_known) & (mu_known < 0);
mu_known(absent) = 0;
hasAbsent = any(abs(model.dm(:, absent)) > 0, 2);
base = model.lnN - (model.g - model.dm*mu_known(:))/kT;
base(hasAbsent) = -Inf;
base(~isDef) = -Inf;
dmf = model.dm(:, fixed_el);

EF_lo = b.Ev - 2.5;
EF_hi = b.Ec + 2.5;
Q_lo = local_charge(EF_lo, base, model, dmf, fixed_tot, conditions, kT, fixed_charge);
Q_hi = local_charge(EF_hi, base, model, dmf, fixed_tot, conditions, kT, fixed_charge);
bracketOK = (Q_lo > 0) && (Q_hi < 0);
if ~bracketOK
    error('kinetic_equilibrium: charge balance is not bracketed between Ev-2.5 and Ec+2.5 eV')
end
for it = 1:200
    EF = 0.5*(EF_lo + EF_hi);
    Q = local_charge(EF, base, model, dmf, fixed_tot, conditions, kT, fixed_charge);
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
[Q, c, muf] = local_charge(EF, base, model, dmf, fixed_tot, conditions, kT, fixed_charge);
eq.EF = EF;
eq.c = c;
eq.mu = mu;
eq.mu(fixed_el) = muf;
eq.charge_residual = Q;
end


function [Q, c, muf] = local_charge(EF, base, model, dmf, fixed_tot, conditions, kT, fixed_charge)
b = model.bands;
lnc = base - model.q*EF/kT;
nf = numel(fixed_tot);
muf = zeros(nf, 1);
hasFixed = nf > 0;
if hasFixed
    muf = local_fixed_mu(lnc, dmf, fixed_tot, kT);
    lnc = lnc + dmf*muf/kT;
end
lnc = min(lnc, 690);
c = exp(lnc);
c(model.icar) = carrier_concentrations(EF, kT, b.Ec, b.Ev, b.Nc, b.Nv, conditions);
Q = sum(model.q.*c) + fixed_charge;
end


function muf = local_fixed_mu(lnc, dmf, tot, kT)
% Newton solve of sum_i dmf_ik*c_i(mu) = tot_k in log form
nf = numel(tot);
muf = zeros(nf, 1);
for k = 1:nf
    sel = dmf(:, k) > 0;
    lse = local_lse(lnc(sel) + log(dmf(sel, k)));
    muf(k) = kT*(log(tot(k)) - lse);
end
for it = 1:50
    l = lnc + dmf*muf/kT;
    l = min(l, 690);
    c = exp(l);
    tots = dmf'*c;
    F = log(tots) - log(tot(:));
    Jm = zeros(nf, nf);
    for k = 1:nf
        for m = 1:nf
            Jm(k, m) = sum(dmf(:, k).*dmf(:, m).*c)/(kT*tots(k));
        end
    end
    dmu = -Jm\F;
    dmu = max(min(dmu, 1), -1);
    muf = muf + dmu;
    isDone = max(abs(dmu)) < 1e-12;
    if isDone
        break
    end
end
end


function s = local_lse(v)
v = v(:);
m = max(v);
isInf = isinf(m);
if isInf
    s = m;
    return
end
s = m + log(sum(exp(v - m)));
end
