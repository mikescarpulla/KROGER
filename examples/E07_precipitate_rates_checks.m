%% E07_precipitate_rates_checks.m
% Checks of the precipitate (cluster) rate model, precips_rates, for Te
% precipitates in CdTe attached by Te interstitials:
%   (1) detailed balance: with the defects in full equilibrium and the
%       size distribution equal to the constrained equilibrium embryo
%       distribution (precips_initial), every face flux between unit-width
%       cells vanishes (the grouped cells hold < 1e-140 cm^-3 here, so
%       their equilibrium is tested in E08 instead, where Te_i end at the
%       Gibbs-Thomson solubility of 7e4-atom precipitates)
%   (2) Te units and charge are conserved by the rates
%   (3) the analytic Jacobian agrees with finite differences:
%       ln c columns by central differences, error measured against the
%       gross turnover of each row, on the species rows and the
%       unit-width cells (on grouped cells the flux depends on
%       exp(h*s) with h up to 1e8 atoms, so no finite step is accurate);
%       z columns are exact (the rates are linear in z)

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'CdTe'))
[conditions, defects, rxns, precips] = CdTe_kinetic_setup(false);
T = 900;
m = kinetic_network(defects, conditions, T, rxns);
mu = [-0.9 0] + [0.1 -0.1];
eq = kinetic_equilibrium(m, conditions, T, mu, zeros(1, 0), zeros(1, 0));
precips_cells = precips_setup(precips, m, defects);
precips_data = precips_at_T(precips_cells, precips, m, conditions, T);
fprintf('%d size cells (%d of width 1), largest cell %g..%g atoms\n', precips_cells.nz, precips_cells.nexp, precips_cells.cell_a(end), precips_cells.cell_b(end));
kbb = 1e3;

%% (1) detailed balance
z = precips_initial(precips_cells, precips, m, conditions, T, eq.c);
lnc = log(eq.c);
[del, ddel] = carrier_degeneracy(lnc(m.icar) - m.lnN(m.icar), m.car_is_band, m.car_degen, conditions);
[Fc, Fz, ~, ~, ~, ~, ax] = precips_rates(precips_cells, precips_data, m, lnc, del, ddel, z, kbb, false);
ok = (z(1:end-1) > 1e-200) & (z(2:end) > 1e-200);
unit = ok & precips_cells.face_h(:) == 1;
fprintf('\n(1) at equilibrium (Te-poor side of the Te solubility, mu = %s)\n', mat2str(mu));
report_check('unit-width faces: max |net|/gross', max(abs(ax.J_net(unit))./ax.J_gross(unit)), 1e-12);

%% (2) conservation at a non-equilibrium point (deterministic perturbation)
z2 = 1e8*exp(0.3*sin(1.7*(1:precips_cells.nz)'));
lnc2 = lnc + 0.2*sin(2.3*(1:numel(lnc))');
[del2, ddel2] = carrier_degeneracy(lnc2(m.icar) - m.lnN(m.icar), m.car_is_band, m.car_degen, conditions);
[Fc, Fz, Jcc, Jcz, Jzc, Jzz, ~, Gc, Gz] = precips_rates(precips_cells, precips_data, m, lnc2, del2, ddel2, z2, kbb, true);
units_rate = precips_cells.units'*Fz + sum(Fc(precips_cells.mono).*precips_cells.mono_sgn);
fprintf('\n(2) conservation away from equilibrium\n');
report_check('Te units: |rate of change| / max|units*Fz|', abs(units_rate)/max(abs(Fz.*precips_cells.units)), 1e-12);
report_check('charge: |sum q*Fc| / max|Fc|', abs(m.q'*Fc)/max(abs(Fc)), 1e-12);

%% (3) Jacobian
rows = [(1:m.Ns)'; m.Ns + find(precips_cells.cell_b(:) - precips_cells.cell_a(:) == 0)];
G = [Gc; Gz] + 1e-300;
errc = 0;
for j = [precips_cells.mono' m.ih]
    h = 1e-3;
    lp = lnc2;
    lp(j) = lp(j) + h;
    lm = lnc2;
    lm(j) = lm(j) - h;
    [dp, ~] = carrier_degeneracy(lp(m.icar) - m.lnN(m.icar), m.car_is_band, m.car_degen, conditions);
    [dm, ~] = carrier_degeneracy(lm(m.icar) - m.lnN(m.icar), m.car_is_band, m.car_degen, conditions);
    [Fcp, Fzp] = precips_rates(precips_cells, precips_data, m, lp, dp, ddel2, z2, kbb, false);
    [Fcm, Fzm] = precips_rates(precips_cells, precips_data, m, lm, dm, ddel2, z2, kbb, false);
    num = [Fcp - Fcm; Fzp - Fzm]/(2*h);
    ana = full([Jcc(:, j); Jzc(:, j)]);
    errc = max(errc, max(abs(num(rows) - ana(rows))./G(rows)));
end
errz = 0;
for j = [1 2 10 precips_cells.nexp precips_cells.nexp+1 precips_cells.nexp+5 precips_cells.nz-1 precips_cells.nz]
    h = z2(j);
    z3 = z2;
    z3(j) = z3(j) + h;
    [Fc3, Fz3] = precips_rates(precips_cells, precips_data, m, lnc2, del2, ddel2, z3, kbb, false);
    num = [Fc3 - Fc; Fz3 - Fz]/h;
    ana = full([Jcz(:, j); Jzz(:, j)]);
    errz = max(errz, max(abs(num - ana))/max(max(abs(ana)), 1e-300));
end
fprintf('\n(3) Jacobian vs finite differences\n');
report_check('ln c columns (monomers, holes): max |error|/gross', errc, 1e-5);
report_check('z columns', errz, 1e-10);
