%% E46_tunneling_exit_spread.m
% The smooth tunneling exit (conditions.schottky_tunneling_exit_spread = tau,
% D3RP/D3RP_schottky_tunneling_exit_shares.m; off by default).  The tunneled
% electrons of each energy are put at the deepest turning point of the
% barrier, and that point jumps when a second hump of the barrier deeper in
% rises through the energy.  The source term then jumps, and the Newton
% iteration of a run can cycle between the two sides of the jump.  With tau
% the electrons of a bin leave from every forbidden sub-point, with a share
% that falls as exp(-R/tau) with the WKB exponent R still ahead of it, so
% the exit moves continuously.
%   (a) a second hump rising through the energies: the generation jumps
%       without the spread and moves continuously with tau = 1
%   (b) the derivatives with tau = 1 against finite differences
%   (c) a small tau gives the deepest exit back; tau = 0 is the same as no
%       field; the per-energy current (D3RP_schottky_tunneling_net.m) equals
%       the source's
%   (d) the same numbers as pyKROGER
% pyKROGER: tests/test_d3rp_tunneling_feedback.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
T = 300;
x_nm = [(0:19)*0.1, 2*1.15.^(0:39)];
x_nm = x_nm(x_nm < 400)';
EFn = -0.3 + 0.25*exp(-x_nm/5);
plain = struct('schottky_tunneling_mass', 0.3, 'schottky_ifl_eps_r', 10, 'schottky_richardson_A_cm2K2', 36);
spread = plain;
spread.schottky_tunneling_exit_spread = 1;
% a triangular barrier at 4 MV/cm with a bump at 3 nm and a second hump of
% height h at 12 nm
profile = @(h) max(1.0 - 4e6*x_nm*1e-7, -0.05) + 0.1*exp(-((x_nm - 3)/1.5).^2) + h*exp(-((x_nm - 12)/2).^2);
floor_eV = D3RP_schottky_tunneling_source(x_nm, profile(0.25), EFn, T, plain, [], false).floor_eV;

fprintf('\n(a) a second hump rising through the energies\n');
heights = 0.0926 + (0:100)*1e-6;
largest = zeros(1, 2);
for option = 1:2
    if option == 1
        c = plain;
    else
        c = spread;
    end
    previous = [];
    for k = 1:numel(heights)
        source = D3RP_schottky_tunneling_source(x_nm, profile(heights(k)), EFn, T, c, floor_eV, false);
        if ~isempty(previous)
            largest(option) = max(largest(option), max(abs(source.generation - previous))/max(abs(source.generation)));
        end
        previous = source.generation;
    end
end
fprintf('  largest change of the generation over steps of 1e-6 eV in h: %.3e deepest exit, %.3e with tau = 1\n', largest(1), largest(2));
report_check('the deepest exit jumps (more than 10% of the largest generation)', 0.1 - min(largest(1), 0.1), 0);
report_check('with tau = 1 it moves continuously (relative change per step)', largest(2), 1e-3);

fprintf('\n(b) the derivatives with tau = 1\n');
barrier = profile(0.25);
source = D3RP_schottky_tunneling_source(x_nm, barrier, EFn, T, spread, floor_eV, true);
scale = max(abs(source.dgeneration_db(:))) + max(abs(source.dgeneration_df(:)));
step = 1e-7;
worst = 0;
for which = 1:2
    for j = 1:source.num_nodes
        b_up = barrier;
        b_down = barrier;
        f_up = EFn;
        f_down = EFn;
        if which == 1
            b_up(j) = b_up(j) + step;
            b_down(j) = b_down(j) - step;
            analytic_generation = source.dgeneration_db(:, j);
            analytic_flux = source.dface_flux_db(:, j);
        else
            f_up(j) = f_up(j) + step;
            f_down(j) = f_down(j) - step;
            analytic_generation = source.dgeneration_df(:, j);
            analytic_flux = source.dface_flux_df(:, j);
        end
        up = D3RP_schottky_tunneling_source(x_nm, b_up, f_up, T, spread, floor_eV, false);
        down = D3RP_schottky_tunneling_source(x_nm, b_down, f_down, T, spread, floor_eV, false);
        worst = max(worst, max(abs((up.generation - down.generation)/(2*step) - analytic_generation))/scale);
        worst = max(worst, max(abs((up.face_flux - down.face_flux)/(2*step) - analytic_flux))/scale);
    end
end
report_check('derivatives against finite differences (relative)', worst, 1e-6);
total = sum(source.generation);
report_check('the generated electrons carry the net current (relative)', abs(total*1.602176634e-19 - source.J_net_A_cm2)/abs(source.J_net_A_cm2), 1e-12);
beyond = total - cumsum(source.generation);
report_check('the flux through each face is what is generated beyond it (relative)', max(abs(source.face_flux - beyond(1:numel(source.face_flux))))/abs(total), 1e-12);

fprintf('\n(c) small and zero tau, and the per-energy current\n');
deepest = D3RP_schottky_tunneling_source(x_nm, barrier, EFn, T, plain, floor_eV, false);
small = plain;
small.schottky_tunneling_exit_spread = 1e-3;
narrow = D3RP_schottky_tunneling_source(x_nm, barrier, EFn, T, small, floor_eV, false);
report_check('tau = 1e-3 gives the deepest exit (relative)', max(abs(narrow.generation - deepest.generation))/max(abs(deepest.generation)), 1e-3);
zero = plain;
zero.schottky_tunneling_exit_spread = 0;
withZero = D3RP_schottky_tunneling_source(x_nm, barrier, EFn, T, zero, floor_eV, true);
deepestJacobian = D3RP_schottky_tunneling_source(x_nm, barrier, EFn, T, plain, floor_eV, true);
report_check('tau = 0 is the same as no field', max(abs([withZero.generation - deepest.generation; withZero.dgeneration_db(:) - deepestJacobian.dgeneration_db(:)])), 0);
perEnergy = D3RP_schottky_tunneling_net(x_nm*1e-3, barrier, EFn, T, spread, struct('energy_floor_eV', floor_eV));
report_check('the per-energy current equals the source''s (relative)', abs(perEnergy.J_net_A_cm2 - source.J_net_A_cm2)/abs(source.J_net_A_cm2), 1e-12);

fprintf('\n(d) the same numbers as pyKROGER\n');
mean_exit_nm = sum(source.generation.*x_nm(1:source.num_nodes))/total;
values = [source.floor_eV, source.J_net_A_cm2, source.J_forward_A_cm2, total, mean_exit_nm];
fprintf('  floor %.12e eV, J_net %.12e, J_forward %.12e A/cm2, generation %.12e 1/(cm2 s), mean exit %.12e nm\n', values);
python = [-6.889469953684e-02, 1.605016747327e+01, 1.617108455293e+01, 1.001772659310e+20, 5.988943620399e+00];
report_check('as in pyKROGER (relative)', max(abs(values - python)./abs(python)), 1e-10);

fprintf('\n(e) the problem checker\n');
parameters = D3RP_hypothetical_AB_parameters();
[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);
field = 'schottky_tunneling_exit_spread';
for value = [-1, 1]
    checked = conditions;
    checked.(field) = value;
    report = D3RP_problem_check(checked, defects, rxns, 'D3RP1D_TD');
    is_error = any(~cellfun(@isempty, strfind(report.errors, field)));
    is_note = any(~cellfun(@isempty, strfind(report.notes, field)));
    if value < 0
        report_check('a negative value is an error', double(~is_error), 0);
    else
        report_check('a value without schottky_tunneling_feedback is a note', double(~is_note || is_error), 0);
    end
end
checked = conditions;
checked.(field) = [1, 2];
report = D3RP_problem_check(checked, defects, rxns, 'D3RP1D_TD');
report_check('two values are an error', double(~any(~cellfun(@isempty, strfind(report.errors, field)))), 0);
