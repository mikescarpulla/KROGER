%% E19_diffusion_direction_Ga2O3.m
% Diffusion along a crystallographic direction in monoclinic beta-Ga2O3
% (KROGER.D3RP1D: conditions.depth_direction, diffusion_anisotropy_flag).
% The defect database gives each diffusion tensor in the crystal frame
% e1 = a*, e2 = b, e3 = c as relative Arrhenius factors (from computed
% diffusivities: only their ratios are used) scaled by the database D along
% a reference direction (core/diffusion_coefficients.m).  Checks:
%   (1) Miller indices -> unit vectors: [010] = (010) normal = b; the (001)
%       normal is c* at beta - 90 deg from c; [102] lies in the (-201) plane;
%       the (001)/(-201) interplanar angle equals the monoclinic formula
%   (2) the capture diffusivity (ellipsoid capacitance, Carlson R_F) equals
%       the integral it stands for and the closed forms for spheroids
%   (3) n_ref'*D*n_ref along each reference direction gives back the
%       database cs_Do*exp(-cs_Emigration/kBT)
%   (4) with diffusion_anisotropy_flag = 'Off' every D is the database D
% then prints the diffusivities normal to (010) = [010] (superlattice
% experiments), (001) and (-201) wafers, with the size of the a*-c
% off-diagonal element that the tensors leave out (bounded by
% |D13| <= sqrt(D11*D33)).

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
[conditions, defects, rxns] = D3RP_Ga2O3_setup();
lattice = conditions.lattice_constants_A;
angles = conditions.lattice_angles_deg;
beta = angles(2);

%% (1) directions
fprintf('(1) crystal directions (frame a*, b, c)\n');
n010 = crystal_direction_vector('[010]', lattice, angles);
n_010 = crystal_direction_vector('(010)', lattice, angles);
n001 = crystal_direction_vector('(001)', lattice, angles);
n201 = crystal_direction_vector('(-201)', lattice, angles);
v102 = crystal_direction_vector('[102]', lattice, angles);
report_check('[010] and (010) normal along b', norm(n010 - [0 1 0]) + norm(n_010 - [0 1 0]), 1e-14);
report_check('(001) normal: |angle to c - (beta - 90)| (deg)', abs(acosd(n001(3)) - (beta - 90)), 1e-10);
report_check('[102] in the (-201) plane: |[102].n(-201)|', abs(v102*n201'), 1e-14);
a = lattice(1);
b = lattice(2);
c = lattice(3);
h1 = 0;
k1 = 0;
l1 = 1;
h2 = -2;
k2 = 0;
l2 = 1;
inv_d1 = sqrt((h1^2/a^2 + k1^2*sind(beta)^2/b^2 + l1^2/c^2 - 2*h1*l1*cosd(beta)/(a*c)))/sind(beta);
inv_d2 = sqrt((h2^2/a^2 + k2^2*sind(beta)^2/b^2 + l2^2/c^2 - 2*h2*l2*cosd(beta)/(a*c)))/sind(beta);
cos_phi = (h1*h2/a^2 + k1*k2*sind(beta)^2/b^2 + l1*l2/c^2 - (l1*h2 + l2*h1)*cosd(beta)/(a*c))/(sind(beta)^2*inv_d1*inv_d2);
fprintf('    (001)/(-201) interplanar angle %.3f deg\n', acosd(cos_phi));
report_check('|angle from vectors - monoclinic formula| (deg)', abs(acosd(n001*n201') - acosd(cos_phi)), 1e-10);

%% (2) capture diffusivity
fprintf('\n(2) capture diffusivity of anisotropic tensors\n');
test_tensors = [1 1e-3 3e-4; 1 0.2 0.08; 1e-7 2e-10 4e-11];
worst = 0;
for r = 1:size(test_tensors, 1)
    d = test_tensors(r, :)/max(test_tensors(r, :));
    integrand = @(t) 1./sqrt((t + 1/d(1)).*(t + 1/d(2)).*(t + 1/d(3)));
    R_F = 0.5*quadgk(integrand, 0, Inf, 'RelTol', 1e-12, 'AbsTol', 0);
    D_integral = max(test_tensors(r, :))*sqrt(prod(d))/R_F;
    worst = max(worst, abs(diffusion_capture_coefficient(test_tensors(r, :))/D_integral - 1));
end
report_check('max relative difference from the integral', worst, 1e-9);
report_check('isotropic tensor gives D exactly', abs(diffusion_capture_coefficient([2.5e-9 2.5e-9 2.5e-9]) - 2.5e-9), 0);
% spheroids have closed-form capacitances: prolate (two fast axes, semi-axes
% 1, 1, A in the scaled space) and oblate (one fast axis, semi-axes A, A, 1)
small = 1e-6;
A = 1/sqrt(small);
D_prolate = sqrt(small)*sqrt(A^2 - 1)/acosh(A);
D_oblate = small*sqrt(A^2 - 1)/acos(1/A);
report_check('two fast axes (prolate spheroid): relative difference', abs(diffusion_capture_coefficient([1 1 small])/D_prolate - 1), 1e-12);
report_check('one fast axis (oblate spheroid): relative difference', abs(diffusion_capture_coefficient([1 small small])/D_oblate - 1), 1e-12);

%% (3) and (4) the database D along the reference directions; flag Off
T = conditions.T_anneal;
diffusion = diffusion_coefficients(defects, conditions, T);
worst = 0;
for k = 1:defects.num_cs
    hasReference = ~isempty(defects.cs_D_reference_direction{k}) && diffusion.D_reference(k) > 0;
    if hasReference
        n_ref = crystal_direction_vector(defects.cs_D_reference_direction{k}, lattice, angles);
        worst = max(worst, abs(sum(n_ref.^2.*diffusion.D_axes(k, :))/diffusion.D_reference(k) - 1));
    end
end
fprintf('\n(3) database D along the reference directions at %.0f K\n', T);
report_check('max |n_ref''*D*n_ref/D_database - 1|', worst, 1e-13);
conditions_off = conditions;
conditions_off.diffusion_anisotropy_flag = 'Off';
diffusion_off = diffusion_coefficients(defects, conditions_off, T);
fprintf('\n(4) diffusion_anisotropy_flag = ''Off''\n');
report_check('max |D_depth - D_database| + |D_capture - D_database|', max(abs(diffusion_off.D_depth - diffusion_off.D_reference) + abs(diffusion_off.D_capture - diffusion_off.D_reference)), 0);

%% table: D normal to the wafers used in the experiments
directions = {'[010]', '(001)', '(-201)'};
show = {'V_{Ga2}^{-3}', 'Ga_{i}^{+3}', 'O_{i}^{0}', 'O_{i}^{-2}', 'V_{Ga2}-Sn_{Ga}^{-2}', 'V_{O1}^{+2}'};
for T_show = [1273 1373]
    fprintf('\nD (cm^2/s) at %.0f K along the depth of the wafer; ratio to the (001) value in brackets;\n', T_show);
    fprintf('largest a*-c off-diagonal contribution relative to the value (not in the tensors)\n');
    fprintf('  %-22s %-30s %-30s %-30s %s\n', 'species', directions{:}, 'capture');
    for s = 1:numel(show)
        k = find(strcmp(defects.cs_names, show{s}));
        values = zeros(1, numel(directions));
        off_diagonal = zeros(1, numel(directions));
        for m = 1:numel(directions)
            conditions_m = conditions;
            conditions_m.depth_direction = directions{m};
            diffusion_m = diffusion_coefficients(defects, conditions_m, T_show);
            values(m) = diffusion_m.D_depth(k);
            n = crystal_direction_vector(directions{m}, lattice, angles);
            D_axes = diffusion_m.D_axes(k, :);
            off_diagonal(m) = 2*abs(n(1)*n(3))*sqrt(D_axes(1)*D_axes(3))/values(m);
        end
        isIsotropic = all(D_axes == D_axes(1));
        line = sprintf('  %-22s', show{s});
        for m = 1:numel(directions)
            if isIsotropic
                bound_text = '(isotropic)';
            else
                bound_text = sprintf('+-%.2g', off_diagonal(m));
            end
            line = [line sprintf(' %.2e [%7.3g] %-11s', values(m), values(m)/values(2), bound_text)];
        end
        fprintf('%s %.2e\n', line, diffusion_m.D_capture(k));
    end
end
