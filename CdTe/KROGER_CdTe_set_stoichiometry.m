function conditions = KROGER_CdTe_set_stoichiometry(conditions, defects, x_Te)
% Fixes the composition of a KROGER CdTe problem to the atomic fraction
% x_Te = [Te]/([Te] + [Cd]) at every temperature, with the fixed-composition
% Newton solver (core/README_fixed_composition.md).  With N_FU formula units
% per cm^3 (from conditions.num_sites and conditions.host_element_sites)
% and the defect totals Te_def and Cd_def (relative to the perfect crystal),
%   x_Te = (N_FU + Te_def)/(2*N_FU + Te_def + Cd_def)
% which is exactly the linear constraint
%   (1 - x_Te)*Te_def - x_Te*Cd_def = (2*x_Te - 1)*N_FU
% at any distance from x_Te = 1/2.  The chemical potentials move along the
% host line mu_Cd + mu_Te = G_CdTe; the starting mu
% (conditions.muT_equilibrium) must lie on it (e.g. Te-rich).  Usable as
% the apply function of a stoichiometry loop variable in
% KROGER_loop_calculation.
names = cellstr(defects.element_names);
iCd = find(strcmp(names, 'Cd'));
iTe = find(strcmp(names, 'Te'));
num_sites_Cd = conditions.num_sites(conditions.host_element_sites{strcmp(conditions.host_element_names, 'Cd')});
num_sites_Te = conditions.num_sites(conditions.host_element_sites{strcmp(conditions.host_element_names, 'Te')});
formula_units = (sum(num_sites_Cd) + sum(num_sites_Te))/2;
A = zeros(1, defects.num_elements);
A(iCd) = -x_Te;
A(iTe) = 1 - x_Te;
conditions.fixed_composition_flag = 'On';
conditions.fixed_composition_A = A;
conditions.fixed_composition_b = (2*x_Te - 1)*formula_units;
% this row counts whole formula units away from x = 1/2 (its dot product
% with the host coefficients [1 1] is 1 - 2*x_Te), so no host-coefficient
% orthogonality check applies
if isfield(conditions, 'fixed_composition_host_coeffs')
    conditions = rmfield(conditions, 'fixed_composition_host_coeffs');
end
conditions.search_method_flag = 'Newton';
end
