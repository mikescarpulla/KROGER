function conditions = KROGER_CdTe_set_stoichiometry(conditions, defects, x_Te)
% Fixes the composition of a KROGER CdTe problem to the atomic fraction
% x_Te = [Te]/([Te] + [Cd]) at every temperature, with the fixed-composition
% Newton solver (core/README_fixed_composition.md).  The constraint is on
% the defect excess of Te over Cd, [Te]_def - [Cd]_def = (2 x_Te - 1)*2*N_FU
% (N_FU = formula units per cm^3, from conditions.num_sites and
% conditions.host_element_sites; exact to first order in the defect
% density), with mu_Cd + mu_Te = G_CdTe along the host line.  The starting
% mu (conditions.muT_equilibrium) must lie on that line (e.g. Te-rich).
% Usable as the apply function of a stoichiometry loop variable in
% KROGER_loop_calculation.
names = cellstr(defects.element_names);
iCd = find(strcmp(names, 'Cd'));
iTe = find(strcmp(names, 'Te'));
num_sites_Cd = conditions.num_sites(conditions.host_element_sites{strcmp(conditions.host_element_names, 'Cd')});
num_sites_Te = conditions.num_sites(conditions.host_element_sites{strcmp(conditions.host_element_names, 'Te')});
formula_units = (sum(num_sites_Cd) + sum(num_sites_Te))/2;
A = zeros(1, defects.num_elements);
A(iCd) = -1;
A(iTe) = 1;
host_coeffs = zeros(1, defects.num_elements);
host_coeffs(iCd) = 1;
host_coeffs(iTe) = 1;
conditions.fixed_composition_flag = 'On';
conditions.fixed_composition_A = A;
conditions.fixed_composition_b = (2*x_Te - 1)*2*formula_units;
conditions.fixed_composition_host_coeffs = host_coeffs;
conditions.search_method_flag = 'Newton';
end
