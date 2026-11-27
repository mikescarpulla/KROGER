function conditions = KROGER_Ga2O3_set_pO2(conditions, defects, pO2)
% Sets the Ga and O chemical potentials of a KROGER Ga2O3 problem to
% equilibrium of Ga2O3 with O2 at partial pressure pO2 (in conditions.P_units)
% at every temperature of conditions.T_equilibrium, through
% Ga_O_Ga2O3_chem_potentials_from_conditions ('pO2-variable'; needs the G
% thermochemistry functions).  Other elements are not changed.  Usable as
% the apply function of a pO2 loop variable in KROGER_loop_calculation.
conditions.T_dep_matrix_mu_flag = 'On';
conditions.mu_conditions_flag = 'pO2-variable';
conditions.pO2 = pO2;
[mu_Ga, mu_O] = Ga_O_Ga2O3_chem_potentials_from_conditions(conditions);
iGa = find(strcmp(cellstr(defects.element_names), 'Ga'));
iO = find(strcmp(cellstr(defects.element_names), 'O'));
conditions.muT_equilibrium(:, iGa) = mu_Ga(:);
conditions.muT_equilibrium(:, iO) = mu_O(:);
end
