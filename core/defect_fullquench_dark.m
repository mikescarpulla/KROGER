%% compute concentrations of chargestates at the lowest T assuming conc of defects are all frozen at higher T's
% improvements 10/11/2025 by MS: 
% simplified repeated blocks of code in chargestate number calculations
% updated definition of the quantum vibent per mode to (n+1)ln(n+1)-n ln(n)
% added dG for defects and chargestates as output variables for both equilibrium and fullquench
% standardized variable names to dummy_X (and got rid of misspelled dumy_X)

function[FQ_dark_sol] = defect_fullquench_dark(dummy_equilib_sol, dummy_conditions, dummy_defects)

%%%%%  initialize the solution structure.  copy from the equilibrium solution
FQ_dark_sol.T_equilibrium = dummy_equilib_sol.T_equilibrium;
FQ_dark_sol.Nd = dummy_equilib_sol.Nd;
FQ_dark_sol.Na = dummy_equilib_sol.Na;
FQ_dark_sol.defect_names = dummy_equilib_sol.defect_names;
FQ_dark_sol.cs_names = dummy_equilib_sol.cs_names;
FQ_dark_sol.defects = dummy_equilib_sol.defects;  % for fullquenching the total number of defects is constant but charge states and n, p can change
FQ_dark_sol.dG_defects = dummy_equilib_sol.dG_defects;  % since defect numbers are fixed, so must be the dG for each defect.

%% the full quench of the defect totals of every equilibrium temperature
% (core/defect_fullquench_from_totals.m)
quench = defect_fullquench_from_totals(dummy_equilib_sol.defects, dummy_conditions, dummy_defects);
FQ_dark_sol.n = reshape(quench.n, size(dummy_equilib_sol.n));
FQ_dark_sol.p = reshape(quench.p, size(dummy_equilib_sol.p));
FQ_dark_sol.sth1 = reshape(quench.sth1, size(dummy_equilib_sol.sth1));
FQ_dark_sol.sth2 = reshape(quench.sth2, size(dummy_equilib_sol.sth2));
FQ_dark_sol.carrier_names = quench.carrier_names;
FQ_dark_sol.carrier_conc = quench.carrier_conc;
FQ_dark_sol.EFn = reshape(quench.EF, size(dummy_equilib_sol.EFn));
FQ_dark_sol.EFp = reshape(quench.EF, size(dummy_equilib_sol.EFp));
FQ_dark_sol.cs = quench.cs;
FQ_dark_sol.charge_bal_err = reshape(quench.charge_bal_err, size(dummy_equilib_sol.charge_bal_err));
FQ_dark_sol.EF_iterations = quench.EF_iterations;

FQ_dark_sol.dG_cs = -(dummy_conditions.kBT_equilibrium' * ones(1,dummy_defects.num_cs)) .* log( FQ_dark_sol.cs ./ (ones(dummy_conditions.num_T_equilibrium,1)*dummy_defects.cs_tot_prefactor'));

%%%%%%%%%%%%%% end of main calc  %%%%%%%%%%%%%%%%%%

end   %%%%%end main function
