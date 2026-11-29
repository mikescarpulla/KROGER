function mu = D3RP_Ga2O3_ambient_mu(T, pO2, conditions, defects)
% Element chemical potentials (eV) of an O2 ambient over beta-Ga2O3, in the
% form KROGER.D3RP1D expects from conditions.ambient_mu_function:
%   mu = 1 x num_elements; mu_O and mu_Ga from D3RP_Ga2O3_chem_potentials
%   at temperature T and O2 partial pressure pO2 (conditions.P_units),
%   NaN for every other element (not set by the ambient, so dopants such as
%   Sn cannot leave or enter through the surface).
mu = NaN(1, defects.num_elements);
[mu_Ga, mu_O] = D3RP_Ga2O3_chem_potentials(T, pO2, conditions);
iGa = find(strcmp(defects.element_names, 'Ga'));
iO = find(strcmp(defects.element_names, 'O'));
mu(iGa) = mu_Ga;
mu(iO) = mu_O;
end
