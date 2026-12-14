function limits = D3RP_problem_check_limits()
% The limits of the problem checker's warnings, in one place
% (pyKROGER: the constants at the top of pykroger.d3rp.problem_check).
%   contact_cell_max_nm               first cell at a Schottky contact whose
%                                     leakage is computed (nm)
%   contact_cell_max_debye_fraction   ... and at most this fraction of the
%                                     Debye length there
%   site_density_fraction             densities within 10 % of a site density
%   saturation_drift_warning_cm_s     low-field drift mu0*E above which a
%                                     carrier needs a saturation velocity
limits.contact_cell_max_nm = 0.2;
limits.contact_cell_max_debye_fraction = 0.1;
limits.site_density_fraction = 0.9;
limits.saturation_drift_warning_cm_s = 1e6;
end
