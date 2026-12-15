function si = D3RP_si_constants()
% SI constants of the barrier and tunneling physics (CODATA 2018, exact where
% defined), kept in this one place: D3RP_barrier_*.m, D3RP_schottky_*.m,
% D3RP_trap_tunneling_terms.m, D3RP_hurkx_gamma.m and the thermionic contact.
% (KROGER_physical_constants.m puts the CODATA 2010 values of the
% thermodynamic and kinetic codes into conditions.)
%   elementary_charge_C, reduced_planck_J_s, planck_J_s, electron_mass_kg,
%   vacuum_permittivity_F_m, boltzmann_J_K, boltzmann_eV_K
% pyKROGER: pykroger.constants (ELEMENTARY_CHARGE_C, ...)
si = struct();
si.elementary_charge_C = 1.602176634e-19;
si.reduced_planck_J_s = 1.054571817e-34;
si.planck_J_s = 6.62607015e-34;
si.electron_mass_kg = 9.1093837015e-31;
si.vacuum_permittivity_F_m = 8.8541878128e-12;
si.boltzmann_J_K = 1.380649e-23;
si.boltzmann_eV_K = 8.617333262e-5;
end
