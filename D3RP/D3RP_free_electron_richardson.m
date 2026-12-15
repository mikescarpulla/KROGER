function constant = D3RP_free_electron_richardson()
% Richardson constant of free electrons 4*pi*q*m0*kB^2/h^3 in A/cm2/K2 (120.17).
% pyKROGER: pykroger.d3rp.thermionic_contact.FREE_ELECTRON_RICHARDSON_A_CM2K2
si = D3RP_si_constants();
electronMassKg = si.electron_mass_kg;
planckJs = si.planck_J_s;
elementaryChargeC = si.elementary_charge_C;
boltzmannJK = si.boltzmann_J_K;
constant = 4*pi*elementaryChargeC*electronMassKg*boltzmannJK^2/planckJs^3*1e-4;
end
