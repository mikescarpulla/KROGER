function constant = D3RP_free_electron_richardson()
% Richardson constant of free electrons 4*pi*q*m0*kB^2/h^3 in A/cm2/K2 (120.17).
% pyKROGER: pykroger.d3rp.thermionic_contact.FREE_ELECTRON_RICHARDSON_A_CM2K2
electronMassKg = 9.1093837015e-31;
planckJs = 6.62607015e-34;
elementaryChargeC = 1.602176634e-19;
boltzmannJK = 1.380649e-23;
constant = 4*pi*elementaryChargeC*electronMassKg*boltzmannJK^2/planckJs^3*1e-4;
end
