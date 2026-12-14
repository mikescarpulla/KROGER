function coefficient = D3RP_image_force_coefficient(conditions)
% sqrt(q*100/(4*pi*eps_r*eps0)): the image-force lowering (eV) is this times
% sqrt(F) with F in V/cm (eps_r = conditions.schottky_ifl_eps_r).
% pyKROGER: pykroger.d3rp.thermionic_contact.image_force_coefficient_eV
elementaryChargeC = 1.602176634e-19;
vacuumPermittivity = 8.8541878128e-12;
relativePermittivity = conditions.schottky_ifl_eps_r(1);
coefficient = sqrt(elementaryChargeC*100/(4*pi*relativePermittivity*vacuumPermittivity));
end
