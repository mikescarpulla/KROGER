function bands = kinetic_band_params(T, conditions)
% Temperature dependent band parameters, using the same conventions as
% KROGER_Set_Ga2O3_Material_Conditions.m:
%   Eg(T) = Eg0 - a*T^2/(T+b)  (Varshni)
%   Ec(T) = Eg0 - EcT_fraction*dEg(T),  Ev(T) = (1 - EcT_fraction)*dEg(T)
% i.e. all energies are on KROGER's absolute scale (0 = VBM at 0 K), so
% the database formation energies (dHo + q*EF form) are used unchanged.
% Carrier-specific quantities (DOS of each band, thermal velocities,
% mobilities) are built per carrier in kinetic_species.
kT = conditions.kB*T;
useTdep = strcmp(conditions.T_dep_bands_flag, 'On');
if useTdep
    dEg = (conditions.varshini_a*T.^2)./(T + conditions.varshini_b);
    bands.Eg = conditions.Eg0 - dEg;
    bands.Ec = conditions.Eg0 - conditions.EcT_fraction*dEg;
    bands.Ev = (1 - conditions.EcT_fraction)*dEg;
    bands.Nc = conditions.NcRef*(T/conditions.TRef).^1.5;
    bands.Nv = conditions.NvRef*(T/conditions.TRef).^1.5;
else
    bands.Eg = conditions.EgRef;
    bands.Ec = conditions.EvRef + conditions.EgRef;
    bands.Ev = conditions.EvRef;
    bands.Nc = conditions.NcRef;
    bands.Nv = conditions.NvRef;
end
bands.ni = sqrt(bands.Nc*bands.Nv)*exp(-bands.Eg/(2*kT));

end
