function conditions = KROGER_physical_constants(conditions)
% Physical constants used by KROGER, KROGER.D3RP1D and the kinetic codes, set in one
% place.  conditions = KROGER_physical_constants() starts a new conditions
% struct; KROGER_physical_constants(conditions) adds them to an existing one.
%   q    elementary charge (C)
%   h    Planck constant (J s)
%   kB   Boltzmann constant (eV/K)
%   mo   free-electron mass (kg)
%   eps0 vacuum permittivity (F/cm)
% Values are the 2019 SI values: q, h and kB are exact by definition; mo and eps0
% are CODATA 2018 (Tiesinga et al., Rev. Mod. Phys. 93, 025010 (2021),
% doi:10.1103/RevModPhys.93.025010).
if nargin < 1
    conditions = struct();
end
conditions.q = 1.602176634e-19;
conditions.h = 6.62607015e-34;
conditions.kB = 8.617333262e-5;
conditions.mo = 9.1093837015e-31;
conditions.eps0 = 8.8541878128e-14;
end
