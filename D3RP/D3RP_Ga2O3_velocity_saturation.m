function [vsat, beta] = D3RP_Ga2O3_velocity_saturation(carrier_names)
% carrier_vsat_cm_s and carrier_vsat_beta of beta-Ga2O3 for the carriers
% carrier_names (cell array); NaN for a carrier with no entry.  Not applied
% by default: a problem gives them (D3RP_velocity_saturation_inputs.m).
%   Electrons: Ghosh and Singisetti, J. Appl. Phys. 122, 035702 (2017),
%   doi:10.1063/1.4986174 (ab initio velocity-field curves): peak drift
%   velocity ~2e7 cm/s near 200 kV/cm, Barnes-model saturation velocity
%   1e7 cm/s along x and z (1.5e7 cm/s along y).  v_sat = 1e7 cm/s here.
%   No Caughey-Thomas exponent is published for beta-Ga2O3: beta = 2 is a
%   PLACEHOLDER (the common value for electrons in Si).
%   Holes and self-trapped holes (STH_{k}^{+1}): no published saturation
%   velocity (holes self-trap within ps); v_sat = 1e6 cm/s and beta = 1 are
%   PLACEHOLDERS.
% pyKROGER: pykroger.d3rp.ga2o3.velocity_saturation.
vsat = NaN(1, numel(carrier_names));
beta = NaN(1, numel(carrier_names));
for k = 1:numel(carrier_names)
    name = carrier_names{k};
    if strcmp(name, 'e^{-}')
        vsat(k) = 1e7;
        beta(k) = 2;
    elseif strcmp(name, 'h^{+}') || strncmp(name, 'STH', 3)
        vsat(k) = 1e6;
        beta(k) = 1;
    end
end
end
