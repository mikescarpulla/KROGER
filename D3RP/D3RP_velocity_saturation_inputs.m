function saturation = D3RP_velocity_saturation_inputs(conditions, model)
% The carriers with a saturation velocity (field-dependent mobility,
% D3RP_assemble.m): a struct with species (their model indices), vsat
% (cm/s), beta and mobility (the low-field mobility D/kBT, cm^2/Vs); [] when
% no carrier has a saturation velocity.
% Caughey-Thomas form, for band and localized (hopping) carriers alike:
%   mu(E) = mu0 / (1 + (mu0*E/v_sat)^beta)^(1/beta)
% with E = |psi_j+1 - psi_j|/h the field at face j+1/2.  The diffusivity of
% the carrier at that face is scaled by the same factor mu(E)/mu0, so the
% Scharfetter-Gummel flux keeps the Einstein relation at every face and
% tends to c*v_sat at high field.
% Inputs (per carrier, material section of a problem):
%   carrier_vsat_cm_s   saturation velocity (cm/s); NaN or Inf = none
%   carrier_vsat_beta   Caughey-Thomas exponent (>= 1) of the carriers that
%                       have a saturation velocity
% Without carrier_vsat_cm_s nothing changes (constant mobility).
% pyKROGER: pykroger.d3rp.velocity_saturation.velocity_saturation_inputs.
saturation = [];
if ~isfield(conditions, 'carrier_vsat_cm_s') || isempty(conditions.carrier_vsat_cm_s)
    return
end
icar = model.icar(:);
vsat = conditions.carrier_vsat_cm_s(:);
if numel(vsat) ~= numel(icar)
    error('velocity_saturation_inputs: carrier_vsat_cm_s needs one entry per carrier (NaN = none)')
end
saturates = isfinite(vsat) & vsat > 0;
if ~any(saturates)
    return
end
beta = NaN;
if isfield(conditions, 'carrier_vsat_beta') && ~isempty(conditions.carrier_vsat_beta)
    beta = conditions.carrier_vsat_beta(:);
end
if numel(beta) ~= numel(icar)
    error('velocity_saturation_inputs: carrier_vsat_beta needs one entry per carrier')
end
if any(~(beta(saturates) >= 1))
    error('velocity_saturation_inputs: carrier_vsat_beta must be >= 1 for every carrier with a saturation velocity')
end
kT = conditions.kB*conditions.T_anneal;
saturation.species = icar(saturates);
saturation.vsat = vsat(saturates);
saturation.beta = beta(saturates);
saturation.mobility = model.D_depth(saturation.species)/kT;
saturation.mobility = saturation.mobility(:);
end
