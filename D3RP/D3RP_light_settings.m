function light = D3RP_light_settings(conditions)
% Optical generation of electron-hole pairs for KROGER.D3RP1D and
% KROGER.D3RP1D_TD: Beer-Lambert absorption of a photon flux entering
% through one face (after the generation models of Driftfusion and the light
% soaking studies of the ASU solvers).  The photons absorbed in each control
% volume are integrated exactly (D3RP_light_cell_generation.m), so the total
% generation is Phi*(1 - R)*(1 - exp(-alpha*L)) on any mesh; the pairs are
% added to the band electron and the band hole (model.ie, model.ih).
% Inputs (conditions):
%   light_photon_flux_cm2_s  absorbed-band photon flux on the face (cm^-2 s^-1)
%   light_absorption_cm      absorption coefficient alpha (cm^-1)
%   light_side               'left' (x = 0, default) or 'right'
%   light_reflectance        front reflectance R (default 0)
%   light_times_s, light_factors  piecewise-linear relative intensity
%                            (D3RP_table_value.m; default 1)
%   generation_function      instead of the above, a function handle or name
%                            f(x_cm, t, conditions) -> G (cm^-3 s^-1 at the nodes)
%   light_dfactor_max        largest change of the relative intensity per time
%                            step (default 0.05)
% Returns the step-control settings: dfactor_max, breakpoints, jump_times.
light.dfactor_max = 0.05;
if isfield(conditions, 'light_dfactor_max')
    light.dfactor_max = conditions.light_dfactor_max;
end
light.breakpoints = zeros(1, 0);
light.jump_times = zeros(1, 0);
hasTable = isfield(conditions, 'light_times_s') && ~isfield(conditions, 'generation_function');
if hasTable
    times = reshape(conditions.light_times_s, 1, []);
    if numel(times) ~= numel(conditions.light_factors) || isempty(times)
        error('light: light_times_s and light_factors need the same (nonzero) length')
    end
    light.breakpoints = unique(times);
    repeated = [false, diff(times) == 0];
    light.jump_times = times(repeated);
end
end
