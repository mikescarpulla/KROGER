function sol = SQ(conditions, defects, rxns, precips)
% KROGER.SQ - sequential quenching: a crystal in equilibrium with its
% ambient at the start temperature cools through a temperature history.
% Diffusion to the sinks (surfaces, dislocations) keeps each defect in
% equilibrium with the ambient while D*k2*t >> 1 and freezes it as that
% falls below 1; reactions, chargestate changes and precipitation go on
% throughout.  SQ sets up the problem and runs it with KROGER.DK.
% Inputs (conditions):
%   SQ_time, SQ_T          temperature history, piecewise linear (s, K)
%   SQ_ambient             ambient value of conditions.ambient_mu_function
%                          (e.g. pO2 in atm for Ga2O3, [mu_Cd mu_Te] in eV
%                          for CdTe), constant during the cooling; or
%   SQ_mu_T, SQ_mu         the ambient element chemical potentials vs T
%                          directly (as DK_mu_T, DK_mu)
%   SQ_slab_thickness      L (cm) of a slab with both faces as sinks
%                          (Inf: no surface sink)
%   SQ_k2_extra            other sink strength (cm^-2), default 0
%   SQ_t_out               output times (s), default 300 points
%   SQ_init_precips        optional initial precipitate cells (e.g. seeds)
%   fixed_element_names, fixed_element_concs   elements that cannot leave
% Any other DK_ setting (numerics, DK_equilibrium_flag, ...) is passed on.
% precips: precipitate definitions (precips_new), or [] for none.
% Output: the sol of KROGER.DK, with sol.problem = 'SQ'.
if nargin < 4
    precips = [];
end
run_conditions = conditions;
run_conditions.DK_time = conditions.SQ_time;
temperature_fields = {'DK_T', 'T_anneal', 'T_anneal_times_s'};
for field_index = 1:numel(temperature_fields)
    if isfield(run_conditions, temperature_fields{field_index})
        run_conditions = rmfield(run_conditions, temperature_fields{field_index});
    end
end
run_conditions.T_anneal = conditions.SQ_T;
if numel(conditions.SQ_T) > 1
    run_conditions.T_anneal_times_s = conditions.SQ_time;
end
if isfield(conditions, 'SQ_mu')
    run_conditions.DK_mu_T = conditions.SQ_mu_T;
    run_conditions.DK_mu = conditions.SQ_mu;
else
    % the ambient on a T grid over the cooling range
    run_conditions.DK_mu_T = linspace(min(conditions.SQ_T), max(conditions.SQ_T), 46)';
    run_conditions.DK_mu = ambient_mu_table(run_conditions.DK_mu_T, conditions.SQ_ambient, conditions, defects);
end
run_conditions.DK_init = 'equilibrium';
copied = {'slab_thickness', 'k2_extra', 't_out', 'init_precips'};
for field_index = 1:numel(copied)
    name = copied{field_index};
    if isfield(conditions, ['SQ_' name])
        run_conditions.(['DK_' name]) = conditions.(['SQ_' name]);
    end
end
hasSources = isfield(conditions, 'DK_generation') && ~isempty(conditions.DK_generation);
hasSources = hasSources || (isfield(conditions, 'defect_generation') && ~isempty(conditions.defect_generation));
if hasSources
    error('KROGER.SQ: a cooling with generation sources is a KROGER.DK problem')
end
sol = KROGER.DK(run_conditions, defects, rxns, precips);
sol.problem = 'SQ';
end
