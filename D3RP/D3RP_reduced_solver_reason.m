function reason = D3RP_reduced_solver_reason(model, conditions, mesh, interface)
% Why the reduced drift-diffusion-Poisson (DDP) solve of
% D3RP_transient_frozen_defects.m cannot be used for this run ('' when it
% can): 'not requested' when conditions.frozen_processes freezes nothing or
% sets reduced_solver false.  pyKROGER: d3rp.reduced_solver.reduced_solver_reason.
if nargin < 4
    interface = [];
end
settings = kinetic_frozen_processes(conditions);
reason = '';
if ~settings.any || ~settings.reduced_solver
    reason = 'not requested';
    return
end
isDefect = model.carrier(:) == 0;
if ~any(isDefect)
    reason = 'no defects';
    return
end
moving = isDefect & model.D_depth(:) ~= 0;
if any(moving)
    reason = ['defects still move: ' strjoin(model.names(moving)', ', ')];
    return
end
if model.R > 0
    involved = full(sum(abs(model.rx.Sabs), 2)) ~= 0;
else
    involved = false(model.Ns, 1);
end
reacting = isDefect & involved(:);
if any(reacting)
    reason = ['defects still react: ' strjoin(model.names(reacting)', ', ')];
    return
end
if isfield(model, 'precips_index') && ~isempty(model.precips_index)
    reason = 'precipitates';
    return
end
if isfield(model, 'site_exclusion') && ~isempty(model.site_exclusion)
    if any(~isDefect(model.site_exclusion.species))
        reason = 'site exclusion of electronic carriers';
        return
    end
end
if model.med.n > 0
    reason = 'mediated diffusion';
    return
end
if ~isempty(interface)
    reason = 'interface states';
    return
end
if ~mesh.symmetric && ~isempty(D3RP_trap_tunneling_setup(model, conditions, mesh))
    reason = 'trap-assisted tunneling';
    return
end
if ~isempty(D3RP_field_enhancement_setup(model, conditions))
    reason = 'field-enhanced reactions';
    return
end
if ~isempty(D3RP_band_to_band_tunneling_setup(model, conditions))
    reason = 'band-to-band tunneling';
    return
end
if isfield(model, 'insulator') && ~isempty(model.insulator)
    reason = 'insulator layer';
    return
end
if isfield(model, 'layer_species') && ~isempty(model.layer_species)
    reason = 'layer databases';
    return
end
if isfield(conditions, 'surface_growth_flag') && strcmp(conditions.surface_growth_flag, 'On')
    reason = 'surface growth';
    return
end
if ~isempty(D3RP_defect_generation_setup(model, conditions))
    reason = 'defect generation';
    return
end
end
