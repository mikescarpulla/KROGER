function summary = kinetic_frozen_process_summary(settings)
% One line naming what is frozen ('' when nothing is), from the settings of
% kinetic_frozen_processes.m.  pyKROGER:
% kinetics.frozen_processes.frozen_process_summary.
parts = {};
if settings.defect_transport
    parts{end+1} = 'defect transport (drift-diffusion-reaction-Poisson, DDRP)';
end
if settings.charge_exchange
    parts{end+1} = 'capture and emission at defects (fixed defect charge)';
end
if settings.defect_reactions
    parts{end+1} = 'defect reactions (complexes, Frenkel pairs, relaxation)';
end
if ~isempty(settings.reactions)
    parts{end+1} = ['reactions ' strjoin(settings.reactions, ', ')];
end
if ~isempty(settings.species)
    parts{end+1} = ['transport of ' strjoin(settings.species, ', ')];
end
summary = strjoin(parts, '; ');
end
