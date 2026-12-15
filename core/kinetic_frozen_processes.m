function settings = kinetic_frozen_processes(conditions)
% The frozen processes of conditions.frozen_processes: the slow processes
% held fixed during a run, so that the solver can skip them (pyKROGER:
% kinetics.frozen_processes.frozen_process_settings).  Off by default.
% conditions.frozen_processes holds any of
%   defect_transport  true: no defect moves (D = 0 for every species that is
%                     not an electronic carrier); carriers still drift and
%                     diffuse.  The 1D problem becomes drift-diffusion-
%                     reaction-Poisson (DDRP).
%   charge_exchange   true: capture and emission at defects stop, so each
%                     defect keeps the chargestate mix it starts with and
%                     acts as fixed charge; band-to-band generation and
%                     recombination go on.
%   defect_reactions  true: reactions that change a defect's identity stop
%                     (complexes forming or breaking up, Frenkel pairs,
%                     relaxation); chargestates still follow capture and
%                     emission.
%   reactions         names (rxns.rxn_names) of single reactions to freeze
%   species           names of single species held in place (no transport),
%                     added to conditions.frozen_species_names
%   reduced_solver    (default true) when no defect can move or react
%                     (every defect frozen in place and in every reaction),
%                     solve the electronic carriers and the potential only,
%                     with the defects as fixed charge (drift-diffusion-
%                     Poisson, DDP; D3RP_transient_frozen_defects.m); false
%                     keeps every species in the solve (to compare)
% Reaction kinds: kinetic_reaction_kind.m.  Returns a struct with the three
% switches (logical), reactions and species (cell arrays of names) and
% reaction_kinds (the frozen reaction kinds), reduced_solver (logical,
% default true) and any (true when anything is frozen).
problems = kinetic_frozen_process_problems(conditions);
if ~isempty(problems)
    error('%s', problems{1})
end
given = struct();
if isfield(conditions, 'frozen_processes') && ~isempty(conditions.frozen_processes)
    given = conditions.frozen_processes;
end
switches = {'defect_transport', 'charge_exchange', 'defect_reactions'};
settings = struct();
for k = 1:numel(switches)
    settings.(switches{k}) = isfield(given, switches{k}) && logical(given.(switches{k}));
end
lists = {'reactions', 'species'};
for k = 1:numel(lists)
    names = {};
    if isfield(given, lists{k})
        names = cellstr(given.(lists{k}));
    end
    settings.(lists{k}) = names(:)';
end
settings.reaction_kinds = {};
if settings.charge_exchange
    settings.reaction_kinds{end+1} = 'charge_exchange';
end
if settings.defect_reactions
    settings.reaction_kinds{end+1} = 'defect_reaction';
end
settings.reduced_solver = ~isfield(given, 'reduced_solver') || logical(given.reduced_solver);
settings.any = settings.defect_transport || settings.charge_exchange || settings.defect_reactions || ~isempty(settings.reactions) || ~isempty(settings.species);
end
