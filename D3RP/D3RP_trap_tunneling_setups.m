function setups = D3RP_trap_tunneling_setups(model, conditions, mesh)
% One D3RP_trap_tunneling_setup.m for every barrier of
% conditions.schottky_barriers (D3RP_barrier_list.m, default the left
% electron barrier) that has reactions, a cell row ({} when
% conditions.schottky_trap_tunneling_reactions names none); an error for a
% reaction whose carrier has no barrier.
% pyKROGER: pykroger.d3rp.trap_tunneling.trap_tunneling_setups
setups = {};
names = D3RP_reaction_name_list(conditions, 'schottky_trap_tunneling_reactions');
if isempty(names)
    return
end
barriers = D3RP_barrier_list(model, conditions);
covered = {};
for k = 1:numel(barriers)
    setup = D3RP_trap_tunneling_setup(model, conditions, mesh, barriers{k});
    if ~isempty(setup)
        setups{end + 1} = setup;
        covered = [covered, reshape(setup.names, 1, [])];
    end
end
missing = names(~ismember(names, covered));
if ~isempty(missing)
    error('D3RP:trapTunneling', 'conditions.schottky_trap_tunneling_reactions: no barrier in conditions.schottky_barriers (default left electron) has the carrier of reaction(s) %s', strjoin(reshape(missing, 1, []), ', '));
end
end
