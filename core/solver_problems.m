function problems = solver_problems(name, conditions)
% What does not fit the solver name for these conditions: a struct array
% (level 'error' or 'warning', message), empty when the name fits.  Errors:
% an unknown name, a solver not built yet, a 0D name for a wafer problem or
% the reverse, another kind (EQ, SS) than solver_choice.m picks.  Warning: TR
% named for a drive that changes (it runs as TD).  TD named for a constant
% drive is fine: TD covers it.
% pyKROGER: pykroger.solvers.solver_problems (same messages)
problems = struct('level', {}, 'message', {});
[names, notBuilt] = solver_names();
if ~any(strcmp(name, names))
    problems = local_add(problems, 'error', sprintf('solver ''%s'' is not one of %s', name, strjoin(names, ', ')));
    return
end
if any(strcmp(name, notBuilt))
    problems = local_add(problems, 'error', sprintf('solver ''%s'' is not built yet; run ''1D.TR'' or ''1D.TD'' to long times meanwhile', name));
    return
end
choice = solver_choice(conditions);
if strcmp(name, '1D.SS') && any(strcmp(choice.name, {'1D.SS', '1D.TR', '1D.TD'}))
    % the steady state is found for the drive at t = 0; the run after it follows the drive
    plain = conditions;
    if isfield(plain, 'steady_state')
        plain = rmfield(plain, 'steady_state');
    end
    plainChoice = solver_choice(plain);
    if strcmp(plainChoice.name, '1D.TD')
        changes = regexprep(plainChoice.reason, '^a wafer where ', '');
        problems = local_add(problems, 'warning', sprintf('solver ''1D.SS'' finds the steady state of the drive at t = 0, but the drive then changes (%s)', changes));
    end
    return
end
if strcmp(choice.name, '1D.SS') && any(strcmp(name, {'1D.TR', '1D.TD'}))
    problems = local_add(problems, 'error', sprintf('solver ''%s'' does not fit these conditions: steady_state is set, which is ''1D.SS''', name));
    return
end
if ~strcmp(name(1:2), choice.name(1:2))
    problems = local_add(problems, 'error', sprintf('solver ''%s'' does not fit these conditions: they describe %s, which is ''%s''', name, choice.reason, choice.name));
    return
end
kind = name(4:5);
choiceKind = choice.name(4:5);
if strcmp(name, choice.name) || (strcmp(kind, 'TD') && strcmp(choiceKind, 'TR'))
    return
end
if strcmp(kind, 'TR') && strcmp(choiceKind, 'TD')
    problems = local_add(problems, 'warning', sprintf('solver ''%s'' asks for a constant drive, but these conditions describe %s; it runs as ''%s''', name, choice.reason, choice.name));
    return
end
problems = local_add(problems, 'error', sprintf('solver ''%s'' does not fit these conditions: they describe %s, which is ''%s''', name, choice.reason, choice.name));
end


function problems = local_add(problems, level, message)
problems(end+1) = struct('level', level, 'message', message);
end
