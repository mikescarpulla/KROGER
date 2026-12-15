function report = D3RP_problem_check_named_barriers(conditions, feature, needsRichardson, report, carriers)
% conditions.schottky_barriers (D3RP_barrier_make.m) for one feature: the
% names, a contact pinned to a band edge at each barrier's side (EFs_ref Ec
% or Ev), and the constants of each barrier's carrier (only the barriers of
% the given carriers, a cell of 'electron' / 'hole', when carriers is given).
% pyKROGER: pykroger.d3rp.problem_check._check_named_barriers (same messages).
problems = D3RP_barrier_problems(conditions);
for k = 1:numel(problems)
    if ~any(strcmp(report.errors, problems{k}))
        report.errors{end+1} = problems{k};
    end
end
if ~isempty(problems)
    return
end
names = D3RP_barrier_names(conditions);
for k = 1:numel(names)
    [side, carrier] = D3RP_barrier_parse_name(names{k});
    if nargin > 4 && ~any(strcmp(carriers, carrier))
        continue
    end
    if ~any(strcmp(D3RP_problem_check_reference(conditions, side), {'Ec', 'Ev'}))
        report.errors{end+1} = sprintf('%s with the %s barrier needs a Schottky contact at the %s (EFs_ref Ec or Ev there)', feature, names{k}, side);
    end
    [massField, richardsonField] = D3RP_barrier_constant_fields(carrier);
    needed = {massField, 'schottky_ifl_eps_r'};
    meanings = {sprintf('the %s tunneling effective mass / m0', carrier), 'the relative permittivity of the image-force lowering'};
    if needsRichardson
        needed{end+1} = richardsonField;
        meanings{end+1} = sprintf('the Richardson constant of the %ss, A/cm2/K2', carrier);
    end
    for n = 1:numel(needed)
        if ~local_positive_number(conditions, needed{n})
            message = sprintf('%s with the %s barrier needs conditions.%s (%s), one positive number', feature, names{k}, needed{n}, meanings{n});
            if ~any(strcmp(report.errors, message))
                report.errors{end+1} = message;
            end
        end
    end
end
end


function isPositive = local_positive_number(conditions, field)
isPositive = false;
if ~isfield(conditions, field)
    return
end
value = conditions.(field);
isPositive = isnumeric(value) && numel(value) == 1 && isfinite(value) && value > 0;
end
