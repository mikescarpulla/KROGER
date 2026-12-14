function reference = D3RP_problem_check_reference(conditions, side)
% The Fermi-level reference ('Ec', 'Ev', 'bulk') of the left or right face
% (conditions.EFs_ref, one text or a {left, right} pair); '' if not given.
reference = '';
if ~isfield(conditions, 'EFs_ref')
    return
end
source = conditions.EFs_ref;
if ischar(source)
    reference = source;
    return
end
if ~iscell(source) || numel(source) ~= 2
    return
end
reference = source{1};
if strcmp(side, 'right')
    reference = source{2};
end
end
