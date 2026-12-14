function report = D3RP_problem_check_files(problem, folder, report)
% Checks of a D3RP problem (D3RP_problem_load.m) before its databases are
% loaded: database files it names that do not exist, and per-carrier inputs
% whose length differs from carrier_names (the databases cannot be loaded
% then).  folder holds the relative database files.  Adds to report
% (D3RP_problem_check.m) if given.
% pyKROGER: pykroger.d3rp.problem_check.check_files (same messages).
if nargin < 3 || isempty(report)
    report = D3RP_problem_check_new_report();
end
settings = struct();
sectionNames = {'material', 'boundary_conditions'};
for s = 1:numel(sectionNames)
    hasSection = isfield(problem, sectionNames{s}) && isstruct(problem.(sectionNames{s}));
    if ~hasSection
        continue
    end
    section = problem.(sectionNames{s});
    names = fieldnames(section);
    for k = 1:numel(names)
        settings.(names{k}) = section.(names{k});
    end
end
if isfield(settings, 'carrier_names')
    report = D3RP_problem_check_lengths(settings, [], report);
end
fileFields = {'defects_file', 'rxns_file'};
for f = 1:numel(fileFields)
    field = fileFields{f};
    file = '';
    if isfield(problem, field)
        file = char(problem.(field));
    end
    if isempty(file)
        report.errors{end+1} = sprintf('the problem names no %s: give the database file', field);
        continue
    end
    path = file;
    isAbsolute = ~isempty(regexp(file, '^([A-Za-z]:[\\/]|[\\/])', 'once'));
    if ~isAbsolute
        path = fullfile(folder, file);
    end
    if exist(path, 'file') ~= 2
        report.errors{end+1} = sprintf('%s %s does not exist (looked for %s)', field, file, path);
    end
end
end
