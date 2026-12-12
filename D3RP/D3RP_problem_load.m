function [problem, folder] = D3RP_problem_load(file)
% Loads a D3RP problem definition file (D3RP_problem_save.m; JSON, also
% written by pyKROGER or by hand).  Returns the problem struct and the
% folder of the file (database files are relative to it).
problem = kroger_json_read(file);
isProblem = isfield(problem, 'format') && strncmp(problem.format, 'KROGER D3RP problem', 19);
if ~isProblem
    error('D3RP_problem_load: %s is not a D3RP problem definition (format "KROGER D3RP problem 1")', file)
end
folder = fileparts(file);
if isempty(folder)
    folder = pwd;
end
end
