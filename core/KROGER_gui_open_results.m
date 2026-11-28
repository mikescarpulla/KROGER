function KROGER_gui_open_results(results_file)
% Opens a results file saved by a KROGER GUI window in the window that
% analyzes it:
%   variable results  (KROGER_loop_calculation: equilibrium, full quench,
%                      constrained equilibrium, sweeps)  -> KROGER_loop_viewer
%   variable sol      (KROGER.SQ, KROGER.DK)             -> KROGER_gui_DK
%   variable D3RP_sol (D3RP_run_anneal)                   -> KROGER_gui_D3RP
% Without an argument a file is chosen in a dialog.
if nargin < 1
    [file_name, path_name] = uigetfile('*.mat', 'KROGER results');
    if isequal(file_name, 0)
        return
    end
    results_file = fullfile(path_name, file_name);
end
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'D3RP'));
variables = whos('-file', results_file);
variable_names = {variables.name};
if any(strcmp(variable_names, 'results'))
    KROGER_loop_viewer(results_file);
elseif any(strcmp(variable_names, 'D3RP_sol'))
    KROGER_gui_D3RP([], results_file);
elseif any(strcmp(variable_names, 'sol'))
    loaded = load(results_file, 'sol');
    mode = 'SQ';
    if isfield(loaded.sol, 'problem')
        mode = loaded.sol.problem;
    end
    KROGER_gui_DK([], mode, results_file);
else
    errordlg(sprintf('%s holds no KROGER results (results, sol or D3RP_sol).', results_file), 'KROGER');
end
end
