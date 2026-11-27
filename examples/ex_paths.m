function root = ex_paths()
% Adds the KROGER folders used by the examples to the MATLAB path and
% returns the repository root (the folder that holds core, examples, ...).
here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(fullfile(root, 'core'))
addpath(fullfile(root, 'D3RP'))
addpath(fullfile(root, 'Ga2O3'))
end
