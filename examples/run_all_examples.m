function run_all_examples(which)
% Runs the examples (from the examples folder, which they expect as the
% current folder) and prints one summary line per example with its
% PASS/FAIL count.  which = list of numbers (default: all except the long
% ones, 11 and 12; E17 only with the dbt optics package on the path), e.g.
% run_all_examples(1:21).
if nargin < 1
    which = [1:10 13:21];
    if exist('dbt_rates', 'file') ~= 2
        % E17 needs the dbt optics package
        which = setdiff(which, 17);
    end
end
here = fileparts(mfilename('fullpath'));
start_folder = pwd;
cd(here)
files = dir(fullfile(here, 'E*.m'));
names = {files.name};
summary = {};
for k = 1:numel(names)
    num = str2double(names{k}(2:3));
    run_it = any(which == num);
    if run_it
        name = names{k}(1:end-2);
        fprintf('\n================ %s\n', name);
        t0 = tic;
        try
            txt = evalc(['evalin(''base'', ''' name ''')']);
        catch err
            txt = ['[FAIL] error: ' err.message];
        end
        fprintf('%s', txt);
        npass = numel(strfind(txt, '[PASS]'));
        nfail = numel(strfind(txt, '[FAIL]'));
        summary{end+1} = sprintf('%-52s %3d pass %3d fail  %7.1f s', name, npass, nfail, toc(t0));
    end
end
cd(start_folder)
fprintf('\n================ summary\n');
for k = 1:numel(summary)
    fprintf('%s\n', summary{k});
end
end
