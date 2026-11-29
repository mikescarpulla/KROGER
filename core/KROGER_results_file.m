function file_name = KROGER_results_file(action, file_name)
% Results files of the KROGER calculations and windows.
%   file_name = KROGER_results_file('default', base_name)
%       base_name (e.g. 'KROGER_results.mat') in the current folder when it
%       can be written to and is not inside the KROGER code folders (results
%       do not belong in the repository); otherwise in the MATLAB user
%       folder (userpath) or, failing that, in tempdir.  A new MATLAB
%       session on Windows can start in MATLAB's own bin folder, where
%       nothing can be written.
%   KROGER_results_file('check', file_name)
%       errors, before a calculation is started, when the results file
%       cannot be written (its folder does not exist or is not writable),
%       so that a long calculation is not lost when it is saved at the end.
if strcmp(action, 'default')
    candidates = {pwd, local_user_folder(), tempdir};
    if local_is_inside(pwd, fileparts(fileparts(mfilename('fullpath'))))
        candidates = candidates(2:end);
    end
    for candidate_index = 1:numel(candidates)
        folder = candidates{candidate_index};
        if ~isempty(folder) && local_is_writable(folder)
            file_name = fullfile(folder, file_name);
            return
        end
    end
    file_name = fullfile(tempdir, file_name);
elseif strcmp(action, 'check')
    if isempty(file_name)
        error('Give a results file.')
    end
    folder = fileparts(file_name);
    if isempty(folder)
        folder = pwd;
    end
    if exist(folder, 'dir') ~= 7
        error('Cannot save the results to %s: the folder %s does not exist. Choose another results file.', file_name, folder)
    end
    if ~local_is_writable(folder)
        error('Cannot save the results to %s: the folder %s cannot be written to (MATLAB''s own folders are read-only). Choose another results file.', file_name, folder)
    end
    if exist(file_name, 'file') == 2
        file_id = fopen(file_name, 'a');
        if file_id < 0
            error('Cannot save the results to %s: the file exists and cannot be overwritten (is it read-only or open in another program?).', file_name)
        end
        fclose(file_id);
    end
else
    error('KROGER_results_file: unknown action %s', action)
end
end


function folder = local_user_folder()
folder = userpath;
% older MATLAB versions end userpath with a path separator
folder = strtok(folder, pathsep);
end


function isInside = local_is_inside(folder, root)
% folder is root or one of its subfolders (letter case ignored, as on Windows)
folder = [folder filesep];
root = [root filesep];
isInside = strncmpi(folder, root, numel(root));
end


function isWritable = local_is_writable(folder)
% tries to create (and then deletes) a small file in the folder
test_file = fullfile(folder, sprintf('KROGER_write_test_%d.tmp', floor(1e9*rand)));
file_id = fopen(test_file, 'w');
isWritable = file_id >= 0;
if isWritable
    fclose(file_id);
    delete(test_file);
end
end
