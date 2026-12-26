function status = KROGER_doped_converter(doped_file, python_command)
% Opens the doped to KROGER converter window (Python: pykroger.gui.doped_window).
% doped (Kavanagh et al., https://github.com/SMTG-Bham/doped) is a Python
% code, and its DefectThermodynamics JSON files hold pymatgen objects that
% only Python reads, so the converter is the pyKROGER window; it writes
% KROGER files that this repository reads directly:
%   <base>_defects.json, <base>_defects.mat   defect database: defects_db_load
%   <material name>.json                      material file: D3RP_material_load
%   <base>_doped_recipe.json                  every choice made in the window
% The window fills in what doped gives (formation energies relative to the
% elemental references at EF = VBM, charge states, spin and orientational
% degeneracies, site densities, band gap, permittivity, Nc and Nv from the
% bulk DOS) and asks for what it does not: diffusion D0 and Em (doped
% computes no migration barriers; its Migration (NEB) tab reads Em from
% atomate2, pymatgen and pymatgen-analysis-diffusion NEB results, see
% KROGER_NEB_barriers), the two constituents of each complex and
% its binding energies against them (doped identifies no complex
% constituents), and the remaining host values.  rxns_generate then forms
% each complex from its constituents.
%
%   KROGER_doped_converter                         opens the window
%   KROGER_doped_converter('CdTe_thermo.json.gz')  opens it on a doped file
%   KROGER_doped_converter(file, 'C:\Python312\python.exe')  with this Python
%
% Needs Python with pyKROGER and doped:
%   pip install -e <pyKROGER folder>/pyKROGER
%   pip install doped
% The default Python is the one of MATLAB's pyenv when it is set, else
% "python" on the system path.
if nargin < 1
    doped_file = '';
end
if nargin < 2
    python_command = local_python();
end
command = sprintf('"%s" -m pykroger.gui.doped', python_command);
hasFile = ~isempty(doped_file);
if hasFile
    command = sprintf('%s "%s"', command, doped_file);
end
isWindows = ispc;
if isWindows
    command = ['start "" ' command];
else
    command = [command ' &'];
end
status = system(command);
failed = status ~= 0;
if failed
    warning('KROGER_doped_converter: "%s" failed; install pyKROGER and doped in that Python (see help KROGER_doped_converter)', command)
end
end


function python_command = local_python()
python_command = 'python';
hasPyenv = exist('pyenv', 'builtin') == 5 || exist('pyenv', 'file') == 2;
if hasPyenv
    environment = pyenv;
    hasExecutable = strlength(string(environment.Executable)) > 0;
    if hasExecutable
        python_command = char(environment.Executable);
    end
end
end
