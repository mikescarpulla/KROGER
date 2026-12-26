function status = KROGER_DASP_converter(dasp_path, python_command)
% Opens the DASP to KROGER converter window (Python: pykroger.gui.dasp_window).
% DASP (Defect and Dopant ab-initio Simulation Package, Shiyou Chen's group)
% writes plain text; the converter is the pyKROGER window, the same as the
% doped converter's (KROGER_doped_converter), and it writes KROGER files that
% this repository reads directly:
%   <base>_defects.json, <base>_defects.mat   defect database: defects_db_load
%   <material name>.json                      material file: D3RP_material_load
%   <base>_dasp_recipe.json                   every choice made in the window
% The window reads ddc/DefectParams.txt (site densities, degeneracy factors,
% transition levels, neutral formation energies at the chemical potential
% points p1 and p2), dasp.in (epsilon, ddc_path), the TSC chemical
% potentials and the POSCAR, and fills in formation energies at mu = 0,
% charge states, degeneracies, site densities, band gap, permittivity, Nc
% and Nv.  It asks for what DASP does not give: the composition of any
% defect whose name it cannot read (DASP stores none), chemical potentials
% the TSC files leave out (a dopant), diffusion D0 and Em (DASP computes no
% migration barriers; the Migration (NEB) tab reads Em from atomate2, pymatgen
% and pymatgen-analysis-diffusion NEB results, see KROGER_NEB_barriers), the
% two constituents of each complex and its binding
% energies against them (DASP identifies no complex constituents), and the
% remaining host values.  rxns_generate then forms each complex from its
% constituents.
%
%   KROGER_DASP_converter                       opens the window
%   KROGER_DASP_converter('C:\runs\CdTe')      opens it on a DASP run folder
%   KROGER_DASP_converter('C:\runs\CdTe\ddc\DefectParams.txt')
%   KROGER_DASP_converter(folder, 'C:\Python312\python.exe')  with this Python
%
% Needs Python with pyKROGER:
%   pip install -e <pyKROGER folder>/pyKROGER
% The default Python is the one of MATLAB's pyenv when it is set, else
% "python" on the system path.
if nargin < 1
    dasp_path = '';
end
if nargin < 2
    python_command = local_python();
end
command = sprintf('"%s" -m pykroger.gui.dasp', python_command);
hasPath = ~isempty(dasp_path);
if hasPath
    command = sprintf('%s "%s"', command, dasp_path);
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
    warning('KROGER_DASP_converter: "%s" failed; install pyKROGER in that Python (see help KROGER_DASP_converter)', command)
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
