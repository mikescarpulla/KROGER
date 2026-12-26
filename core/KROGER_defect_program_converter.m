function status = KROGER_defect_program_converter(program_file, program, formula, python_command)
% Opens the converter window for point-defect programs other than doped
% (Python: pykroger.gui.defect_import_window).  It reads the output of
%   pymatgen_defects   pymatgen-analysis-defects / atomate2 (FormationEnergyDiagram JSON)
%   pydefect           pydefect defect_energy_summary.json (and the files beside it)
%   sc_fermi           SC-Fermi input-fermi.dat or py-sc-fermi .yaml
%   spinney            Spinney write_formation_energies text
%   defap              DefAP <seed>.input with <seed>.defects
%   pydef              PyDEF 1.1 / 2.0 "Export results" text (or a folder of them)
%   pymatgen_legacy    PyCDT / pymatgen before 2022.5 DefectEntry JSON
%   aiida_defects      JSON export of an AiiDA-defects DefectChemistry workchain
% and writes KROGER files that this repository reads directly:
%   <base>_defects.json, <base>_defects.mat   defect database: defects_db_load
%   <material name>.json                      material file: D3RP_material_load
%   <base>_<program>_recipe.json              every choice made in the window
% The window fills in what the program gives and asks for what it does not:
% the element changes and host sites of defects the program records only by
% name, the cell volume and sites per cell, the elemental reference energies
% or the chemical potentials the energies were computed at, diffusion D0 and
% Em (none of these programs computes migration barriers; the Migration (NEB)
% tab reads Em from atomate2, pymatgen and pymatgen-analysis-diffusion NEB
% results, see KROGER_NEB_barriers), the two
% constituents of each complex and its binding energies against them, and
% the remaining host values.  doped files have their own window,
% KROGER_doped_converter.
%
%   KROGER_defect_program_converter                                 opens the window
%   KROGER_defect_program_converter('defect_energy_summary.json')    asks which program
%   KROGER_defect_program_converter('input-fermi.dat', 'sc_fermi', 'CdTe')
%   KROGER_defect_program_converter(file, program, formula, 'C:\Python312\python.exe')
%
% Needs Python with pyKROGER (pip install -e <pyKROGER folder>/pyKROGER); for
% pymatgen-analysis-defects and PyCDT files also pip install
% pymatgen-analysis-defects.  The default Python is the one of MATLAB's pyenv
% when it is set, else "python" on the system path.
if nargin < 1
    program_file = '';
end
if nargin < 2
    program = '';
end
if nargin < 3
    formula = '';
end
if nargin < 4
    python_command = local_python();
end
command = sprintf('"%s" -m pykroger.gui.defect_import', python_command);
hasFile = ~isempty(program_file);
if hasFile
    command = sprintf('%s "%s"', command, program_file);
end
hasProgram = ~isempty(program);
if hasProgram
    command = sprintf('%s --program %s', command, program);
end
hasFormula = ~isempty(formula);
if hasFormula
    command = sprintf('%s --formula %s', command, formula);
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
    warning('KROGER_defect_program_converter: "%s" failed; install pyKROGER in that Python (see help KROGER_defect_program_converter)', command)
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
