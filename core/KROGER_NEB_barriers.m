function hops = KROGER_NEB_barriers(neb_files, python_command)
% Reads the NEB hops of NEB result files into a cell array of structs (one
% per hop), through
% pyKROGER's reader (python -m pykroger.neb_import).  It reads
%   atomate2 / emmet-core JSON   NebResult (ASE and machine-learned-potential
%                                NEB), NebTaskDoc (VASP NEB),
%                                NebIntermediateImagesDoc, NebPathwayResult
%                                (ApproxNEB), as saved by dumpfn, as a jobflow
%                                job document or as a JSONStore list
%   pymatgen NEBAnalysis JSON, or a VASP NEB folder (00, 01, ... with OUTCARs;
%                                needs pymatgen in that Python)
%   pymatgen-analysis-diffusion  MigrationGraph JSON or get_summary_dict, with
%                                barriers added to its hops
% Each hop has (among others) hop_id, tool, document_class, energies_eV,
% forward_barrier_eV and reverse_barrier_eV (what the tool recorded),
% highest_image_forward_eV and highest_image_reverse_eV, moving_element,
% moving_distance_A, supercell_composition, structure_charge (empty when
% the file does not record a nonzero charge) and notes, and barrier_eV, the
% barrier the converter windows use by default: max(forward, reverse), the
% transition state minus the lower endpoint, from the tool's values or else
% the highest image.  No tool records which defect or charge state a hop is
% for; the converter windows (KROGER_doped_converter,
% KROGER_defect_program_converter, KROGER_DASP_converter) match hops to
% defects on their Migration (NEB) tab and fill Em there.
%
%   hops = KROGER_NEB_barriers('neb_task_doc.json')
%   hops = KROGER_NEB_barriers({'hop1.json', 'hop2.json.gz'})
%   hops = KROGER_NEB_barriers(files, 'C:\Python312\python.exe')
%
% Needs Python with pyKROGER (pip install -e <pyKROGER folder>/pyKROGER).
% The default Python is the one of MATLAB's pyenv when it is set, else
% "python" on the system path.
if nargin < 2
    python_command = local_python();
end
isText = ischar(neb_files) || isstring(neb_files);
if isText
    neb_files = cellstr(neb_files);
end
extract_file = [tempname '.json'];
command = sprintf('"%s" -m pykroger.neb_import', python_command);
for k = 1:numel(neb_files)
    command = sprintf('%s "%s"', command, neb_files{k});
end
command = sprintf('%s --extract "%s"', command, extract_file);
[status, output] = system(command);
failed = status ~= 0;
if failed
    error('KROGER_NEB_barriers: "%s" failed:\n%s', command, output)
end
text = fileread(extract_file);
delete(extract_file)
extract = jsondecode(text);
hop_list = extract.hops;
isStructArray = isstruct(hop_list);
if isStructArray
    hop_list = num2cell(hop_list);
end
hops = cell(numel(hop_list), 1);
for k = 1:numel(hop_list)
    hop = hop_list{k};
    hop.barrier_eV = local_barrier(hop);
    hops{k} = hop;
end
end


function barrier = local_barrier(hop)
forward = local_first(hop.forward_barrier_eV, hop.highest_image_forward_eV);
reverse = local_first(hop.reverse_barrier_eV, hop.highest_image_reverse_eV);
barrier = max([forward reverse]);
end


function value = local_first(recorded, highest_image)
value = recorded;
isMissing = isempty(value);
if isMissing
    value = highest_image;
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
