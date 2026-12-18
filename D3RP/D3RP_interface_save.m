function D3RP_interface_save(path, interface, overwrite)
% Saves an interface (D3RP_interface_load.m, or one made in memory) as an
% interface definition file (format "KROGER interface 1",
% kroger_json_write.m).  An existing file is not overwritten unless
% overwrite is true (default false): save a changed interface under a new
% name.
% pyKROGER: pykroger.d3rp.interface_files.save_interface.
if nargin < 3 || isempty(overwrite)
    overwrite = false;
end
if exist(path, 'file') == 2 && ~overwrite
    error('D3RP_interface_save: %s already exists; save under a new name, or pass overwrite true to replace it', path)
end
interface = D3RP_interface_check_fields(interface, 'D3RP_interface_save');
fields = D3RP_interface_fields();
out.format = fields.format;
ordered = fields.interface(2:end);
for k = 1:numel(ordered)
    field = ordered{k};
    if isfield(interface, field) && ~isempty(interface.(field))
        out.(field) = interface.(field);
    end
end
kroger_json_write(path, out);
end
