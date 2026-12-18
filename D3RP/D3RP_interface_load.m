function interface = D3RP_interface_load(path)
% Loads an interface definition file (format "KROGER interface 1", shared
% with pyKROGER: pykroger.d3rp.interface_files.load_interface) into a struct.
% An interface file describes one specific interface: the two materials on
% either side (materials, {front side, back side}) and what belongs to the
% interface itself: fixed dipoles, electronic states, sheet species with
% their reactions, and the transport across it (D3RP_interface_fields.m).
% The same two materials with another orientation or termination are
% another interface, with a file of its own.  A script may change any value
% of the struct in memory and run with it; D3RP_interface_save.m writes a
% changed interface to a new file.  A bare name is looked up in the KROGER
% interfaces folder (D3RP_interface_path.m).
path = D3RP_interface_path(path);
interface = kroger_json_read(path);
isInterface = isfield(interface, 'format') && strncmp(interface.format, 'KROGER interface', 16);
if ~isInterface
    error('%s is not an interface file (format "KROGER interface 1")', path)
end
interface = D3RP_interface_check_fields(interface, path);
end
