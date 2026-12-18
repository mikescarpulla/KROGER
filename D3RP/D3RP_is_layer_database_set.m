function isSet = D3RP_is_layer_database_set(value)
% True for a set of layer databases (D3RP_layer_database_set.m).
% Python twin: pyKROGER/src/pykroger/d3rp/layer_databases.py (is_layer_database_set).
isSet = isstruct(value) && isfield(value, 'format') && strcmp(value.format, 'KROGER layer databases 1');
end
