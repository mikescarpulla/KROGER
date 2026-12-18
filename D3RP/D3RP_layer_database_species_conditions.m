function out = D3RP_layer_database_species_conditions(conditions, defects)
% The conditions for the species of one layer database: the defect
% selection of the run (conditions.kinetic_defect_list) cut to the defects
% this database has.
% Python twin: pyKROGER/src/pykroger/d3rp/layer_databases.py (_species_conditions).
out = conditions;
hasSelection = isfield(conditions, 'kinetic_defect_list') && ~isempty(conditions.kinetic_defect_list);
if ~hasSelection
    return
end
selection = conditions.kinetic_defect_list;
isKept = ismember(selection, defects.defect_names);
out.kinetic_defect_list = selection(isKept);
end
