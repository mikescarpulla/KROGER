function isLeftOut = KROGER_kinetic_defects_left_out(kinetic_defects, excluded_defect_names)
% The defects of a kinetic problem (KROGER.SQ, KROGER.DK, KROGER.D3RP1D)
% that the KROGER main window leaves out.  A kinetic database can name its defects
% differently from the 0D database the main window uses (the Ga2O3 D3RP
% database has V_{Ga1} for the V_{GaI} of the Varley database); databases
% built with defects_db_add_defect keep the 0D name in defect_source_names.
% A kinetic defect is left out when its own name or its source name is
% among excluded_defect_names.  Returns a logical column, one per defect.
names = cellstr(kinetic_defects.defect_names);
isLeftOut = ismember(names(:), excluded_defect_names);
if isfield(kinetic_defects, 'defect_source_names')
    source_names = cellstr(kinetic_defects.defect_source_names);
    isLeftOut = isLeftOut | ismember(source_names(:), excluded_defect_names);
end
end
