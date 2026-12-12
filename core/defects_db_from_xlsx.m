function source = defects_db_from_xlsx(file)
% Reads a defect database spreadsheet in the layout of
% workflow_helpers/KROGER Defect Database Template.xlsx (sheets
% 'Chargestates' and 'Defects', header rows and note rows allowed) into a
% KROGER source struct; defects_db_load.m normalizes it.  The columns are
% found by their headers (defects_db_from_sheets.m).  Needs readcell
% (MATLAB R2019a or later).
if exist('readcell', 'file') ~= 2 && exist('readcell', 'builtin') ~= 5
    error('defects_db_from_xlsx: reading %s needs readcell (MATLAB R2019a or later)', file)
end
chargestate_cells = readcell(file, 'Sheet', 'Chargestates');
defect_cells = readcell(file, 'Sheet', 'Defects');
source = defects_db_from_sheets(chargestate_cells, defect_cells);
end
