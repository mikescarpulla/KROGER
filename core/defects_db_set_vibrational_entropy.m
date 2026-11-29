function defects = defects_db_set_vibrational_entropy(defects, names, tables)
% Stores tables of formation vibrational entropy vs temperature in a defect
% database (field cs_formation_vibrational_entropy, read by
% core/defect_vibrational_TdS.m): dS_vib(T) = S_vib(lattice with one defect)
% - S_vib(perfect lattice).  A chargestate with a table uses it in place of
% the per-atom estimate of that difference; only the -T*dS_vib term of its
% formation free energy changes (the dm*mu term does not).
%   defects : defect database (struct 'defects' of a KROGER .mat file)
%   names   : a chargestate name ('V_{Ga2}^{-3}') or a defect name (all its
%             chargestates), or a cell of such names
%   tables  : n x 2 array [T (K), dS_vib (units of kB)], T increasing, used
%             for every named chargestate, or a cell with one table per
%             name; [] removes the table (back to the per-atom estimate)
% Returns the database; save it to keep the tables, e.g.
%   S = load('Ga2O3_D3RP_defects_11262026.mat');
%   T = [300 600 1000 1500 2000]';
%   dS = [0.5 1.8 2.6 3.0 3.2]';
%   defects = defects_db_set_vibrational_entropy(S.defects, 'V_{Ga2}^{-3}', [T dS]);
%   save('Ga2O3_D3RP_defects_11262026.mat', 'defects', '-v7');
isOneName = ischar(names);
if isOneName
    names = {names};
end
isOneTable = ~iscell(tables);
if isOneTable
    tables = repmat({tables}, 1, numel(names));
end
badCount = numel(tables) ~= numel(names);
if badCount
    error('defects_db_set_vibrational_entropy: give one table, or one table per name')
end
hasField = isfield(defects, 'cs_formation_vibrational_entropy');
if ~hasField
    defects.cs_formation_vibrational_entropy = cell(defects.num_cs, 1);
end
cs_names = cellstr(defects.cs_names);
defect_names = cellstr(defects.defect_names);
for k = 1:numel(names)
    kcs = find(strcmp(cs_names, names{k}));
    isDefectName = isempty(kcs);
    if isDefectName
        kd = find(strcmp(defect_names, names{k}));
        notFound = isempty(kd);
        if notFound
            error('defects_db_set_vibrational_entropy: %s is neither a chargestate nor a defect of the database', names{k})
        end
        kcs = defects.cs_indices_lo(kd(1)):defects.cs_indices_hi(kd(1));
    end
    table = defects_db_check_vibrational_entropy(tables{k}, names{k});
    for j = kcs(:)'
        defects.cs_formation_vibrational_entropy{j, 1} = table;
    end
end
end
