function TdS = defect_vibrational_TdS(defects, conditions, kBT, T)
% T times the formation vibrational entropy (eV) of every chargestate of a
% defect database at temperature T (K): a num_cs x 1 column.  Formation
% free energies are dG = dH + q*EF - dm*mu - TdS.
%   chargestates with a table in defects.cs_formation_vibrational_entropy
%     (a num_cs x 1 cell; each entry [] or an n x 2 array [T (K), dS_vib
%     (units of kB)], T ascending):  TdS = kBT*dS_vib(T), with dS_vib
%     interpolated linearly in T and held at its end values outside the
%     table.  The table is the whole formation vibrational entropy of that
%     chargestate (defect supercell minus perfect crystal, the atoms added
%     or removed being exchanged with the reservoirs of the chemical
%     potentials, as in the per-atom estimate) and replaces the estimate.
%   all other chargestates: the per-atom estimate of
%     core/vibrational_entropy_TdS.m (vib_ent_flag 'Quantum' or '3kB',
%     3 modes per added atom, 'Quantum' scaled by vibent_f_S).
% conditions.vib_ent_flag = 'Off' turns both off (TdS = 0); vibent_f_S
% scales only the per-atom estimate.  kBT and T refer to the same
% temperature.  Only the entropy enters (KROGER's dG = dH - T*dS form); a
% vibrational energy (zero point, thermal) is not part of the table.
% Used by KROGER.EQ, defect_fullquench_from_totals and kinetic_species.
atoms_added = sum(defects.cs_dm, 2);
TdS = vibrational_entropy_TdS(kBT, T, conditions, atoms_added);
TdS = TdS(:);
isOff = strcmp(conditions.vib_ent_flag, 'Off');
hasTables = isfield(defects, 'cs_formation_vibrational_entropy');
if isOff || ~hasTables
    return
end
tables = defects.cs_formation_vibrational_entropy;
withTable = find(~cellfun(@isempty, tables(:)));
for k = withTable(:)'
    table = tables{k};
    isTwoColumns = size(table, 2) == 2;
    if ~isTwoColumns
        error('defect_vibrational_TdS: the vibrational entropy table of chargestate %d must have two columns [T (K), dS_vib (kB)]', k)
    end
    T_table = table(:, 1);
    S_table = table(:, 2);
    isSinglePoint = numel(T_table) == 1;
    if isSinglePoint
        S = S_table(1);
    else
        T_held = min(max(T, T_table(1)), T_table(end));
        S = interp1(T_table, S_table, T_held, 'linear');
    end
    TdS(k) = kBT*S;
end
end
