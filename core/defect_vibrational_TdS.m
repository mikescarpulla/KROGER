function TdS = defect_vibrational_TdS(defects, conditions, kBT, T)
% T times the formation vibrational entropy (eV) of every chargestate of a
% defect database at temperature T (K): a num_cs x 1 column.  Formation
% free energies are
%   dG = dH + q*EF - dm*mu - T*dS_vib
% and only the last term comes from here: the chemical-potential term
% dm*mu (atoms added or removed times their mu) is unchanged and separate.
% dS_vib(T) = S_vib(lattice with one defect) - S_vib(perfect lattice), the
% difference in vibrational entropy that one defect makes.
%   chargestates with a table in defects.cs_formation_vibrational_entropy
%     (a num_cs x 1 cell; each entry [] or an n x 2 array [T (K), dS_vib
%     (units of kB)], T ascending):  T*dS_vib = kBT*dS_vib(T), with dS_vib
%     interpolated linearly in T and held at its end values outside the
%     table.  The table gives this difference directly (e.g. from phonon
%     calculations of the defect and perfect supercells, including the
%     softened or stiffened modes around the defect).
%   all other chargestates: the per-atom estimate of
%     core/vibrational_entropy_TdS.m, the same difference counted as 3
%     modes of temperature T0 per added atom (-3 for a vacancy) and nothing
%     else (vib_ent_flag 'Quantum' or '3kB', 'Quantum' scaled by
%     vibent_f_S); it is the same for every chargestate of a defect.
% conditions.vib_ent_flag = 'Off' turns both off (T*dS_vib = 0); vibent_f_S
% scales only the per-atom estimate.  kBT and T refer to the same
% temperature.  Used by KROGER.EQ, defect_fullquench_from_totals and
% kinetic_species.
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
