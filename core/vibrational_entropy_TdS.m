function TdS = vibrational_entropy_TdS(kBT, T, conditions, atoms_added)
% T times the vibrational entropy change dS_vib (eV) of defects that add
% atoms_added atoms to the crystal (the sum of each chargestate's dm row:
% +1 for an interstitial, -1 for a vacancy).  Formation free energies are
% dG = dH - TdS.  Each added atom brings 3 vibrational modes:
%   conditions.vib_ent_flag = 'Quantum': TdS = f_S*3*kBT*s(T)*atoms_added,
%       s(T) = (1+n)ln(1+n) - n ln(n), n = 1/(exp(T0/T) - 1), the entropy
%       (in kB) of one harmonic mode of temperature T0 = conditions.vibent_T0,
%       f_S = conditions.vibent_f_S (0 = none, 1 = full; default 1)
%   '3kB'   : TdS = 3*kBT*atoms_added (classical, s = 1 per mode)
%   'Off'   : TdS = 0
% kBT and T must refer to the same temperature (T in K for the mode
% occupation).  This is the per-atom estimate; core/defect_vibrational_TdS.m
% uses it for every chargestate without its own table of formation
% vibrational entropy vs T (the function KROGER.EQ,
% defect_fullquench_from_totals and kinetic_species call).
isQuantum = strcmp(conditions.vib_ent_flag, 'Quantum');
isClassical = strcmp(conditions.vib_ent_flag, '3kB');
isOff = strcmp(conditions.vib_ent_flag, 'Off');
if isQuantum
    f_S = 1;
    hasFraction = isfield(conditions, 'vibent_f_S');
    if hasFraction
        f_S = conditions.vibent_f_S;
    end
    n_phonon = 1/(exp(conditions.vibent_T0/T) - 1);
    s_per_mode = (1 + n_phonon)*log(1 + n_phonon);
    if n_phonon > 0
        s_per_mode = s_per_mode - n_phonon*log(n_phonon);
    end
    TdS = f_S*3*kBT*s_per_mode*atoms_added;
elseif isClassical
    TdS = 3*kBT*atoms_added;
elseif isOff
    TdS = zeros(size(atoms_added));
else
    error('Vibrational entropy flag must be 3kB, Quantum, or Off')
end
end
