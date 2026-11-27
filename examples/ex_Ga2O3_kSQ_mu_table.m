function conditions = ex_Ga2O3_kSQ_mu_table(conditions, defects, pO2)
% Ambient chemical potentials for kinetic_SQ in beta-Ga2O3: a table of
% mu_Ga, mu_O vs T (400..1300 K) at oxygen pressure pO2 (atm), Sn fixed
% (NaN: its total is conserved), other elements absent (-Inf).
Tg = linspace(400, 1300, 46)';
M = -Inf(numel(Tg), defects.num_elements);
iGa = find(strcmp(defects.element_names, 'Ga'));
iO = find(strcmp(defects.element_names, 'O'));
iSn = find(strcmp(defects.element_names, 'Sn'));
for k = 1:numel(Tg)
    [M(k, iGa), M(k, iO)] = D3RP_Ga2O3_chem_potentials(Tg(k), pO2, conditions);
end
M(:, iSn) = NaN;
conditions.kSQ_mu_T = Tg;
conditions.kSQ_mu = M;
end
