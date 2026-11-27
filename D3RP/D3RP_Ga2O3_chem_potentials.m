function [mu_Ga, mu_O, info] = D3RP_Ga2O3_chem_potentials(T, pO2, conditions)
% Ga and O chemical potentials (eV/atom) at a surface held at temperature T
% and oxygen partial pressure pO2 (in conditions.P_units), with the Ga2O3
% formation reaction  2 Ga + 3/2 O2 = Ga2O3  setting mu_Ga:
%   mu_O  = G_O2(T, P_tot, X_O2 = pO2/P_tot)/2
%   mu_Ga = (G_Ga2O3(T) - 3*mu_O)/2
% If pO2 is so low that mu_Ga would exceed mu of liquid/solid Ga, Ga metal
% would precipitate, so mu_Ga is capped at G_Ga_ls(T) and mu_O is then set
% by the formation reaction (KROGER's 'Ga_ls-rich' limit).
%
% The Gibbs energies come from KROGER's G thermochemistry functions
% G0_O2_gv.m, G0_Ga2O3_ls.m and G0_Ga_ls.m (or the G_*.m file names), which
% are not distributed with the repository: put them on the MATLAB path, or
% use conditions.T_dep_matrix_mu_flag = 'Off' (below).
%
% conditions.T_dep_matrix_mu_flag = 'Off' gives the T-independent DFT-style
% limits: mu_O = conditions.mu_O_fixed and mu_Ga = (conditions.mu_Ga2O3 - 3*mu_O)/2.
info = struct();
info.Ga_rich_capped = false(size(T));
useTdep = strcmp(conditions.T_dep_matrix_mu_flag, 'On');
if useTdep
    X_O2 = pO2/conditions.P_tot;
    G_O2 = local_call_G('O2', T, conditions.P_tot, X_O2, conditions.P_units);
    G_Ga2O3 = local_call_G('Ga2O3', T, conditions.P_tot, 1, conditions.P_units);
    G_Ga = local_call_G('Ga', T, conditions.P_tot, 1, conditions.P_units);
    mu_O = G_O2/2;
    mu_Ga = (G_Ga2O3 - 3*mu_O)/2;
    capped = mu_Ga > G_Ga;
    anyCapped = any(capped(:));
    if anyCapped
        mu_Ga(capped) = G_Ga(capped);
        mu_O(capped) = (G_Ga2O3(capped) - 2*mu_Ga(capped))/3;
        info.Ga_rich_capped = capped;
        warning('D3RP_Ga2O3_chem_potentials: pO2 below the Ga2O3/Ga coexistence value - mu_Ga capped at G_Ga_ls')
    end
    info.G_O2 = G_O2;
    info.G_Ga2O3 = G_Ga2O3;
    info.G_Ga_ls = G_Ga;
else
    mu_O = conditions.mu_O_fixed*ones(size(T));
    mu_Ga = (conditions.mu_Ga2O3 - 3*mu_O)/2;
end
end


function G = local_call_G(which, T, P_tot, X_i, P_units)
isO2 = strcmp(which, 'O2');
isGa2O3 = strcmp(which, 'Ga2O3');
if isO2
    names = {'G0_O2_gv', 'G_O2_gv'};
elseif isGa2O3
    names = {'G0_Ga2O3_ls', 'G_Ga2O3_ls'};
else
    names = {'G0_Ga_ls', 'G_Ga_ls'};
end
for k = 1:numel(names)
    onPath = exist(names{k}, 'file') == 2;
    if onPath
        G = feval(names{k}, T, P_tot, X_i, P_units);
        G = reshape(G, size(T));
        return
    end
end
error('D3RP_Ga2O3_chem_potentials: %s is not on the MATLAB path. Add the KROGER G thermochemistry functions, or set conditions.T_dep_matrix_mu_flag = ''Off'' and give mu_O_fixed and mu_Ga2O3', names{1})
end
