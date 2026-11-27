function en = rxns_energetics(rxns, defects, conditions, T)
% Charge balance, atom balance and standard reaction free energy of every
% reaction in an rxns database at temperature T, using all defects of the
% database (the simulated subset does not matter here).
%   en.delta_G (N x 1, eV) = sum(nu_prod*g_prod) - sum(nu_reac*g_reac)
%                            (KROGER energy scale; NaN if a species is unknown)
%   en.dq      (N x 1)     net charge change (must be 0)
%   en.ddm     (N x nel)   net atom change (must be 0)
%   en.unknown (N x 1)     true if a species is not available
sp = kinetic_species(defects, conditions, T, true);
N = rxns.num_rxns;
en = struct();
en.delta_G = zeros(N, 1);
en.dq = zeros(N, 1);
en.ddm = zeros(N, defects.num_elements);
en.unknown = false(N, 1);
for r = 1:N
    nk = size(rxns.reactant_names, 2);
    for k = 1:nk
        nm = rxns.reactant_names{r, k};
        isEmpty = isempty(nm);
        if isEmpty
            continue
        end
        i = find(strcmp(sp.names, nm));
        notFound = isempty(i);
        if notFound
            en.unknown(r) = true;
            continue
        end
        nu = rxns.r_stoich(r, k);
        en.delta_G(r) = en.delta_G(r) - nu*sp.g(i(1));
        en.dq(r) = en.dq(r) - nu*sp.q(i(1));
        en.ddm(r, :) = en.ddm(r, :) - nu*sp.dm(i(1), :);
    end
    nk = size(rxns.product_names, 2);
    for k = 1:nk
        nm = rxns.product_names{r, k};
        isEmpty = isempty(nm);
        if isEmpty
            continue
        end
        i = find(strcmp(sp.names, nm));
        notFound = isempty(i);
        if notFound
            en.unknown(r) = true;
            continue
        end
        nu = rxns.p_stoich(r, k);
        en.delta_G(r) = en.delta_G(r) + nu*sp.g(i(1));
        en.dq(r) = en.dq(r) + nu*sp.q(i(1));
        en.ddm(r, :) = en.ddm(r, :) + nu*sp.dm(i(1), :);
    end
end
en.delta_G(en.unknown) = NaN;
end
