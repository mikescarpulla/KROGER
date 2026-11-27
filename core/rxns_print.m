function rxns_print(rxns, defects, conditions, T)
% Prints the reaction database as a table: index, status, rate law and its
% parameters, and the standard reaction free energy dG = sum(g_prod) -
% sum(g_reac) at temperature T (computed from the defect database now, not
% stored).  T defaults to conditions.T_anneal.
if nargin < 4
    T = conditions.T_anneal;
end
en = rxns_energetics(rxns, defects, conditions, T);
fprintf('\n%5s %-6s %-9s %-15s %10s %7s %8s  %s\n', 'idx', 'status', 'rate', 'kb', 'k0/sigma/rc', 'Ea(eV)', 'dG(eV)', 'reaction');
for r = 1:rxns.num_rxns
    st = 'open';
    isFrozen = rxns.frozen_rxns(r);
    if isFrozen
        st = 'frozen';
    end
    isClosed = ~rxns.open_rxns(r);
    if isClosed
        st = 'closed';
    end
    rt = rxns.rate_type{r};
    isDiff = strcmp(rt, 'diffusion');
    isSRH = strcmp(rt, 'SRH');
    if isDiff
        par = rxns.capture_radius(r);
    elseif isSRH
        par = rxns.sigma(r);
    else
        par = rxns.k0(r);
    end
    fprintf('%5d %-6s %-9s %-15s %10.3e %7.3f %8.3f  %s\n', r, st, rt, rxns.kb_mode{r}, par, rxns.E_activation(r), en.delta_G(r), rxns.rxn_names{r});
end
cats = unique(rxns.rxn_category);
fprintf('\n%d reactions:', rxns.num_rxns);
for k = 1:numel(cats)
    n = sum(strcmp(rxns.rxn_category, cats{k}));
    fprintf('  %s %d', cats{k}, n);
end
fprintf('\n');
end
