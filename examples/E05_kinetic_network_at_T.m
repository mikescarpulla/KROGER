%% E05_kinetic_network_at_T.m
% kinetic_network_at_T re-evaluates the temperature-dependent parts of a
% reaction network without rebuilding it (used by kinetic_SQ at every
% time step of a cooling profile).  It must equal a fresh build.

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
[conditions, defects, rxns] = D3RP_Ga2O3_setup();
model0 = kinetic_network(defects, conditions, 1273.15, rxns);
T_list = [500 900 1700];
for k = 1:numel(T_list)
    T = T_list(k);
    tic;
    m1 = kinetic_network_at_T(model0, defects, conditions, T);
    t1 = toc;
    tic;
    m2 = kinetic_network(defects, conditions, T, rxns);
    t2 = toc;
    f = fieldnames(m2);
    worst = 0;
    worst_name = 'none';
    for j = 1:numel(f)
        a = m2.(f{j});
        if isnumeric(a) && isfield(m1, f{j}) && isequal(size(a), size(m1.(f{j})))
            b = m1.(f{j});
            ok = isfinite(a) & isfinite(b);
            same_inf = isequal(isfinite(a), isfinite(b));
            d = 0;
            if any(ok(:))
                d = max(abs(a(ok) - b(ok))./max(abs(a(ok)), 1e-300));
            end
            if ~same_inf
                d = Inf;
            end
            if d > worst
                worst = d;
                worst_name = f{j};
            end
        end
    end
    fprintf('\nT = %d K: re-evaluation %.3f s, fresh build %.3f s (largest difference in field "%s")\n', T, t1, t2, worst_name);
    report_check('max relative difference over all numeric fields', worst, 1e-12);
end
