%% E05_kinetic_network_at_T.m
% kinetic_network_at_T re-evaluates the temperature-dependent parts of a
% reaction network without rebuilding it (used by KROGER.DK at every
% time step of a cooling profile).  It must equal a fresh build: every
% numeric field of the model and of its reactions (rate constants of the
% diffusion-limited reactions use the capture diffusivity of the summed
% diffusion tensors of the two reactants, core/diffusion_capture_coefficient.m).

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
    structs = {m1, m2; m1.rx, m2.rx};
    level_names = {'model', 'model.rx'};
    worst = 0;
    worst_name = 'none';
    n_compared = 0;
    for level = 1:2
        s1 = structs{level, 1};
        s2 = structs{level, 2};
        f = fieldnames(s2);
        for j = 1:numel(f)
            a = s2.(f{j});
            isComparable = isnumeric(a) && isfield(s1, f{j}) && isequal(size(a), size(s1.(f{j})));
            if ~isComparable
                continue
            end
            n_compared = n_compared + 1;
            b = s1.(f{j});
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
                worst_name = [level_names{level} '.' f{j}];
            end
        end
    end
    fprintf('\nT = %d K: re-evaluation %.3f s, fresh build %.3f s (%d numeric fields of the model and its reactions; largest difference in "%s")\n', T, t1, t2, n_compared, worst_name);
    report_check('max relative difference over all numeric fields', worst, 1e-12);
end

