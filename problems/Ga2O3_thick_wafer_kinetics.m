%% Ga2O3_thick_wafer_kinetics.m
% Thick-wafer kinetics in beta-Ga2O3 (a problem, not an example: the
% results are reported, not checked against tolerances).
%
% A 600 um beta-Ga2O3 wafer cut on (001) is annealed by KROGER.D3RP1D at
% 1273 K in 1 atm O2 for 1e7 s, the anneal of examples/E11 (which uses a
% 10 um wafer).  Two initial states, each uniform through the wafer:
%   1  3e18 cm^-3 Sn and 2e16 cm^-3 Ga vacancies
%   2  the same plus added_divacancies V_Ga-V_O divacancies (1e17 cm^-3),
%      all of them V_Ga1,ib-V_O1, the only V_Ga-V_O complex of the database
% The defects of each initial state are spread over their configurations,
% charge states and complexes (free and Sn-paired V_Ga, ...) as in local
% equilibrium at the anneal temperature: KROGER.EQ with the Ga, O and Sn
% defect totals fixed (Sn_Ga is a Ga deficit of one and an Sn excess of one,
% a Ga vacancy a Ga deficit of one, a divacancy a deficit of one Ga and one
% O).  The divacancies are held at their total in that calculation (only
% their charge states follow local equilibrium), so they start as
% divacancies and not as whatever local equilibrium would make of the extra
% Ga and O vacancies.
%
% For each scenario the script reports, at the wafer centre: how much it
% still changes over the last output interval; the comparison with
% equilibrium with the ambient (Sn fixed) and with local equilibrium at the
% local Ga, O and Sn content; the largest defect families; how far the V_Ga
% have diffused in from the surfaces and how deep the layer healed of O
% vacancies is.  Each result is saved (.mat) and, with make_plots, plotted.
% Needs the G thermochemistry functions of Ga2O3, Ga and O2.
% (Python: problems/ga2o3_thick_wafer_kinetics.py)

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
addpath(fullfile('..', 'Ga2O3'))

%% scenario settings
thickness_um = 600;
mesh_hmax_um = 1;
output_times_s = logspace(-9, 7, 33);
Sn_total = 3e18;               % cm^-3
Ga_vacancies = 2e16;           % cm^-3, all configurations, free and Sn-paired
added_divacancies = 1e17;      % cm^-3, scenario 2 only, all charge states
divacancy_name = 'V_{Ga1,ib}-V_{O1}';
scenario_names = {'Sn + V_Ga', 'Sn + V_Ga + V_Ga-V_O divacancies'};
scenario_added_divacancies = [0 added_divacancies];
make_plots = true;

for scenario_number = 1:numel(scenario_names)
    fprintf('\n===== scenario %d: %s =====\n', scenario_number, scenario_names{scenario_number});
    [conditions, defects, rxns] = D3RP_Ga2O3_setup();
    conditions.solver.verbose = 0;
    conditions.thickness_um = thickness_um;
    conditions.mesh_hmax_um = mesh_hmax_um;
    conditions.t_out = output_times_s;
    conditions.fixed_element_concs = Sn_total;
    T = conditions.T_anneal;
    model = kinetic_network(defects, conditions, T, rxns);
    S = load(fullfile('..', 'D3RP', conditions.defect_db_fname));
    kroger_defects = S.defects;
    num_cs = kroger_defects.num_cs;
    iGa = find(strcmp(defects.element_names, 'Ga'));
    iO = find(strcmp(defects.element_names, 'O'));
    iSn = find(strcmp(defects.element_names, 'Sn'));
    [mu_Ga, mu_O] = D3RP_Ga2O3_chem_potentials(T, conditions.ambient_left, conditions);

    %% KROGER.EQ settings at T on the bands of the kinetic model (the ambient
    %% mu_Ga, mu_O are also the starting point when every host element is fixed)
    kc = conditions;
    kc.T_equilibrium = T;
    kc.num_T_equilibrium = 1;
    kc.kBT_equilibrium = conditions.kB*T;
    kc.T_dep_bands_flag = 'On';
    kc.EgT_equilibrium = model.bands.Eg;
    kc.EcT_equilibrium = model.bands.Ec;
    kc.EvT_equilibrium = model.bands.Ev;
    kc.NcT_equilibrium = model.bands.Nc;
    kc.NvT_equilibrium = model.bands.Nv;
    kc.num_elements = kroger_defects.num_elements;
    kc.muT_equilibrium = -30*ones(1, kroger_defects.num_elements);
    kc.muT_equilibrium(iGa) = mu_Ga;
    kc.muT_equilibrium(iO) = mu_O;
    kc.Nd = 0;
    kc.Na = 0;
    kc.fixed_defects = zeros(kroger_defects.num_defects, 1);
    kc.num_fixed_defects = 0;
    kc.T_dep_fixed_defect_flag = 'Off';
    kc.fixed_defects_concentrations = 0;
    kc.fixed_conc_flag = zeros(1, kroger_defects.num_elements);
    kc.fixed_conc_flag([iGa iO iSn]) = 1;
    kc.fixed_conc_values = zeros(1, kroger_defects.num_elements);
    kc.num_fixed_elements = 3;
    kc.indices_of_fixed_elements = [iGa iO iSn];
    kc.search_method_flag = 'Newton';
    kc.Ef_mu_guesses_supplied_flag = 'Off';
    kc.site_blocking_flag = 'Off';
    kc.host_element_names = {'Ga', 'O'};
    kc.host_element_sites = {[1 2], [3 4 5]};

    %% initial state: local equilibrium at T of the scenario's defect totals,
    %% with the added divacancies held at their total
    divacancies = scenario_added_divacancies(scenario_number);
    initial_totals = [-(Sn_total + Ga_vacancies + divacancies) -divacancies Sn_total];
    kc_initial = kc;
    kc_initial.fixed_conc_values([iGa iO iSn]) = initial_totals;
    hasDivacancies = divacancies > 0;
    if hasDivacancies
        i_divacancy = find(strcmp(cellstr(kroger_defects.defect_names), divacancy_name));
        kc_initial.fixed_defects(i_divacancy) = 1;
        kc_initial.num_fixed_defects = 1;
        kc_initial.fixed_defects_concentrations = zeros(kroger_defects.num_defects, 1);
        kc_initial.fixed_defects_concentrations(i_divacancy) = divacancies;
    end
    eq_initial = KROGER.EQ(kc_initial, kroger_defects);
    c_initial = zeros(model.Ns, 1);
    c_initial(model.cs_map(1:num_cs)) = eq_initial.cs(:);
    conditions.init_mode = 'user';
    conditions.init_user_cbulk = c_initial;
    num_families = numel(model.fam_names);
    fam_initial = zeros(num_families, 1);
    for f = 1:num_families
        fam_initial(f) = sum(c_initial(model.fam_members{f}));
    end
    fprintf('initial state (local equilibrium at %.0f K, Ga, O, Sn defect totals %.3e, %.3e, %.3e cm^-3): Ec - EF = %.4f eV\n', T, initial_totals(1), initial_totals(2), initial_totals(3), model.bands.Ec - eq_initial.EFn);
    [~, order] = sort(fam_initial, 'descend');
    for k = order(1:6)'
        fprintf('  %-26s %.4e\n', model.fam_names{k}, fam_initial(k));
    end

    tic;
    sol = KROGER.D3RP1D(conditions, defects, rxns);
    fprintf('anneal: %d steps, %.0f s\n', sol.nsteps, toc);

    %% the centre of the (symmetric) wafer at the last two output times
    P = sol.prof(end);
    P_before = sol.prof(end-1);
    c_mid = P.C(end, :)';
    c_mid_before = P_before.C(end, :)';
    big = c_mid > 1e8;
    fprintf('\nstill changing: largest |d ln c| at the centre between t = %.1e and %.1e s (c > 1e8 cm^-3): %.3e\n', sol.t(end-1), sol.t(end), max(abs(log(c_mid(big)./c_mid_before(big)))));

    %% equilibrium with the ambient (mu_Ga, mu_O of the surfaces) at the centre Sn content
    Sn_mid = model.dm(:, iSn)'*c_mid;
    mu = -Inf(1, defects.num_elements);
    mu(iGa) = mu_Ga;
    mu(iO) = mu_O;
    mu(iSn) = NaN;
    eq_ambient = kinetic_equilibrium(model, conditions, T, mu, iSn, Sn_mid);
    %% local equilibrium at the centre Ga, O and Sn content
    totals_mid = model.dm'*c_mid;
    kc_local = kc;
    kc_local.fixed_conc_values([iGa iO iSn]) = totals_mid([iGa iO iSn]);
    eq_local = KROGER.EQ(kc_local, kroger_defects);
    c_local = zeros(model.Ns, 1);
    c_local(model.cs_map(1:num_cs)) = eq_local.cs(:);
    dEF_mid = P.EC(end) - P.EFn(end);
    fprintf('Ec - EF at the centre: KROGER.D3RP1D %.4f eV, ambient equilibrium %.4f eV, local equilibrium %.4f eV (initially %.4f eV)\n', dEF_mid, model.bands.Ec - eq_ambient.EF, model.bands.Ec - eq_local.EFn, model.bands.Ec - eq_initial.EFn);
    fprintf('centre Ga, O, Sn defect totals %.3e, %.3e, %.3e cm^-3; mu_Ga, mu_O local %.4f, %.4f eV, ambient %.4f, %.4f eV\n', totals_mid(iGa), totals_mid(iO), totals_mid(iSn), eq_local.mu(iGa), eq_local.mu(iO), mu_Ga, mu_O);
    near_local = big & (c_local > 0);
    fprintf('max |ln(c/c_local)| over the species above 1e8 cm^-3: %.3e\n', max(abs(log(c_mid(near_local)./c_local(near_local)))));

    %% the families at the centre
    fam_mid = zeros(num_families, 1);
    fam_ambient = zeros(num_families, 1);
    fam_local = zeros(num_families, 1);
    for f = 1:num_families
        members = model.fam_members{f};
        fam_mid(f) = sum(c_mid(members));
        fam_ambient(f) = sum(eq_ambient.c(members));
        fam_local(f) = sum(c_local(members));
    end
    is_O_vacancy_family = ~cellfun(@isempty, strfind(model.fam_names(:), 'V_{O'));
    is_Ga_vacancy_family = ~cellfun(@isempty, strfind(model.fam_names(:), 'V_{Ga'));
    fprintf('\nlargest families and the O-vacancy families at the centre (cm^-3)\n');
    fprintf('  %-26s %11s %11s %11s %11s\n', 'family', 'initial', 'D3RP1D', 'ambient eq', 'local eq');
    [~, order] = sort(fam_mid, 'descend');
    show = unique([order(1:6); find(is_O_vacancy_family & fam_mid > 1e8)], 'stable');
    for k = show(:)'
        fprintf('  %-26s %11.4e %11.4e %11.4e %11.4e\n', model.fam_names{k}, fam_initial(k), fam_mid(k), fam_ambient(k), fam_local(k));
    end

    %% depth profiles: Ga vacancies diffusing in, O vacancies drained from the surfaces
    x_um = P.x_um(:);
    num_nodes = numel(x_um);
    fam_profile = zeros(num_nodes, num_families);
    for f = 1:num_families
        fam_profile(:, f) = sum(P.C(:, model.fam_members{f}), 2);
    end
    Ga_vacancies_profile = sum(fam_profile(:, is_Ga_vacancy_family), 2);
    O_vacancies_profile = sum(fam_profile(:, is_O_vacancy_family), 2);
    is_divacancy_family = strcmp(model.fam_names(:), divacancy_name);
    divacancies_profile = fam_profile(:, is_divacancy_family);
    x_centre = x_um(end);
    fprintf('\nGa vacancies (all forms): surface %.3e, centre %.3e cm^-3 (initially %.3e, ambient equilibrium %.3e)\n', Ga_vacancies_profile(1), Ga_vacancies_profile(end), sum(fam_initial(is_Ga_vacancy_family)), sum(fam_ambient(is_Ga_vacancy_family)));
    % in-diffusion front: where the total falls below the logarithmic
    % midpoint of the initial and the ambient-equilibrium bulk values
    Ga_vacancies_level = sqrt(sum(fam_initial(is_Ga_vacancy_family))*sum(fam_ambient(is_Ga_vacancy_family)));
    above = Ga_vacancies_profile > Ga_vacancies_level;
    i_front = find(above ~= above(1), 1);
    if isempty(i_front)
        fprintf('  above %.2e cm^-3 (midway on a log scale) through the whole wafer at %.1e s\n', Ga_vacancies_level, sol.t(end));
    else
        fprintf('  in-diffusion front (%.2e cm^-3, midway on a log scale) at %.2f um (half thickness %.1f um) at %.1e s\n', Ga_vacancies_level, x_um(i_front), x_centre, sol.t(end));
    end
    fprintf('O vacancies (all forms): surface %.3e, centre %.3e cm^-3 (initially %.3e, ambient equilibrium %.3e)\n', O_vacancies_profile(1), O_vacancies_profile(end), sum(fam_initial(is_O_vacancy_family)), sum(fam_ambient(is_O_vacancy_family)));
    above = O_vacancies_profile > 0.5*O_vacancies_profile(end);
    i_front = find(above ~= above(1), 1);
    has_healed_layer = (O_vacancies_profile(end) > 2*O_vacancies_profile(1)) && ~isempty(i_front);
    if has_healed_layer
        x_front = x_um(i_front);
        fprintf('  healed layer (below half the centre value) %.3f um deep at %.1e s; a parabolic front reaches the centre after about %.1e s\n', x_front, sol.t(end), sol.t(end)*(x_centre/x_front)^2);
    else
        fprintf('  no healed layer: the centre value is not above the surface value\n');
    end
    fprintf('%s divacancies: surface %.3e, centre %.3e cm^-3 (initially %.3e, ambient equilibrium %.3e, local equilibrium at the centre %.3e)\n', divacancy_name, divacancies_profile(1), divacancies_profile(end), fam_initial(is_divacancy_family), fam_ambient(is_divacancy_family), fam_local(is_divacancy_family));

    %% save and plot
    D3RP_sol = sol;
    save_fname = sprintf('Ga2O3_thick_wafer_kinetics_scenario%d.mat', scenario_number);
    save(save_fname, 'D3RP_sol', 'conditions', 'defects', 'rxns', '-v7');
    fprintf('Saved results to %s\n', save_fname);
    if make_plots
        D3RP_plot_results(sol, defects, conditions);
    end
end
