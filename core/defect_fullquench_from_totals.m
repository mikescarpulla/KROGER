function quench = defect_fullquench_from_totals(defect_totals, dummy_conditions, dummy_defects)
% KROGER full quench of frozen defect totals: for every row of
% defect_totals (num_rows x num_defects, cm^-3) the total of each defect is
% fixed and its chargestates, the electrons, holes and other electronic
% carriers re-equilibrate with a common Fermi level at
% conditions.T_fullquench (kBT_fullquench, EcT/EvT/NcT/NvT_fullquench).
% Used by defect_fullquench_dark (rows = equilibrium temperatures) and by
% modify_SQ_by_defect_removal (rows = SQ cooling cases).
% Returns quench.EF, n, p, sth1, sth2, charge_bal_err, EF_iterations
% (num_rows x 1), cs (num_rows x num_cs), carrier_conc (num_rows x number
% of carriers) and carrier_names.
num_rows = size(defect_totals, 1);
carrier_list_dummy = carrier_list(0, 0, 1, 1, dummy_conditions);   % all electronic carriers (core/carrier_list.m)
quench.carrier_names = carrier_list_dummy.names';
quench.EF = zeros(num_rows,1);
quench.n = zeros(num_rows,1);
quench.p = zeros(num_rows,1);
quench.sth1 = zeros(num_rows,1);
quench.sth2 = zeros(num_rows,1);
quench.carrier_conc = zeros(num_rows,numel(quench.carrier_names));
quench.cs = zeros(num_rows,dummy_defects.num_cs);
quench.charge_bal_err = zeros(num_rows,1);

% EF solver: 'bracketed_newton' (default) = safeguarded Newton on the
% log-balance of the charge, which is strictly decreasing in EF with a single
% root inside [Ev - 3, Ec + 3] eV (guaranteed, ~5 evaluations); 'grid_fzero'
% = the original grid search followed by fzero
EF_solver = 'bracketed_newton';
if isfield(dummy_conditions,'EF_solver_flag')
    EF_solver = dummy_conditions.EF_solver_flag;
end
quench.EF_iterations = zeros(num_rows,1);
for j = 1:num_rows  % loops over the rows of frozen defect totals, all quenched to T_fullquench
    if strcmp(EF_solver,'grid_fzero')
        EF_guess = FQ_EF_guess(dummy_conditions);   % get a guess for EF close to minimum using trial and error
        EF_out = fzero(@FQ_charge_bal, EF_guess);
        EF_out = fzero(@FQ_charge_bal, EF_out);  %restart just in case
    elseif strcmp(EF_solver,'bracketed_newton')
        if j==1
            EF_guess = 0.5*(dummy_conditions.EvT_fullquench + dummy_conditions.EcT_fullquench);
        else
            EF_guess = quench.EF(j-1);
        end
        [EF_out, quench.EF_iterations(j)] = FQ_EF_Bracketed(EF_guess);
    else
        error('EF_solver_flag must be bracketed_newton or grid_fzero')
    end
    quench.EF(j) = EF_out;
    [quench.n(j), quench.p(j), quench.sth1(j), quench.sth2(j), ~, quench.carrier_conc(j,:)] = FQ_carrier_concentrations(EF_out);
    quench.cs(j,:) = FQ_chargestate_concentrations(EF_out);  % compute the defect and carrier concentrations from the EF
    quench.charge_bal_err(j) = FQ_charge_bal(EF_out);
  end


%%%%%%%%%%%%%%% subroutines %%%%%%%%%%%%%%%%%%%%%%%%%%%

    function [guess] = FQ_EF_guess(FQEF_conditions)
        % function that uses grid search to get EF close to the charge balance solution.  It will output two values for EF that bracket the solution unless something is strange about the charge_bal vs EF (i.e. its not monotonic   %%%%%%%%%%%%

        EF_int = FQEF_conditions.kBT_fullquench / FQEF_conditions.fullquench_EF_search_step_divisor;   % this guarantees you can't miss the solution whcih should be thus within kB/2 of the guess
        EF_grid = (FQEF_conditions.EvT_fullquench - 5*FQEF_conditions.kBT_fullquench) : EF_int : (ceil(FQEF_conditions.EgT_fullquench/EF_int)*EF_int + 5*FQEF_conditions.kBT_fullquench);  % this makes a grid to check over the range -5kBT to Eg+5kBT.  This is ok since we have Fermi-Dirac stats
        nn = size(EF_grid,2);
        errs = zeros(1,nn);

        for i=1:nn
            guess = EF_grid(i);
            errs(i)=FQ_charge_bal(guess);
        end

        edge_index = find(diff(sign(errs))~=0);   %  this finds the rising/falling edge where error changes sign

        if sum(size(edge_index)==[1 1])==2
            min_index = [edge_index edge_index+1];   % so we are finding the two guesses that bracket the solution one + and one -
            %     elseif sum(size(edge_index)~=[1 1])==2
            %         disp('waring: charge balance error may not be monotonic')
        elseif sum(size(edge_index)==[1 2])==2
            min_index = edge_index;
        else
            error('something strange about charge balance error vs EF - solutions may not be valid')
        end

        guess = EF_grid(min_index);
    end    %%%% end EF_guess



    function [EF, iters] = FQ_EF_Bracketed(EF)
        % safeguarded Newton on r(EF) = ln(positive charge) - ln(negative
        % charge) inside a bracket that always contains the unique root
        lo = dummy_conditions.EvT_fullquench - 3;
        hi = dummy_conditions.EcT_fullquench + 3;
        for i_w = 1:10
            if FQ_log_balance(lo) > 0
                break
            end
            lo = lo - 2;
        end
        for i_w = 1:10
            if FQ_log_balance(hi) < 0
                break
            end
            hi = hi + 2;
        end
        if ~(FQ_log_balance(lo) > 0 && FQ_log_balance(hi) < 0)
            error('defect_fullquench_from_totals: the charge balance could not be bracketed')
        end
        EF = min(max(EF, lo), hi);
        iters = 0;
        for i_it = 1:200
            iters = i_it;
            [r, dr] = FQ_log_balance(EF);
            if abs(r) < 1e-12
                break
            end
            if r > 0
                lo = EF;
            else
                hi = EF;
            end
            EF_new = EF - r/dr;
            if ~(dr < 0) || ~(EF_new > lo && EF_new < hi)
                EF_new = 0.5*(lo + hi);
            end
            if hi - lo < 1e-14
                EF = EF_new;
                break
            end
            EF = EF_new;
        end
    end



    function [r, dr] = FQ_log_balance(EF_dummy)
        % r = ln(Q+) - ln(Q-) of the full-quench charge balance and dr/dEF.
        % Chargestates of each defect are Boltzmann-distributed at EF with the
        % frozen total (computed in log form, no overflow).
        kT = dummy_conditions.kBT_fullquench;
        q = dummy_defects.cs_q;
        lw = -calc_dG_cs_rel(EF_dummy)/kT;
        N = zeros(dummy_defects.num_cs, 1);
        dN = zeros(dummy_defects.num_cs, 1);
        for i = 1:dummy_defects.num_defects
            idx = find(dummy_defects.cs_ID == i);
            w = exp(lw(idx) - max(lw(idx)));
            w = w/sum(w);
            N(idx) = w*defect_totals(j,i);
            qbar = sum(q(idx).*w);
            dN(idx) = -N(idx).*(q(idx) - qbar)/kT;
        end
        [c, cl, dc] = carrier_concentrations(EF_dummy, kT, dummy_conditions.EcT_fullquench, dummy_conditions.EvT_fullquench, dummy_conditions.NcT_fullquench, dummy_conditions.NvT_fullquench, dummy_conditions);
        qc = cl.q(:);
        c = c(:);
        dc = dc(:);
        pos = q > 0;
        neg = q < 0;
        Qp = sum(q(pos).*N(pos)) + sum(qc(qc > 0).*c(qc > 0)) + dummy_conditions.Nd;
        Qn = sum(-q(neg).*N(neg)) + sum(-qc(qc < 0).*c(qc < 0)) + dummy_conditions.Na;
        dQp = sum(q(pos).*dN(pos)) + sum(qc(qc > 0).*dc(qc > 0));
        dQn = sum(-q(neg).*dN(neg)) + sum(-qc(qc < 0).*dc(qc < 0));
        r = log(Qp) - log(Qn);
        dr = dQp/Qp - dQn/Qn;
    end



    function [charge_bal] = FQ_charge_bal(EF_dummy)
        %%%% function that computes the net charge
        [~, ~, ~, ~, carrier_charge] = FQ_carrier_concentrations(EF_dummy);   % net charge of all electronic carriers
        [N_cs_FQ] = FQ_chargestate_concentrations(EF_dummy);
        charge_bal = sum(dummy_defects.cs_q .* N_cs_FQ') + carrier_charge + dummy_conditions.Nd - dummy_conditions.Na ;
    end  % charge_bal



    function [N_cs_FQ] = FQ_chargestate_concentrations(EF_dummy)
        %% Given EF and total number of each defect type, figure out the number of each charge state.

        N_cs_FQ = zeros(1,dummy_defects.num_cs);% set up arrays
        Z = zeros(1,dummy_defects.num_defects);
        [dG_cs_rel] = calc_dG_cs_rel(EF_dummy);
        Boltz_facs = exp(-dG_cs_rel/dummy_conditions.kBT_fullquench);
        for i = 1:dummy_defects.num_defects  % loop over defects (defect.cs_ID) - not over charge states
            indices = dummy_defects.cs_ID == i;  % find the indices of the charge states of the ith defect
            Z(i) = sum(Boltz_facs(indices)); % matrix with Z value for each defect (computed from Boltz factors for each charge state in that defect
            N_cs_FQ(indices) = Boltz_facs(indices)/Z(i) * defect_totals(j,i);     % equilib_dark_sol.defects(j,i) is a scalar, Z(i) is a scalar
        end
    end  %%%% end chargestate concentrations



    function [dG_cs_rel] = calc_dG_cs_rel(EF_dummy)
        % formation free energy without the mu terms: dH + q*EF - T*dS_vib
        dG_cs_rel = dummy_defects.cs_Eform + dummy_defects.cs_q * EF_dummy - vibrational_entropy_TdS(dummy_conditions.kBT_fullquench, dummy_conditions.T_fullquench, dummy_conditions, sum(dummy_defects.cs_dm,2));
    end



    function [n, p, sth1, sth2, carrier_charge, c_car] = FQ_carrier_concentrations(EF_dummy)
        % electronic carriers at the quench temperature from the shared
        % carrier description (core/carrier_concentrations.m); see
        % Carrier_Concentrations in defect_equilibrium_dark.m
        [c_car, cl] = carrier_concentrations(EF_dummy, dummy_conditions.kBT_fullquench, dummy_conditions.EcT_fullquench, dummy_conditions.EvT_fullquench, dummy_conditions.NcT_fullquench, dummy_conditions.NvT_fullquench, dummy_conditions);
        carrier_charge = sum(cl.q.*c_car);
        [n, p, sth1, sth2] = carrier_legacy_totals(c_car, cl);
        c_car = c_car';
    end


end
