%% compute concentrations of chargestates at the lowest T assuming conc of defects are all frozen at higher T's
% improvements 10/11/2025 by MS:
% simplified repeated blocks of code in chargestate number calculations
% updated definition of the quantum vibent per mode to (n+1)ln(n+1)-n ln(n)
% added dG for defects and chargestates as output variables for both equilibrium and fullquench
% standardized variable names to dummy_X (and got rid of misspelled dumy_X)

function[modified_SQ_dark_sol] = modify_SQ_by_defect_removal(input_SQ_dark_sol, dummy_conditions, dummy_defects,dummy_modification)

% The full quench itself (chargestates and carriers at T_fullquench for the
% frozen defect totals) is done by core/defect_fullquench_from_totals.m.

% dummy_modification.which_defects = vector list of which ones
% dummy_modification.new_value = vector list of new values


%%%%%  initialize the solution structure.  copy from the equilibrium solution
modified_SQ_dark_sol = input_SQ_dark_sol;

% rmfield clears unnecessary variables from the struct
modified_SQ_dark_sol = rmfield(modified_SQ_dark_sol, {'charge_bal_err','element_bal_err','tot_bal_err'});
modified_SQ_dark_sol = rmfield(modified_SQ_dark_sol, {'n','p','EFn','EFp','chargestates'});

% clear modified_SQ_dark_sol.charge_bal_err modified_SQ_dark_sol.element_bal_err modified_SQ_dark_sol.tot_bal_err
% clear modified_SQ_dark_sol.n modified_SQ_dark_sol.p modified_SQ_dark_sol.EFn modified_SQ_dark_sol.EFp
% clear modified_SQ_dark_sol.chargestates

Nd = input_SQ_dark_sol.Nd(:,:,end);
Na = input_SQ_dark_sol.Na(:,:,end);
clear input_SQ_dark_sol.Na input_SQ_dark_sol.Nd


num_chardist = numel(input_SQ_dark_sol.SQ_chardists);
num_Trates = numel(input_SQ_dark_sol.SQ_Trates);
num_defects = size(input_SQ_dark_sol.defects,4);
num_cs = size(input_SQ_dark_sol.cs,4);
num_mods = numel(dummy_modification.which_defects);

defects_holder = zeros(num_chardist,num_Trates,num_defects);
cs_holder = zeros(num_chardist,num_Trates,num_cs);
modified_SQ_dark_sol.n = zeros(num_chardist,num_Trates);
modified_SQ_dark_sol.p = zeros(num_chardist,num_Trates);
modified_SQ_dark_sol.sth1 = zeros(num_chardist,num_Trates);
modified_SQ_dark_sol.sth2 = zeros(num_chardist,num_Trates);
modified_SQ_dark_sol.EF = zeros(num_chardist,num_Trates);
modified_SQ_dark_sol.charge_bal_err = zeros(num_chardist,num_Trates);

% the incoming SQ_sol.defects has indices i,j,l,k where k indexes the defect.  Dont ask why it
% just is.

num_tempcalcs = size(input_SQ_dark_sol.defects,3);   %size of defects along 3rd dim, which stores the

old_defects = input_SQ_dark_sol.defects;
input_SQ_dark_sol.defects = zeros(1,num_defects);
modified_SQ_dark_sol.defects = defects_holder;
modified_SQ_dark_sol.cs = cs_holder;


for m = 1:num_mods
    old_defects(:,:,:,dummy_modification.which_defects(m)) = dummy_modification.new_value(m);
end


% frozen defect totals of every (chardist, Trate) case, one row each
num_cases = num_chardist*num_Trates;
case_totals = zeros(num_cases, num_defects);
case_chardist = zeros(num_cases, 1);
case_Trate = zeros(num_cases, 1);
row = 0;
for i_1 = 1:num_chardist      %loop over chardist
    for j = 1:num_Trates    %loop over Trate
        row = row + 1;
        l_freeze = input_SQ_dark_sol.l_value_for_defects_cs(i_1,j);
        case_totals(row,:) = reshape(old_defects(i_1,j,l_freeze,:), 1, num_defects);
        case_chardist(row) = i_1;
        case_Trate(row) = j;
    end
end
quench = defect_fullquench_from_totals(case_totals, dummy_conditions, dummy_defects);
for row = 1:num_cases
    i_1 = case_chardist(row);
    j = case_Trate(row);
    modified_SQ_dark_sol.defects(i_1,j,:) = case_totals(row,:);
    modified_SQ_dark_sol.EF(i_1,j) = quench.EF(row);
    modified_SQ_dark_sol.n(i_1,j) = quench.n(row);
    modified_SQ_dark_sol.p(i_1,j) = quench.p(row);
    modified_SQ_dark_sol.sth1(i_1,j) = quench.sth1(row);
    modified_SQ_dark_sol.sth2(i_1,j) = quench.sth2(row);
    modified_SQ_dark_sol.cs(i_1,j,:) = quench.cs(row,:);
    modified_SQ_dark_sol.charge_bal_err(i_1,j) = quench.charge_bal_err(row);
end

%%%%%%%%%%%%%% end of main calc  %%%%%%%%%%%%%%%%%%

end   %%%%%end main function