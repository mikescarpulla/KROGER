%% convert_defects_db_to_current_names.m
% Renames the fields of a KROGER defect database (.mat file holding the
% struct 'defects') from the original field names to the current names
% (those introduced in the April 2026 renaming, e.g. CdTe_Intuon_natives.mat):
%
%   chargestate_names            -> cs_names
%   num_chargestates             -> num_cs
%   cs_charge                    -> cs_q
%   cs_dHo                       -> cs_Eform
%   defect_num_chargestates_per  -> defect_num_cs_per
%   elementnames                 -> element_names
%   numelements                  -> num_elements
%   cs_prefactor                 -> cs_tot_prefactor
%
% cs_Do and cs_Emigration given per defect are expanded to one value per
% chargestate (each chargestate gets the value of its defect), as in the
% other current-format databases.  All other fields are kept unchanged and
% the field order follows the current format.
%
% Usage: set in_fname and out_fname below and run.

in_fname = 'Ga2O3_Varley_all_defects_new_092724.mat';
out_fname = 'Ga2O3_Varley_all_defects_new_092724.mat';

S = load(in_fname);
d = S.defects;
old_names = {'chargestate_names', 'num_chargestates', 'cs_charge', 'cs_dHo', 'defect_num_chargestates_per', 'elementnames', 'numelements', 'cs_prefactor'};
new_names = {'cs_names', 'num_cs', 'cs_q', 'cs_Eform', 'defect_num_cs_per', 'element_names', 'num_elements', 'cs_tot_prefactor'};
for k = 1:numel(old_names)
    hasOld = isfield(d, old_names{k});
    if hasOld
        d.(new_names{k}) = d.(old_names{k});
        d = rmfield(d, old_names{k});
    end
end

% per-defect diffusion parameters -> one value per chargestate
perDefect = numel(d.cs_Do) == d.num_defects;
if perDefect
    d.cs_Do = d.cs_Do(d.cs_ID);
    d.cs_Emigration = d.cs_Emigration(d.cs_ID);
end

field_order = {'cs_names', 'defect_names', 'num_defects', 'num_cs', 'cs_ID', 'cs_q', 'cs_Eform', 'cs_dm', 'cs_num_each_site', 'defect_num_cs_per', 'cs_indices_lo', 'cs_indices_hi', 'element_names', 'num_elements', 'cs_Do', 'cs_Emigration', 'cs_degen_factor_elec', 'cs_degen_factor_config', 'cs_site_prefactor', 'cs_tot_prefactor', 'mu_names', 'mu_names_with_units'};
extra = setdiff(fieldnames(d), field_order, 'stable');
d = orderfields(d, [field_order(:); extra(:)]);

defects = d;
save(out_fname, 'defects', '-v7');
fprintf('Saved %s with fields:\n', out_fname);
disp(fieldnames(defects)')
