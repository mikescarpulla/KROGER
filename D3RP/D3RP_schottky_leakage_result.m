function D3RP_sol = D3RP_schottky_leakage_result(D3RP_sol, conditions)
% Schottky reverse leakage of every stored profile of a run, added as
% D3RP_sol.schottky_leakage (when conditions.schottky_tunneling_mass is set
% and the left contact is a Schottky barrier, EFs_ref 'Ec'):
%   t            output times (s)
%   J            thermionic + WKB tunneling current through the computed
%                barrier E_c(x) - E_F(metal) (A/cm2, D3RP_schottky_leakage.m)
%   J_over, J_tunnel  its parts over and through the barrier
%   J_FE         the part of J_tunnel from below the metal Fermi level (field
%                emission)
%   J_closed_form     closed form for the same barrier height and the surface
%                field below: Li-Jena-Xing TE + TFE
%                (D3RP_schottky_leakage_closed_form.m) up to their field
%                limit E0 sqrt(e phi_B / kT), Murphy-Good field emission
%                (D3RP_schottky_field_emission_closed_form.m) above it where
%                c kT <= 0.8, NaN in between
%   J_closed_form_FE  the Murphy-Good term alone (NaN where c kT > 0.8)
%   field_V_cm   surface field: the drop of E_c over the first
%                schottky_field_depth_nm (default 10 nm) divided by that depth
%   label        says that these currents are post-processed; with
%                conditions.schottky_tunneling_feedback the coupled tunneling
%                current of the solver is D3RP_sol.currents.J_tunneling
% The metal Fermi level at the left contact is D3RP_sol.E_ref (the gauge of
% the profiles).  Computed after the run: it does not change the solution.
hasModel = isfield(conditions, 'schottky_tunneling_mass');
if ~hasModel
    return
end
reference = D3RP_surface_EF_reference(conditions, 'left');
isSchottky = strcmp(reference, 'Ec');
if ~isSchottky
    return
end
field_depth_nm = 10;
if isfield(conditions, 'schottky_field_depth_nm')
    field_depth_nm = conditions.schottky_field_depth_nm;
end
numOut = numel(D3RP_sol.t);
leak.label = 'post-processed: computed after the run from the stored barriers, not part of the solution';
if isfield(conditions, 'schottky_tunneling_feedback') && isequal(conditions.schottky_tunneling_feedback, true)
    leak.label = [leak.label, '; the coupled tunneling current is currents.J_tunneling'];
end
leak.t = D3RP_sol.t(:)';
leak.J = zeros(1, numOut);
leak.J_over = zeros(1, numOut);
leak.J_tunnel = zeros(1, numOut);
leak.J_FE = zeros(1, numOut);
leak.J_closed_form = zeros(1, numOut);
leak.J_closed_form_FE = zeros(1, numOut);
leak.field_V_cm = zeros(1, numOut);
for k = 1:numOut
    P = D3RP_sol.prof(k);
    barrier = P.EC(:) - D3RP_sol.E_ref;
    [leak.J(k), leak.J_over(k), leak.J_tunnel(k), leak.J_FE(k)] = D3RP_schottky_leakage(P.x_um, barrier, conditions.T_anneal, conditions);
    drop = barrier(1) - interp1(P.x_um(:)*1e3, barrier, field_depth_nm, 'linear');
    leak.field_V_cm(k) = drop/(field_depth_nm*1e-7);
    leak.J_closed_form_FE(k) = D3RP_schottky_field_emission_closed_form(leak.field_V_cm(k), barrier(1), conditions.T_anneal, conditions);
    % TE + TFE closed form up to its field limit (Eq. 15), Murphy-Good FE above it
    field_limit = local_closed_form_field_limit(barrier(1), conditions);
    if leak.field_V_cm(k) <= field_limit
        [J_TE, J_TFE] = D3RP_schottky_leakage_closed_form(leak.field_V_cm(k), barrier(1), conditions.T_anneal, conditions);
        leak.J_closed_form(k) = J_TE + J_TFE;
    else
        leak.J_closed_form(k) = leak.J_closed_form_FE(k);
    end
end
D3RP_sol.schottky_leakage = leak;
end

function field_limit = local_closed_form_field_limit(barrier_eV, conditions)
% upper field limit (V/cm) of the closed form, E0 sqrt(e phi_B / kT)
charge = 1.602176634e-19;
hbar = 1.054571817e-34;
electron_mass = 9.1093837015e-31;
kT = 8.617333262e-5*conditions.T_anneal;
field_scale = 2*sqrt(2*conditions.schottky_tunneling_mass*electron_mass)*(kT*charge)^1.5/(charge*hbar)/100;
field_limit = field_scale*sqrt(barrier_eV/kT);
end
