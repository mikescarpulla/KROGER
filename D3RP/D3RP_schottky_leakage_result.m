function D3RP_sol = D3RP_schottky_leakage_result(D3RP_sol, conditions, model)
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
% the profiles).
% With conditions.schottky_barriers (D3RP_barrier_make.m) and the model,
% D3RP_sol.schottky_leakage_barriers (a cell row) also holds the same
% currents for every named barrier (name, then the fields above), each in its
% own frame (D3RP_barrier_profile_frame.m): the carrier's band measured from
% its contact's metal Fermi level (holes downwards) and its own constants;
% each current is the magnitude of the carriers' flow from the metal (A/cm2).
% Computed after the run: it does not change the solution.
% pyKROGER: pykroger.d3rp.schottky.schottky_leakage_result
if nargin < 3
    model = [];
end
if isfield(conditions, 'schottky_tunneling_mass') && strcmp(D3RP_surface_EF_reference(conditions, 'left'), 'Ec')
    numOut = numel(D3RP_sol.t);
    frames = cell(numOut, 2);
    for k = 1:numOut
        P = D3RP_sol.prof(k);
        frames{k, 1} = P.x_um;
        frames{k, 2} = P.EC(:) - D3RP_sol.E_ref;
    end
    D3RP_sol.schottky_leakage = local_leakage_of_frames(D3RP_sol, frames, conditions, [], 'the coupled tunneling current is currents.J_tunneling');
end
if ~isempty(model) && isfield(conditions, 'schottky_barriers')
    D3RP_sol.schottky_leakage_barriers = {};
    barriers = D3RP_barrier_list(model, conditions);
    for b = 1:numel(barriers)
        barrier = barriers{b};
        numOut = numel(D3RP_sol.t);
        frames = cell(numOut, 2);
        usable = isfinite(barrier.constants.mass);
        for k = 1:numOut
            [x_um, band, ok] = D3RP_barrier_profile_frame(barrier, D3RP_sol.prof(k), conditions, D3RP_sol.E_ref);
            usable = usable && ok;
            frames{k, 1} = x_um;
            frames{k, 2} = band;
        end
        if ~usable
            continue
        end
        leak = local_leakage_of_frames(D3RP_sol, frames, conditions, barrier.constants, 'the coupled tunneling current of each barrier is currents.J_tunneling_from_metal');
        leak.name = barrier.name;
        D3RP_sol.schottky_leakage_barriers{end + 1} = leak;
    end
end
end


function leak = local_leakage_of_frames(D3RP_sol, frames, conditions, constants, coupledLabel)
% the post-processed leakage fields for one barrier: frames holds, for every
% stored profile, the positions from the contact (um) and the barrier (eV) in
% the carrier's frame
field_depth_nm = 10;
if isfield(conditions, 'schottky_field_depth_nm')
    field_depth_nm = conditions.schottky_field_depth_nm;
end
numOut = numel(D3RP_sol.t);
leak = struct();
leak.label = 'post-processed: computed after the run from the stored barriers, not part of the solution';
if isfield(conditions, 'schottky_tunneling_feedback') && isequal(conditions.schottky_tunneling_feedback, true)
    leak.label = [leak.label, '; ', coupledLabel];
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
    x_um = frames{k, 1};
    barrier = frames{k, 2}(:);
    [leak.J(k), leak.J_over(k), leak.J_tunnel(k), leak.J_FE(k)] = D3RP_schottky_leakage(x_um, barrier, conditions.T_anneal, conditions, [], [], [], [], constants);
    drop = barrier(1) - interp1(x_um(:)*1e3, barrier, field_depth_nm, 'linear');
    leak.field_V_cm(k) = drop/(field_depth_nm*1e-7);
    % NaN when the barrier is gone (barrier(1) <= 0: no closed form)
    if ~(barrier(1) > 0)
        leak.J_closed_form_FE(k) = NaN;
        leak.J_closed_form(k) = NaN;
        continue
    end
    leak.J_closed_form_FE(k) = D3RP_schottky_field_emission_closed_form(leak.field_V_cm(k), barrier(1), conditions.T_anneal, conditions, [], constants);
    % TE + TFE closed form up to its field limit (Eq. 15), Murphy-Good FE above it
    field_limit = local_closed_form_field_limit(barrier(1), conditions, constants);
    if leak.field_V_cm(k) <= field_limit
        [J_TE, J_TFE] = D3RP_schottky_leakage_closed_form(leak.field_V_cm(k), barrier(1), conditions.T_anneal, conditions, constants);
        leak.J_closed_form(k) = J_TE + J_TFE;
    else
        leak.J_closed_form(k) = leak.J_closed_form_FE(k);
    end
end
end

function field_limit = local_closed_form_field_limit(barrier_eV, conditions, constants)
% upper field limit (V/cm) of the closed form, E0 sqrt(e phi_B / kT)
si = D3RP_si_constants();
charge = si.elementary_charge_C;
hbar = si.reduced_planck_J_s;
electron_mass = si.electron_mass_kg;
kT = si.boltzmann_eV_K*conditions.T_anneal;
mass = D3RP_barrier_constant_values(conditions, constants);
field_scale = 2*sqrt(2*mass*electron_mass)*(kT*charge)^1.5/(charge*hbar)/100;
field_limit = field_scale*sqrt(barrier_eV/kT);
end
