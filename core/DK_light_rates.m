function rates = DK_light_rates(model, conditions, T, dbt_params, transitions, hasBandToBand)
% Optical rate constants of KROGER.DK at temperature T from the trap <-> band
% optics package (dbt_*.m, which must be on the path), for the external light
% of dbt_params.light only (the internal blackbody field is switched off: the
% thermal radiative processes are part of the reaction network).
%   model           kinetic_network at T (species energies g, carriers ie, ih)
%   dbt_params      the dbt params struct (constants, material, bands, trap,
%                   light, carriers.vth_n_300 / vth_p_300)
%   transitions     struct array: occupied, empty (species names), optional
%                   trap (fields that replace those of dbt_params.trap) and
%                   EI_TC (zero-phonon ionization energy to the CB, eV)
%   hasBandToBand   true: band-to-band generation rate as well
% rates (one entry per transition):
%   k_TC   photoionization of the occupied trap to the CB (s^-1):
%          occupied -> empty + e
%   k_CT   stimulated capture of a CB electron by the empty trap (cm^3 s^-1):
%          rate = k_CT*n*c_empty
%   k_VT   VB electron promoted into the empty trap (s^-1): empty -> occupied + h
%   k_TV   stimulated drop of the trapped electron into the VB (cm^3 s^-1):
%          rate = k_TV*p*c_occupied
%   EI_TC, EI_VT   ionization energies used (eV)
%   G_band_to_band  net band-to-band generation by the light (cm^-3 s^-1)
%   Eg_dbt, Eg_model   band gaps of the dbt bands and of the KROGER model (eV)
% The trap level: unless a transition sets trap.ET0, the dbt level is placed
% so that its ionization energy to the CB equals EI_TC, by default the
% thermal one of the KROGER model, g(empty) + g(e) - g(occupied).  The
% carriers are a nondegenerate reference (n = p = 1 cm^-3), so k_CT and k_TV
% are per carrier and there is no Pauli blocking (valid below degeneracy).
reference_density = 1;
num_transitions = numel(transitions);
rates.k_TC = zeros(1, num_transitions);
rates.k_CT = zeros(1, num_transitions);
rates.k_VT = zeros(1, num_transitions);
rates.k_TV = zeros(1, num_transitions);
rates.EI_TC = zeros(1, num_transitions);
rates.EI_VT = zeros(1, num_transitions);
rates.G_band_to_band = 0;
base = local_base(dbt_params, T, reference_density);
rates.Eg_dbt = base.bands.Eg_T;
rates.Eg_model = model.bands.Eg;
if abs(rates.Eg_dbt - rates.Eg_model) > 0.05
    warning('KROGER:DK:band_gap', 'At %g K the dbt band gap (%.3f eV) differs from the KROGER band gap (%.3f eV)', T, rates.Eg_dbt, rates.Eg_model);
end
for j = 1:num_transitions
    transition = transitions(j);
    params = base;
    if isfield(transition, 'trap') && ~isempty(transition.trap)
        names = fieldnames(transition.trap);
        for field_index = 1:numel(names)
            params.trap.(names{field_index}) = transition.trap.(names{field_index});
        end
    end
    hasOwnLevel = isfield(transition, 'trap') && ~isempty(transition.trap) && isfield(transition.trap, 'ET0');
    if ~hasOwnLevel
        EI_target = local_ionization_energy(model, transition);
        params.trap.ET0 = params.bands.Ec_T - EI_target - params.trap.xT*params.bands.dEg;
    end
    params.b2b.on = false;
    params = local_spectra(params);
    rates.k_TC(j) = params.trap.abs_TC;
    rates.k_CT(j) = params.trap.stim_CT/reference_density;
    rates.k_VT(j) = params.trap.abs_VT;
    rates.k_TV(j) = params.trap.stim_TV/reference_density;
    rates.EI_TC(j) = params.trap.EI_TC;
    rates.EI_VT(j) = params.trap.EI_VT;
end
if hasBandToBand
    params = base;
    params.b2b.on = true;
    if ~isfield(params.light, 'Emax') || isempty(params.light.Emax)
        % the grid must reach the light above the gap
        params.light.Emax = params.bands.Eg_T + 1.5;
    end
    params = local_spectra(params);
    rates.G_band_to_band = params.b2b.rates.net_gen_ext;
end
end


function params = local_base(dbt_params, T, reference_density)
% the dbt problem at this temperature with a nondegenerate reference state
params = dbt_params;
params.T = T;
params.kBT_eV = params.kB_eV*T;
params.carriers.vth_n = params.carriers.vth_n_300*sqrt(T/300);
params.carriers.vth_p = params.carriers.vth_p_300*sqrt(T/300);
params.carriers.nonEQ_mode = 'densities';
params.carriers.n = reference_density;
params.carriers.p = reference_density;
params.bands.bgr_on = false;
params.light.int_BB_flag = false;
if ~isfield(params, 'b2b')
    params.b2b = struct();
end
params = dbt_bands(params);
end


function params = local_spectra(params)
% the dbt steps from the trap to the integrated rates (dbt_new_script order)
params.light.Eph_eV = [];
params = dbt_trap(params);
params = dbt_nonrad_xsect(params);
params = dbt_make_Eph(params);
params = dbt_rad_xsect(params);
params = dbt_photon_fields(params);
params = dbt_rates(params);
end


function EI = local_ionization_energy(model, transition)
% zero-phonon ionization energy of the occupied trap to the CB (eV)
if isfield(transition, 'EI_TC') && ~isempty(transition.EI_TC)
    EI = transition.EI_TC;
    return
end
occupied = find(strcmp(model.names, transition.occupied), 1);
empty = find(strcmp(model.names, transition.empty), 1);
EI = model.g(empty) + model.g(model.ie) - model.g(occupied);
end
