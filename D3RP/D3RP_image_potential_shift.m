function image_g = D3RP_image_potential_shift(model, conditions, x_cm, symmetric)
% Image potential of charged species near a Schottky contact
% (conditions.image_potential_flag 'On', default 'Off'): image_g = -E
% (Ns x J, eV) at the nodes x_cm, summed over the image contacts, or [] when
% the image potential is off or no contact makes images.
%   E_i(d) = Z_i^2 q/(16 pi eps0 eps_r max(d, d_c))   (eV)
% the classical image energy of a point charge Z_i q in front of a perfect
% conductor (Sze and Ng, Physics of Semiconductor Devices, 3rd ed., Wiley
% (2007), section 3.2.4, https://doi.org/10.1002/9780470068328).  eps_r is
% conditions.schottky_ifl_eps_r for the band carriers and conditions.eps_r
% for every other charged species; d_c = conditions.image_potential_cutoff_nm
% (default 0.2 nm), the value at the contact node (d = 0).  Precipitates
% feel no image.  image_g is part of the band profile shift_g
% (D3RP_band_profile.m): it drives drift and diffusion, shifts the backward
% rates of every reaction and the quasi-Fermi levels; the tunneling barriers
% (D3RP_barrier_frame_energies.m) leave it out, since their WKB integrals
% hold their own exact image term.
% Python twin: pyKROGER/src/pykroger/d3rp/image_potential.py (image_shift).
image_g = [];
if ~D3RP_image_potential_on(conditions)
    return
end
sides = D3RP_image_potential_sides(conditions, symmetric);
if isempty(sides)
    return
end
si = D3RP_si_constants();
x = reshape(x_cm, 1, []);
cutoff = D3RP_image_potential_cutoff(conditions);
eps_r = D3RP_image_potential_permittivity(model, conditions);
charge = reshape(model.q, [], 1);
prefactor = charge.^2*si.elementary_charge_C./(16*pi*si.vacuum_permittivity_F_m*eps_r);
image_g = zeros(model.Ns, numel(x));
for k = 1:numel(sides)
    if strcmp(sides{k}, 'left')
        distance_nm = (x - x(1))*1e7;
    else
        distance_nm = (x(end) - x)*1e7;
    end
    distance_m = max(distance_nm, cutoff)*1e-9;
    image_g = image_g - prefactor./distance_m;
end
if isfield(model, 'precips_index')
    image_g(model.precips_index, :) = 0;
end
end


function eps_r = D3RP_image_potential_permittivity(model, conditions)
% eps_r of the image energy of every species (Ns x 1).
eps_r = double(conditions.eps_r)*ones(model.Ns, 1);
carrierEpsR = double(conditions.eps_r);
if isfield(conditions, 'schottky_ifl_eps_r') && ~isempty(conditions.schottky_ifl_eps_r)
    carrierEpsR = double(conditions.schottky_ifl_eps_r(1));
end
for i = 1:model.Ns
    k = model.carrier(i);
    if k > 0 && model.car_is_band(k)
        eps_r(i) = carrierEpsR;
    end
end
if any(~(eps_r > 0))
    error('image potential: the relative permittivities (eps_r, schottky_ifl_eps_r) must be positive')
end
end
