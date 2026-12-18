function out = D3RP_interface_states_outputs(interface, Yc, Xc, nv, conditions)
% Result fields of the interface states (D3RP_interface_states_build.m) at
% the output times (Yc, Xc: cell arrays of the transient's states and nodes):
% names, node, x_um, kind, depths_eV, bin_density_cm2, charges (per entry),
% unknown_entry and unknown_charge (per unknown), density_cm2 (unknowns x
% times, cm^-2), charge_C_cm2 (entries x times), barrier_eV (Ec(0) -
% E_F,metal at the left contact, 1 x times), phi_metal, metal_EF_eV and
% has_interfacial_layer.
% Python: pykroger.d3rp.interface_states (interface_outputs).
kT = conditions.kB*conditions.T_anneal;
c0 = conditions.solver.c_shift;
nt = numel(Yc);
nEntries = numel(interface.entries);
out = struct();
out.names = interface.names;
out.node = [interface.entries.node];
out.x_um = zeros(1, nEntries);
for k = 1:nEntries
    out.x_um(k) = Xc{1}(interface.entries(k).node)*1e4;
end
out.kind = {interface.entries.kind};
out.depths_eV = {interface.entries.depths_eV};
out.bin_density_cm2 = {interface.entries.bin_density_cm2};
out.charges = {interface.entries.charges};
out.unknown_entry = interface.u_entry;
out.unknown_charge = interface.u_charge;
out.density_cm2 = zeros(interface.n_unknowns, nt);
out.charge_C_cm2 = zeros(nEntries, nt);
out.barrier_eV = NaN(1, nt);
out.phi_metal = interface.phi_metal;
out.metal_EF_eV = interface.metal_EF_eV;
out.has_interfacial_layer = ~isempty(interface.layer);
for k = 1:nt
    J = numel(Xc{k});
    z = Yc{k}(nv*J + (1:interface.n_unknowns));
    n = max(exp(z(:)) - c0, 0);
    out.density_cm2(:, k) = n;
    for entry = 1:nEntries
        members = interface.u_entry == entry;
        out.charge_C_cm2(entry, k) = conditions.q*sum(interface.u_charge(members).*n(members));
    end
    out.barrier_eV(k) = interface.node_Ec(1) - interface.metal_EF_eV - kT*Yc{k}(1);
end
% sheet species of conditions.interfaces (D3RP_interface_reactions_build.m):
% their densities, the atoms they hold (cm^-2, per element) and the potential
% steps of the dipole species across the left contact (V, semiconductor minus
% metal) and across the right face (V, outside minus semiconductor)
if isfield(interface, 'faces') && ~isempty(interface.faces)
    faces = interface.faces;
    sheet = faces.first_unknown + (1:faces.n_sheet);
    out.sheet_species_names = faces.sheet_names;
    out.sheet_species_density_cm2 = out.density_cm2(sheet, :);
    elements = vertcat(faces.entries.sheet_elements);
    if faces.n_sheet > 0
        out.sheet_element_totals_cm2 = elements'*out.sheet_species_density_cm2;
        out.dipole_step_V = kT*(faces.s_dipole_left'*out.sheet_species_density_cm2);
        out.dipole_step_right_V = kT*(faces.s_dipole_right'*out.sheet_species_density_cm2);
    else
        out.sheet_element_totals_cm2 = zeros(0, nt);
        out.dipole_step_V = zeros(1, nt);
        out.dipole_step_right_V = zeros(1, nt);
    end
end
end
