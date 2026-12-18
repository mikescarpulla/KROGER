function fields = D3RP_interface_fields()
% The fields of an interface definition file (format "KROGER interface 1",
% shared with pyKROGER: pykroger.d3rp.interface_files).
%   description       format, name, description, sources, orientation,
%                     termination (text; orientation and termination say
%                     which interface this is and are not read by the solver)
%   content           materials ({front side, back side}), dipoles, states,
%                     sites, sheet_species, reactions, reservoir,
%                     metal_mu_eV, transport
%   dipole            the fields of each fixed dipole: name, count_cm2 (number
%                     of dipoles per area, cm^-2; one dipole is one positive
%                     and one negative charge), separation_nm (the distance
%                     between its two charges, > 0 with the positive charge
%                     toward the back side), charge_e (charge of each end, e,
%                     default 1), eps_r (permittivity across it, default
%                     that of the back side)
%   reaction          the fields that go to a conditions.interfaces entry
%   transport_models  'thermionic' (default) or 'drift_diffusion'
% There is no band offset field: the offset comes from the electron
% affinities of the materials and the dipoles (D3RP_interface_conditions.m).
fields.format = 'KROGER interface 1';
fields.description = {'format', 'name', 'description', 'sources', 'orientation', 'termination'};
fields.content = {'materials', 'dipoles', 'states', 'sites', 'sheet_species', 'reactions', 'reservoir', 'metal_mu_eV', 'transport'};
fields.interface = [fields.description, fields.content];
fields.dipole = {'name', 'count_cm2', 'separation_nm', 'charge_e', 'eps_r'};
fields.reaction = {'sites', 'sheet_species', 'reactions', 'reservoir', 'metal_mu_eV'};
fields.transport_models = {'thermionic', 'drift_diffusion'};
end
