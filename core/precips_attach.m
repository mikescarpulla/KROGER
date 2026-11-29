function model = precips_attach(model, precips_cells, precips_data)
% Appends the precipitate cell populations of precips_cells (precips_setup) to the species
% list of a kinetic network, as immobile, neutral pseudo-species, so that a
% transport code (KROGER.D3RP1D) carries them as ordinary unknowns at every
% node.  Their sources come from precips_rates, not from the mass-action
% network (the reaction matrices get zero columns for them).  precips_data: the
% tables of precips_at_T at the model temperature (the model is isothermal).
% Added fields: model.Ns_network (species of the network), model.precips_index
% (indices of the pseudo-species), model.is_precips, model.precips_cells, model.precips_data.
% The element content of a cell is units*u, so element totals include the
% precipitates.
Ns0 = model.Ns;
nz = sum([precips_cells.nz]);
ip = Ns0 + (1:nz)';
names = vertcat(precips_cells.var_names);
dmz = zeros(nz, size(model.dm, 2));
for p = 1:numel(precips_cells)
    iz = precips_cells(p).off + (1:precips_cells(p).nz)';
    dmz(iz, :) = precips_cells(p).units*precips_cells(p).u;
end
model.names = [model.names(:); names];
model.code = [model.code(:); zeros(nz, 1)];
model.q = [model.q(:); zeros(nz, 1)];
model.g = [model.g(:); zeros(nz, 1)];
model.lnN = [model.lnN(:); zeros(nz, 1)];
model.D = [model.D(:); zeros(nz, 1)];
model.D_axes = [model.D_axes; zeros(nz, 3)];
model.D_depth = [model.D_depth(:); zeros(nz, 1)];
model.dm = [model.dm; dmz];
model.fam = [model.fam(:); zeros(nz, 1)];
model.carrier = [model.carrier(:); zeros(nz, 1)];
model.vth = [model.vth(:); NaN(nz, 1)];
model.Ns_network = Ns0;
model.Ns = Ns0 + nz;
model.precips_index = ip;
model.is_precips = [false(Ns0, 1); true(nz, 1)];
model.precips_cells = precips_cells;
model.precips_data = precips_data;
% zero columns / rows in the network matrices
rx = model.rx;
R = size(rx.Mf, 1);
rx.Mf = [rx.Mf, sparse(R, nz)];
rx.Mb = [rx.Mb, sparse(R, nz)];
rx.S = [rx.S; sparse(nz, R)];
rx.Sabs = [rx.Sabs; sparse(nz, R)];
if isfield(rx, 'medB') && ~isempty(rx.medB)
    rx.medB = [rx.medB, sparse(size(rx.medB, 1), nz)];
end
model.rx = rx;
if isfield(model, 'med') && isfield(model.med, 'A')
    model.med.A = [model.med.A, sparse(size(model.med.A, 1), nz)];
end
end
