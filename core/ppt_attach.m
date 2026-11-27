function model = ppt_attach(model, pz, pT)
% Appends the precipitate cell populations of pz (ppt_setup) to the species
% list of a kinetic network, as immobile, neutral pseudo-species, so that a
% transport code (D3RP) carries them as ordinary unknowns at every
% node.  Their sources come from ppt_rates, not from the mass-action
% network (the reaction matrices get zero columns for them).  pT: the
% tables of ppt_at_T at the model temperature (the model is isothermal).
% Added fields: model.Ns_network (species of the network), model.ppt_index
% (indices of the pseudo-species), model.is_ppt, model.pz, model.pT.
% The element content of a cell is units*u, so element totals include the
% precipitates.
Ns0 = model.Ns;
nz = sum([pz.nz]);
ip = Ns0 + (1:nz)';
names = vertcat(pz.var_names);
dmz = zeros(nz, size(model.dm, 2));
for p = 1:numel(pz)
    iz = pz(p).off + (1:pz(p).nz)';
    dmz(iz, :) = pz(p).units*pz(p).u;
end
model.names = [model.names(:); names];
model.code = [model.code(:); zeros(nz, 1)];
model.q = [model.q(:); zeros(nz, 1)];
model.g = [model.g(:); zeros(nz, 1)];
model.lnN = [model.lnN(:); zeros(nz, 1)];
model.D = [model.D(:); zeros(nz, 1)];
model.dm = [model.dm; dmz];
model.fam = [model.fam(:); zeros(nz, 1)];
model.carrier = [model.carrier(:); zeros(nz, 1)];
model.vth = [model.vth(:); NaN(nz, 1)];
model.Ns_network = Ns0;
model.Ns = Ns0 + nz;
model.ppt_index = ip;
model.is_ppt = [false(Ns0, 1); true(nz, 1)];
model.pz = pz;
model.pT = pT;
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
