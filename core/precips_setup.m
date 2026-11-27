function precips_cells = precips_setup(precips, model, defects)
% Structure (temperature independent) of the precipitate size distributions
% for the species list of a kinetic network (kinetic_network).  Returns one
% entry per precipitate type with the size cells, the faces between them
% and the attaching monomers.  Derived data only: the definitions stay in precips.
%
% Size space is divided into cells: sizes 2..N_explicit are cells of width
% 1 (exact discrete master equation); above, cell widths grow as
% (bin_ratio - 1)*N up to N_max.  One variable per cell:
%   z(k) = C_k, number of precipitates with sizes a_k..b_k (cm^-3)
% represented at the centre size Nc_k = (a_k + b_k)/2 (units held: Nc_k*C_k).
% Between neighbouring cells the growth flux is the Scharfetter-Gummel /
% exponential-fitting flux of the size-space Fokker-Planck equation, which
% preserves detailed balance exactly, keeps C_k > 0, and reduces to the
% discrete master equation (A_N*f_N - B_N+1*f_N+1) for unit-width cells
% (precips_rates).
P = numel(precips);
precips_cells = struct([]);
off = 0;
for p = 1:P
    d = precips(p);
    e = struct();
    e.name = d.name;
    u = zeros(1, defects.num_elements);
    for k = 1:numel(d.unit_element_names)
        ie = find(strcmp(defects.element_names, d.unit_element_names{k}));
        if isempty(ie)
            error('precips_setup: element %s of precipitate %s is not in the database', d.unit_element_names{k}, d.name)
        end
        u(ie) = d.unit_element_counts(k);
    end
    e.u = u;
    if isempty(d.Omega) || ~(d.Omega > 0)
        error('precips_setup: precipitate %s needs Omega (cm^3 per unit)', d.name)
    end
    Ne = d.N_explicit;
    if Ne < 2
        error('precips_setup: N_explicit must be at least 2')
    end
    a = (2:Ne)';
    b = (2:Ne)';
    lo = Ne + 1;
    while lo <= d.N_max
        W = max(1, round((d.bin_ratio - 1)*lo));
        hi = min(lo + W - 1, d.N_max);
        a(end+1, 1) = lo;
        b(end+1, 1) = hi;
        lo = hi + 1;
    end
    nc = numel(a);
    e.N_explicit = Ne;
    e.nexp = Ne - 1;
    e.ncell = nc;
    e.cell_a = a;
    e.cell_b = b;
    e.cell_W = b - a + 1;
    e.cell_Nc = (a + b)/2;
    e.nz = nc;
    e.off = off;
    off = off + e.nz;
    e.units = e.cell_Nc;
    nm = cell(nc, 1);
    for k = 1:nc
        if a(k) == b(k)
            nm{k} = sprintf('%s_{%d}', d.name, a(k));
        else
            nm{k} = sprintf('%s_{%d-%d}', d.name, a(k), b(k));
        end
    end
    e.var_names = nm;
    % faces between cells k and k+1: spacing h (units moved per precipitate
    % crossing the face) and the lower size x of the representative
    % transition x -> x+1 (x = N for unit cells)
    e.nf = nc - 1;
    e.face_h = e.cell_Nc(2:end) - e.cell_Nc(1:end-1);
    e.face_x = 0.5*(e.cell_Nc(2:end) + e.cell_Nc(1:end-1)) - 0.5;

    %% attaching monomers (species of the network)
    sIdx = [];
    sSgn = [];
    sEa = [];
    for k = 1:numel(d.attach_names)
        nmk = d.attach_names{k};
        Eak = 0;
        if numel(d.attach_Ea) >= k
            Eak = d.attach_Ea(k);
        end
        js = find(strcmp(model.names, nmk));
        if isempty(js)
            f = find(strcmp(model.fam_names, nmk));
            if isempty(f)
                error('precips_setup: %s (attaching to %s) is not a simulated defect or chargestate', nmk, d.name)
            end
            js = model.fam_members{f(1)};
        end
        for j = js(:)'
            dmj = model.dm(j, :);
            if max(abs(dmj - u)) < 1e-12
                sg = 1;
            elseif max(abs(dmj + u)) < 1e-12
                sg = -1;
            else
                error('precips_setup: %s does not add or remove exactly one unit of %s', model.names{j}, d.name)
            end
            sIdx(end+1, 1) = j;
            sSgn(end+1, 1) = sg;
            sEa(end+1, 1) = Eak;
        end
    end
    if ~any(sSgn > 0)
        error('precips_setup: precipitate %s needs at least one growth monomer (dm = +unit)', d.name)
    end
    e.mono = sIdx;
    e.mono_sgn = sSgn;
    e.mono_Ea = sEa;
    % released carriers: holes for q > 0, electrons for q < 0
    qm = model.q(sIdx);
    e.mono_car = zeros(numel(sIdx), 1);
    e.mono_nu = abs(qm);
    e.mono_car(qm > 0) = model.ih;
    e.mono_car(qm < 0) = model.ie;
    % nucleation pairs of growth monomers
    gi = find(sSgn > 0);
    pa = [];
    pb = [];
    for x = 1:numel(gi)
        for y = x:numel(gi)
            pa(end+1, 1) = gi(x);
            pb(end+1, 1) = gi(y);
        end
    end
    e.pair_a = pa;
    e.pair_b = pb;
    Qp = qm(pa) + qm(pb);
    e.pair_nu = abs(Qp);
    e.pair_car = zeros(numel(pa), 1);
    e.pair_car(Qp > 0) = model.ih;
    e.pair_car(Qp < 0) = model.ie;
    e.pair_same = pa == pb;
    if isempty(precips_cells)
        precips_cells = e;
    else
        precips_cells(p) = e;
    end
end
end
