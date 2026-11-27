function rl = rxns_new()
% Starts an empty reaction list.  Add reactions with rxns_add
% and convert the list to the saved rxns database format with
% rxns_finalize.
rl = struct();
rl.reac = {};
rl.prod = {};
rl.rate_type = {};
rl.k0 = [];
rl.sigma = [];
rl.capture_radius = [];
rl.coulomb_flag = [];
rl.E_activation = [];
rl.kb_mode = {};
rl.kb_k0 = [];
rl.delta_G = [];
rl.name = {};
rl.category = {};
rl.open = [];
rl.frozen = [];
rl.notes = {};
end
