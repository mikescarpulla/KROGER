function shape = D3RP_start_changes_shape(additions, x_um)
% The depth shape of add_at_start (D3RP_start_changes.m) at x_um: linear
% between the points of profile_x_um, profile_values and 0 outside them; 1
% everywhere without a profile.  pyKROGER d3rp.start_changes.shape_at.
x_um = reshape(x_um, 1, []);
hasProfile = isfield(additions, 'profile_x_um') || isfield(additions, 'profile_values');
if ~hasProfile
    shape = ones(1, numel(x_um));
    return
end
tableX = reshape(double(additions.profile_x_um), 1, []);
values = reshape(double(additions.profile_values), 1, []);
shape = interp1(tableX, values, x_um, 'linear', 0);
end
