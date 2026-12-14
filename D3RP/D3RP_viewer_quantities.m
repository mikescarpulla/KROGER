function quantities = D3RP_viewer_quantities()
% The quantities that D3RP_results_viewer plots vs position, one struct per
% quantity:
%   key          name used by the D3RP_viewer_* functions
%   label        menu text
%   y_label      axis label
%   signed       true when values can be negative (a log axis then shows
%                the magnitude)
%   log_allowed  false for energies
%   on_faces     true for quantities defined between the nodes (currents,
%                fluxes)
%   versus_time  true for a quantity plotted against time instead of position
%                (the Schottky reverse leakage of D3RP_schottky_leakage_result.m,
%                and the charge of the interface states and the left contact
%                barrier of D3RP_interface_states_outputs.m)
quantities = struct('key', {}, 'label', {}, 'y_label', {}, 'signed', {}, 'log_allowed', {}, 'on_faces', {}, 'versus_time', {});
quantities(1) = struct('key', 'bands', 'label', 'Band diagram (energies vs x)', 'y_label', 'Energy (eV)', 'signed', true, 'log_allowed', false, 'on_faces', false, 'versus_time', false);
quantities(2) = struct('key', 'species', 'label', 'Species concentrations vs x', 'y_label', 'Concentration (cm^{-3})', 'signed', false, 'log_allowed', true, 'on_faces', false, 'versus_time', false);
quantities(3) = struct('key', 'families', 'label', 'Defect family totals vs x', 'y_label', 'Concentration (cm^{-3})', 'signed', false, 'log_allowed', true, 'on_faces', false, 'versus_time', false);
quantities(4) = struct('key', 'currents', 'label', 'Currents by species vs x', 'y_label', 'Current density (A cm^{-2})', 'signed', true, 'log_allowed', true, 'on_faces', true, 'versus_time', false);
quantities(5) = struct('key', 'fluxes', 'label', 'Particle fluxes by species vs x', 'y_label', 'Particle flux (cm^{-2} s^{-1})', 'signed', true, 'log_allowed', true, 'on_faces', true, 'versus_time', false);
quantities(6) = struct('key', 'rates', 'label', 'Net reaction rates vs x', 'y_label', 'Net reaction rate (cm^{-3} s^{-1})', 'signed', true, 'log_allowed', true, 'on_faces', false, 'versus_time', false);
quantities(7) = struct('key', 'gross_rates', 'label', 'Gross reaction rates (forward + backward) vs x', 'y_label', 'Gross reaction rate (cm^{-3} s^{-1})', 'signed', false, 'log_allowed', true, 'on_faces', false, 'versus_time', false);
quantities(8) = struct('key', 'leakage', 'label', 'Schottky reverse leakage vs time', 'y_label', 'Current density (A cm^{-2})', 'signed', false, 'log_allowed', true, 'on_faces', false, 'versus_time', true);
quantities(9) = struct('key', 'interface_charge', 'label', 'Interface state charge vs time', 'y_label', 'Sheet charge (C cm^{-2})', 'signed', true, 'log_allowed', true, 'on_faces', false, 'versus_time', true);
quantities(10) = struct('key', 'interface_barrier', 'label', 'Left contact barrier vs time (interface states)', 'y_label', 'E_C(0) - E_{F,metal} (eV)', 'signed', true, 'log_allowed', false, 'on_faces', false, 'versus_time', true);
end
