function tolerances = D3RP_solution_check_tolerances()
% The tolerances of the post-run solution checks (D3RP_solution_check_run.m),
% in one place.  pyKROGER: pykroger.d3rp.solution_check.SOLUTION_CHECK_TOLERANCES.
%   poisson_residual_kT          scaled Poisson residual of the interior
%                                nodes, units of kBT/q
%   charge_balance               |Q_total| / (e * integral |rho| dx)
%   element_conservation         relative to the element's content
%   charge_conservation          relative to e * integral sum |q_i| c_i dx
%   conservation_floor_cm2       contents and transfers below this (cm^-2)
%                                are 0 up to round-off
%   current_continuity           relative spread of the total current
%                                between the faces
%   external_circuit             relative to max(|V_applied|, kBT/q)
%   contact_conditions           ln c and psi/kBT at the faces
%   site_occupancy               largest occupied fraction of a site type
%   detailed_balance             |forward - backward| / (forward + backward)
%   detailed_balance_rate_floor  rates below this fraction of the largest
%                                are left out
%   quasi_fermi_levels_eV        stored against recomputed quasi-Fermi levels
%   rejected_steps_per_step      rejected steps per accepted step
%   newton_failures_per_step     Newton failures per accepted step
%   positivity_retries_per_step  positivity retries per accepted step
%   tunneling_coupled_vs_post    coupled against post-processed tunneling
%                                current at low injection (relative)
%   tunneling_low_injection      backflow below this fraction of the forward
%                                tunneling current counts as low injection
tolerances.poisson_residual_kT = 1e-6;
tolerances.charge_balance = 1e-6;
tolerances.element_conservation = 1e-6;
tolerances.charge_conservation = 1e-6;
tolerances.conservation_floor_cm2 = 1.0;
tolerances.current_continuity = 1e-6;
tolerances.external_circuit = 1e-6;
tolerances.contact_conditions = 1e-6;
tolerances.site_occupancy = 1.0;
tolerances.detailed_balance = 1e-3;
tolerances.detailed_balance_rate_floor = 1e-12;
tolerances.quasi_fermi_levels_eV = 1e-9;
tolerances.rejected_steps_per_step = 0.5;
tolerances.newton_failures_per_step = 0.2;
tolerances.positivity_retries_per_step = 0.2;
tolerances.tunneling_coupled_vs_post = 0.05;
tolerances.tunneling_low_injection = 0.01;
end
