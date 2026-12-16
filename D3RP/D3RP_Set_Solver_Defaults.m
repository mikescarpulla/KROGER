%% D3RP_Set_Solver_Defaults.m
% Default time-integration and Newton controls of KROGER.D3RP1D (any
% material).  Run it before changing individual entries in a scenario script.

% time integration and Newton controls
conditions.solver.dt0 = 1e-13;          % first time step (s)
conditions.solver.dt_min = 1e-20;
conditions.solver.dt_max = Inf;
conditions.solver.dt_growth_max = 2;
conditions.solver.bdf_order = 2;
conditions.solver.rtol = 0.02;          % local error tolerance on ln(c) and psi/kBT
conditions.solver.atol_conc = 1e8;      % concentrations below this do not control the step (cm^-3)
conditions.solver.newton_maxit = 30;      % chord-Newton iterations allowed per step
conditions.solver.chord_rate = 0.3;       % refresh the Jacobian if an iteration contracts less than this
conditions.solver.jac_reuse_ratio = 3;    % reuse the previous step's LU if a0/dt changed by less than this factor
conditions.solver.jac_reuse_maxit = 6;    % ... and the previous step converged within this many iterations
conditions.solver.newton_tol = 1e-8;      % on weighted updates of ln(c) (tight -> exact conservation)
conditions.solver.newton_tol_phi = 1e-6;  % on updates of psi/kBT
conditions.solver.newton_floor = 1e-5;    % accept when a fresh-Jacobian update stalls below this (roundoff floor)
conditions.solver.newton_slow = 15;       % do not grow dt after a step that needed more iterations than this
conditions.solver.du_limit = 5;         % max change of ln(c) per Newton update
conditions.solver.dphi_limit = 20;      % max change of psi/kBT per Newton update
conditions.solver.c_shift = 1e3;       % c0 in the variables w = ln(c + c0) (cm^-3); far below
                                        % atol_conc.  Species below c0 behave almost linearly in w, so
                                        % Newton converges for trace species (with c0 = 1 it cycles on
                                        % species at 1-1000 cm^-3, e.g. O_i in Ga2O3 at long times)
conditions.solver.u_max = log(1e26);
conditions.solver.conservation_fixer = 'On'; % keep exact totals of elements that cannot leave (e.g. dopants)
conditions.solver.current_step_control = false; % true: the terminal current controls the time step too
conditions.solver.current_atol_A_cm2 = 1e-12;    % currents below this do not control the step (A/cm^2)
conditions.solver.tunneling_floor_hold = false;  % true: the tunneling energy floor is kept between steps while still good
conditions.solver.verbose = 1;
