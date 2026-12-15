function [names, notBuilt] = solver_names()
% The eight KROGER solver names, and those not built yet.  Every problem is
% 0D (one uniform crystal) or 1D (a wafer resolved in depth), solved for
% equilibrium (EQ), steady state (SS), a transient under constant drive (TR)
% or a time-dependent drive (TD).  Each name runs an existing engine, so its
% results are those of the engine called directly:
%   0D.EQ   KROGER.EQ                 defect equilibrium at T_equilibrium
%   0D.SS   D3RP_qfl_steady_state     chargestates at fixed quasi-Fermi
%                                     levels (qfl_T)
%   0D.TR   KROGER.DK                 0D kinetics, one temperature, constant
%                                     generation
%   0D.TD   KROGER.DK or KROGER.SQ    0D kinetics with a temperature history,
%                                     timed generation or light (SQ for an
%                                     SQ_time cooling)
%   1D.EQ   (not built yet)           the wafer in equilibrium
%   1D.SS   KROGER.D3RP1D_TD with conditions.steady_state: the wafer
%           starts from its steady state under the drive at t = 0
%           (D3RP_steady_state.m), then runs to t_out
%   1D.TR   KROGER.D3RP1D, or KROGER.D3RP1D_TD with constant bias and light
%   1D.TD   KROGER.D3RP1D_TD          bias, light or generation that change
% TR is TD with constant drive: the same engine, and the name only tells the
% checker to confirm that the drive is constant.  See solver_choice.m,
% solver_problems.m and KROGER.solve.
% pyKROGER: pykroger.solvers.SOLVER_NAMES
names = {'0D.EQ', '0D.SS', '0D.TR', '0D.TD', '1D.EQ', '1D.SS', '1D.TR', '1D.TD'};
notBuilt = {'1D.EQ'};
end
