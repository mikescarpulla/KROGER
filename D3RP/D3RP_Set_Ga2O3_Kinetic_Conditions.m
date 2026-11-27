%% D3RP_Set_Ga2O3_Kinetic_Conditions.m
% Run-time options for the kinetics.  The reaction network and all reaction
% parameters (rate laws, cross sections, capture radii, barriers) are in the
% rxns database (built by D3RP_Build_Ga2O3_Reactions.m); they are
% not repeated here.

% defects to simulate (names in the D3RP database); empty = all of
% them.  Reactions in rxns that involve other defects are left out.
conditions.kinetic_defect_list = {};

% mediated diffusion (KROGER SQ style): chargestates with a mediator in the
% defect database (defects.cs_diffusion_mediator_name) diffuse with
%   D_eff = cs_Do*exp(-cs_Emigration/kBT)*a_med
%   'site_fraction' : a_med = sum over mediator chargestates of c/N  (dimensionless)
%   'concentration' : a_med = sum of c (cm^-3; cs_Do then in cm^5/s, as in
%                     the KROGER SQ draft)
% With 'Off' the mediator names are ignored and cs_Do is an ordinary D0.
conditions.mediated_diffusion_flag = 'Off';
conditions.mediated_diffusion_norm = 'site_fraction';
