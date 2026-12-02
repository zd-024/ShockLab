function ref = reference_jet(cfg, pa)
%REFERENCE_JET  Textbook jet quantities for comparison, from the exit state only.
%   Exit Mach number, stagnation pressure, the fully expanded (pressure matched) jet and the predicted diamond spacing.
%   Prandtl vortex-sheet / Pack result: shock cell length L = 1.306 * D_j * sqrt(M_j^2 - 1)  (about +-15 % for real jets).
%   Mach disk position of an underexpanded sonic jet (Ashkenas-Sherman): x_m = 0.67 * D_e * sqrt(p0/pa).  It is a fit to
%   experiments for sonic and near-sonic exits at high pressure ratio; it is only a rough guide for a supersonic exit.
g = cfg.gamma;  R = cfg.R;
ce = sqrt(g*cfg.p_e/cfg.rho_e);  Me = cfg.u_e/ce;
p0 = cfg.p_e*jet.isentropic.p0_p(Me, g);  T0 = (cfg.p_e/(cfg.rho_e*R))*jet.isentropic.T0_T(Me, g);
if nargin < 2, pa = cfg.pa0; end
De = 2*cfg.Re;
ref = struct('M_e', Me, 'p0', p0, 'T0', T0, 'pe_over_pa', cfg.p_e/pa, 'D_e', De);
if p0 > pa
    Mj = jet.isentropic.M_from_pressure_ratio(p0/pa, g);
    Dj = De*sqrt(jet.isentropic.A_Astar(Mj, g)/jet.isentropic.A_Astar(Me, g));
    ref.M_j = Mj;  ref.D_j = Dj;  ref.L_cell = 1.306*Dj*sqrt(Mj^2 - 1);
    ref.x_mach_disk = 0.67*De*sqrt(p0/pa);
else
    ref.M_j = NaN;  ref.D_j = NaN;  ref.L_cell = NaN;  ref.x_mach_disk = NaN;
end
end
