function cfg = plume_cfg(N, in, pa, res, n_flow)
%PLUME_CFG  Solver configuration for jet.nozzle_solve.  res: 'preview' (fast), 'draft', 'standard' or 'fine'.
G = N.gas;
cfg = struct('gamma', G.gamma, 'R', G.R, 'p0', in.p0, 'T0', in.T0, 'pa', pa, 'Ta', 300, 'wall_x', N.x, 'wall_r', N.r, 'Re', N.Re, 'u_e', N.u_e, ...
    'n_flow', n_flow, 'n_frames', 8);
switch lower(res)
    case 'preview',  cfg.nres = 8;   cfg.nres_in = 18;  cfg.x_uni = 14;  cfg.Lx = 26;  cfg.Lr = 8;   cfg.r_uni = 2.5;
    case 'draft',    cfg.nres = 12;  cfg.nres_in = 27;  cfg.x_uni = 14;  cfg.Lx = 30;  cfg.Lr = 9;   cfg.r_uni = 2.5;
    case 'standard', cfg.nres = 16;  cfg.nres_in = 32;  cfg.x_uni = 22;  cfg.Lx = 45;  cfg.Lr = 12;  cfg.r_uni = 3;
    otherwise,       cfg.nres = 24;  cfg.nres_in = 40;  cfg.x_uni = 22;  cfg.Lx = 45;  cfg.Lr = 12;  cfg.r_uni = 3;
end
end
