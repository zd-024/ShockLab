% THROAT_STUDY  Throat mass-flow error vs grid resolution (trimmed domain, short runs). Writes throat_study_log.txt.
clear; close all; clc;
diary off; if exist('throat_study_log.txt','file'), delete('throat_study_log.txt'); end, diary('throat_study_log.txt'); diary on
in = struct('gas','Hot products, kerosene/O2 (generic)','p0',7.2e6,'pa',50e3,'F',1e4,'eps','optimal','type','bell','alpha',8);
G = jet.gas_library(in.gas);  in.T0 = G.T0_default;  N = jet.size_nozzle(in);
fprintf('Throat mass flow vs resolution (sizer mdot %.3f kg/s, Rt/Re = %.3f)\n  nres  cells/Rt   mdot   error\n', N.mdot, N.Rt/N.Re);
for nres = [16 20 24 28 32 40 48]   % requested; nozzle_solve snaps each to a throat-aligned value
    cfg = struct('gamma',G.gamma,'R',G.R,'p0',N.in.p0,'T0',in.T0,'pa',50e3,'Ta',300,'wall_x',N.x,'wall_r',N.r,'Re',N.Re,'u_e',N.u_e, ...
        'nres',nres,'x_uni',3,'r_uni',1.6,'Lx',5,'Lr',3,'n_flow',3,'n_frames',1);
    tic; S = jet.nozzle_solve(cfg);  nres = S.cfg.nres;  Fh = S.Fhist;  m = max(1, size(Fh,1)-200):size(Fh,1);
    md = mean(Fh(m,4));
    fprintf('  %3d   %5.1f    %.3f  %+.1f%%   (%.0f s)\n', nres, nres*N.Rt/N.Re, md, 100*(md/N.mdot-1), toc);
end
fprintf('THROAT STUDY DONE\n'); diary off
