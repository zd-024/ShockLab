% REFINE_STUDY  Localised interior refinement: throat mass flow and exit-plane thrust vs interior resolution (trimmed domain).
%   Runs to 3.5 ms so the chamber has filled (shorter runs are still in the start-up transient). Plume resolution stays at nres 12; nres_in is the number of cells per exit radius inside the nozzle. Log: refine_study_log.txt
clear; close all; clc;
diary off; if exist('refine_study_log.txt','file'), delete('refine_study_log.txt'); end, diary('refine_study_log.txt'); diary on
in = struct('gas','Hot products, kerosene/O2 (generic)','p0',7.2e6,'pa',50e3,'F',1e4,'eps','optimal','type','bell','alpha',8);
G = jet.gas_library(in.gas);  in.T0 = G.T0_default;  N = jet.size_nozzle(in);
Fan = N.mdot*N.u_e + (N.p_e - 50e3)*N.Ae;
fprintf('Interior refinement study (sizer mdot %.3f kg/s, analytic thrust %.0f N, plume nres 12)\n  nres_in  cells/Rt  grid          mdot   Cd     thrust  vs analytic   time\n', N.mdot, Fan);
for nin = [0 24 32 40 48]
    cfg = struct('gamma',G.gamma,'R',G.R,'p0',N.in.p0,'T0',in.T0,'pa',50e3,'Ta',300,'wall_x',N.x,'wall_r',N.r,'Re',N.Re,'u_e',N.u_e, ...
        'nres',12,'nres_in',nin,'x_uni',3,'r_uni',1.8,'Lx',5,'Lr',3,'t_end',3.5e-3,'n_frames',1);   % 3.5 ms: chamber filled, throat flow steady
    tic; S = jet.nozzle_solve(cfg);  Fh = S.Fhist;  m = max(1, size(Fh,1)-200):size(Fh,1);
    md = mean(Fh(m,4));  F = mean(Fh(m,2));  ni = max(S.cfg.nres_in, S.cfg.nres);
    fprintf('  %5d    %5.1f    %4dx%-4d  %6.3f  %.3f  %6.0f  %+6.1f %%     %.0f s\n', ni, ni*N.Rt/N.Re, numel(S.x), numel(S.r), md, md/N.mdot, F, 100*(F/Fan-1), toc);
end
fprintf('REFINE STUDY DONE\n'); diary off
