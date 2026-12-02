% RUN_NOZZLE_CASES  Production runs of the full nozzle + plume solver (chamber to far field), design 50 kPa nozzle.
clear; close all; clc;
diary off; if exist('nozzle_cases_log.txt','file'), delete('nozzle_cases_log.txt'); end, diary('nozzle_cases_log.txt'); diary on
in = struct('gas','Hot products, kerosene/O2 (generic)','p0',7.2e6,'pa',50e3,'F',1e4,'eps','optimal','type','bell','alpha',8);
G = jet.gas_library(in.gas);  in.T0 = G.T0_default;  N = jet.size_nozzle(in);
fprintf('NOZZLE: Me %.3f eps %.2f At %.1f cm2 Rt %.2f mm Re %.2f mm  mdot %.3f kg/s  design F %.0f N  ue %.0f m/s\n', N.M_e, N.eps, N.At*1e4, N.Rt*1e3, N.Re*1e3, N.mdot, N.F, N.u_e);
cases = [30e3 101325];
for k = 1:numel(cases)
    pa = cases(k);
    cfg = struct('gamma',G.gamma,'R',G.R,'p0',N.in.p0,'T0',in.T0,'pa',pa,'Ta',300,'wall_x',N.x,'wall_r',N.r,'Re',N.Re,'u_e',N.u_e, ...
        'nres',16,'nres_in',32,'x_uni',22,'r_uni',3,'Lx',45,'Lr',12,'n_flow',6,'n_frames',8);
    fprintf('\n--- case %d: pa %.0f kPa (design exit p_e/p_a = %.2f) ---\n', k, pa/1e3, N.p_e/pa);
    tic; S = jet.nozzle_solve(cfg, @prog);
    fprintf('grid %d x %d (%.0f cells; plume %g, nozzle interior %g cells per exit radius), %d steps, %.0f s\n', numel(S.x), numel(S.r), numel(S.x)*numel(S.r), S.cfg.nres, max(S.cfg.nres, S.cfg.nres_in), S.steps, toc);
    fprintf('domain: x from %.1f to %.1f R_e (exit at 0), r to %.1f R_e (%.0f x the exit radius)\n', S.xf(1), S.xf(end), S.rf(end), S.rf(end));
    Fh = S.Fhist;  m = max(1, size(Fh,1)-300):size(Fh,1);
    Fth = 0; pexit = 0;
    Fth = N.mdot*N.u_e + (N.p_e - pa)*N.Ae;
    fprintf('mass flow [kg/s]: inlet %.3f, throat %.3f, exit %.3f (sizer %.3f; station spread %.1f %%: mass conservation check)\n', mean(Fh(m,3)), mean(Fh(m,4)), mean(Fh(m,6)), N.mdot, 100*(max(mean(Fh(m,[3 4 6]))) - min(mean(Fh(m,[3 4 6]))))/N.mdot);
    fprintf('exit-plane thrust %.0f N (analytic %.0f N, %+.1f %%);  discharge coefficient (CFD / sizer mass flow) %.3f\n', mean(Fh(m,2)), Fth, 100*(mean(Fh(m,2))/Fth - 1), mean(Fh(m,4))/N.mdot);
    Fm = mean(Fh(m,2));  mdm = mean(Fh(m,4));  pcm = mean(Fh(m,5));
    fprintf('CFD performance (steady): thrust %.0f lbf (%.0f N), chamber pressure %.1f psi, mdot %.2f lb/s, Isp %.1f s  [sizer: %.0f lbf, %.1f psi, %.2f lb/s, %.1f s]\n', ...
        Fm*0.2248089, Fm, pcm/6894.757, mdm*2.204623, Fm/(mdm*9.80665), Fth*0.2248089, N.in.p0/6894.757, N.mdot*2.204623, Fth/(N.mdot*9.80665));
    W = double(S.W);  Mach = hypot(W(:,:,2), W(:,:,3))./sqrt(G.gamma*W(:,:,4)./W(:,:,1));
    farm = repmat(S.r > 8.5, numel(S.x), 1) & repmat(S.x(:) > -3 & S.x(:) < 30, 1, numel(S.r));
    P4 = W(:,:,4);  fprintf('far-field check (r > 8.5 R_e, -3 < x < 30): mean p/pa %.4f, max |p/pa-1| %.4f, max Mach %.3f\n', mean(P4(farm))/pa, max(abs(P4(farm)/pa - 1)), max(Mach(farm)));
    fprintf('outer boundary rows (r = %.1f R_e): max |p/pa-1| %.4f\n', S.r(end), max(abs(W(:,end,4)/pa - 1), [], 'all'));
    T = jet.nozzle_profiles(S, N, sprintf('nozzle_profiles_%dkPa.png', round(pa/1e3)));
    ix = [1 round(numel(T.x_over_Re)*[0.2 0.35 0.5 0.7 0.9]) numel(T.x_over_Re)];
    fprintf('inside the nozzle (solver vs quasi-1-D):  x/Re   A/At   M_sol  M_1D   p/p0_sol  p/p0_1D\n');
    for q = ix, fprintf('                                         %6.2f %6.2f %6.2f %6.2f %9.4f %9.4f\n', T.x_over_Re(q), T.A_over_At(q), T.M_solver(q), T.M_1D(q), T.p_over_p0_solver(q), T.p_over_p0_1D(q)); end
    V = jet.plume_view(S, N, pa);  A = jet.analyze_shocks(V);
    fprintf('plume: expansion foci (x/Re) %s   mean cell spacing %.2f   Prandtl-Pack %.2f   Mach disk %.2f   p0 recovery min %.3f\n', mat2str(round(A.cells.x(:)',2)), A.cells.mean_spacing, A.ref.L_cell/N.Re, A.mach_disk, min(A.recovery.p0_ratio));
    jet.render_nozzle(S, N, sprintf('nozzle_mach_%dkPa.png', round(pa/1e3)), struct('field','mach','title',sprintf('Mach number: p_a = %.0f kPa (design p_e/p_a = %.2f)', pa/1e3, N.p_e/pa)));
    jet.render_nozzle(S, N, sprintf('nozzle_schlieren_%dkPa.png', round(pa/1e3)), struct('field','schlieren','title',sprintf('Numerical schlieren: p_a = %.0f kPa', pa/1e3)));
    jet.render_nozzle(S, N, sprintf('nozzle_mesh_%dkPa.png', round(pa/1e3)), struct('field','mesh','title','Computational mesh: refined nozzle interior, coarser plume'));
    jet.render_nozzle(S, N, sprintf('nozzle_pressure_%dkPa.png', round(pa/1e3)), struct('field','pressure','title',sprintf('Pressure: p_a = %.0f kPa', pa/1e3)));
    save(sprintf('nozzle_case_%dkPa.mat', round(pa/1e3)), 'S', 'N', 'T', 'A', '-v7.3');
end
fprintf('\nNOZZLE CASES DONE\n'); diary off
function stop = prog(f, t, W) %#ok<INUSD>
persistent last
if isempty(last) || f < 0.01, last = -1; end
if floor(f*10) > last, last = floor(f*10); fprintf('  %3.0f %%\n', 100*f); end
stop = false;
end
