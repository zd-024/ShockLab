% ANALYZE_CASES  Re-analyse the saved production cases (nozzle_case_*kPa.mat) with the current shock detector. Log: analyze_cases_log.txt
clear; close all; clc;
diary off; if exist('analyze_cases_log.txt','file'), delete('analyze_cases_log.txt'); end, diary('analyze_cases_log.txt'); diary on
for f = {'nozzle_case_30kPa.mat', 'nozzle_case_101kPa.mat'}
    L = load(f{1});  S = L.S;  N = L.N;  pa = S.cfg.pa;
    V = jet.plume_view(S, N, pa);  A = jet.analyze_shocks(V);
    fprintf('%s: pa %.1f kPa, design pe/pa %.2f\n', f{1}, pa/1e3, N.p_e/pa);
    fprintf('  expansion foci (x/Re): %s\n  spacings: %s   mean %.2f   Prandtl-Pack %.2f (%+.0f %%)\n', mat2str(round(A.cells.x(:)',2)), mat2str(round(A.cells.spacing(:)',2)), A.cells.mean_spacing, A.ref.L_cell/N.Re, 100*(A.cells.mean_spacing/(A.ref.L_cell/N.Re) - 1));
    Fh = S.Fhist;  ix = round(linspace(1, size(Fh,1), 8));
    fprintf('  mass-flow history  t[ms]  inlet  throat  exit [kg/s]  (sizer %.3f)\n', N.mdot);
    for q = ix, fprintf('                     %7.2f  %6.3f  %6.3f  %6.3f\n', Fh(q,1)*1e3, Fh(q,3), Fh(q,4), Fh(q,6)); end
    fprintf('  Mach disk: %.2f R_e   min p0 recovery %.3f\n', A.mach_disk, min(A.recovery.p0_ratio));
end
fprintf('ANALYZE CASES DONE\n'); diary off
