% Regression check: the MATLAB solver must reproduce the Python prototype (same scheme) after 150 steps.
g = 1.2; R = 350; T0 = 3000; Me = 3; pe_pa = 1.5; pa = 101325; Ta = 300; Re = 0.01;
Te = T0/(1+(g-1)/2*Me^2); ue = Me*sqrt(g*R*Te); rhoe = pe_pa*pa/(R*Te);
cfg = struct('gamma',g,'R',R,'rho_e',rhoe,'u_e',ue,'p_e',pe_pa*pa,'Re',Re,'theta_e',0.05,'pa',pa,'Ta',Ta, ...
    'nres',6,'Lx',8,'Lr',3,'n_flow',100,'n_frames',2,'max_steps',150,'sponge',0);
S = jet.plume_solve(cfg);
ref = readmatrix('xcheck_py.csv');
mine = zeros(size(ref));
for k = 1:4, A = double(S.W(:,:,k)).'; mine(:,k) = A(:); end
err = max(abs(mine - ref)./max(abs(ref), 1e-9*max(abs(ref))), [], 1);
fprintf('t = %.9e (python 2.470789076e-05)\n', S.t);
fprintf('max relative difference per variable (rho,u,v,p): %.2e %.2e %.2e %.2e\n', err);
fprintf('XCHECK %s\n', ternary(all(err < 1e-4), 'PASS', 'FAIL'));
function s = ternary(c, a, b), if c, s = a; else, s = b; end, end
