function E = cfd_wall_state(S, W, N, Tw)
%CFD_WALL_STATE  Gas-side heat-transfer boundary data taken from a CFD state (steady plume or one start-up frame).
%   E = jet.cfd_wall_state(S, W, N)   S from jet.nozzle_solve, W one state (nx x nr x 4, default S.W), N from jet.size_nozzle.
%   At each wall station of the nozzle contour the edge state (p, T, speed) is sampled a few cells inside the flow.  The edge
%   recovery temperature and the Bartz-form coefficient with the LOCAL mass flux G = rho*u in place of the 1-D value are
%       T_aw = T_e + Pr^(1/3) u_e^2/(2 c_p),     h_g = 0.026 mu^0.2 c_p Pr^-0.6 G^0.8 / D_t^0.2 (D_t/R_c)^0.1 sigma .
%   Fields: x, r (m, N.x grid), hg [W/m2K], Taw [K], p_e, T_e, u_e, M_e.
if nargin < 2 || isempty(W), W = S.W; end
if nargin < 4, Tw = 700; end
c = S.cfg;  g = c.gamma;  R = c.R;  cp = g*R/(g-1);  W = double(W);
rho = max(W(:,:,1), 1e-6);  u = W(:,:,2);  v = W(:,:,3);  p = max(W(:,:,4), 1);
Tg = p./(rho*R);  sp = hypot(u, v);  Mg = sp./sqrt(g*R*Tg);
Re = N.Re;  xq = (N.x(:) - N.x(end))/Re;  rq = N.r(:)/Re;
nb = c.nres;  if isfield(c, 'nres_in') && c.nres_in > c.nres, nb = c.nres_in; end
rq = rq - 2.5/nb;                                           % edge sample point, inside the flow
rq = max(rq, 0);
pe = smp(S, p, xq, rq);  Te = smp(S, Tg, xq, rq);  ue = smp(S, sp, xq, rq);  rhoe = smp(S, rho, xq, rq);  Me = smp(S, Mg, xq, rq);
Pr = 4*g/(9*g-5);  rec = Pr^(1/3);
T0l = Te + ue.^2/(2*cp);  Taw = min(Te + rec*ue.^2/(2*cp), 1.02*N.in.T0);
mu = 1.184e-7*sqrt(N.gas.MW)*T0l.^0.6;
Dt = 2*N.Rt;  Rcurv = 1.5*N.Rt;  Tst = T0l./Te;
sig = 1./((0.5*Tw./T0l.*Tst + 0.5).^0.68 .* Tst.^0.12);
hg = (0.026/Dt^0.2)*(mu.^0.2*cp/Pr^0.6).*(rhoe.*ue).^0.8*(Dt/Rcurv)^0.1.*sig;
k = 9;  sm = @(v) movmean(v, k, 'Endpoints', 'shrink');
E = struct('x', N.x(:), 'r', N.r(:), 'hg', sm(hg), 'Taw', sm(Taw), 'p_e', pe, 'T_e', Te, 'u_e', ue, 'M_e', Me);
end

function v = smp(S, F, xq, rq)
Gi = griddedInterpolant({S.x(:), S.r(:)}, F, 'linear', 'nearest');
v = Gi(xq, rq);
end
