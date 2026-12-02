function V = plume_view(S, N, pa)
%PLUME_VIEW  Plume part (0 <= x <= x_uni, r <= r_uni) of a nozzle_solve result on a UNIFORM grid (spacing R_e/nres), packaged for
%   jet.analyze_shocks.  The solver grid may be locally refined, so the fields are interpolated (linear) onto the uniform grid.
%   V = jet.plume_view(S, N, pa)   pa = ambient pressure of the state S.W [Pa]
c = S.cfg;  d = 1/c.nres;
xq = (d/2:d:c.x_uni).';  rq = (d/2:d:c.r_uni);
W = double(S.W);  Wq = zeros(numel(xq), numel(rq), 4);
for k = 1:4
    F = griddedInterpolant({S.x(:), S.r(:)}, W(:,:,k), 'linear', 'nearest');
    Wq(:,:,k) = F({xq, rq});
end
cv = struct('gamma', c.gamma, 'R', c.R, 'Re', c.Re, 'p_e', N.p_e, 'rho_e', N.rho_e, 'u_e', N.u_e, 'pa0', pa, 'nres', c.nres, ...
    'Lx', c.x_uni, 'Lr', c.r_uni, 'sponge', 0, 'theta_e', N.theta_e);
V = struct('cfg', cv, 'x', xq, 'r', rq, 'dx', d*c.Re, 'dr', d*c.Re, 'W', single(Wq));
end
