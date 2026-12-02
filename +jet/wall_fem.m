function F = wall_fem(H, opt)
%WALL_FEM  Transient 2-D finite-element conduction in the nozzle wall (bilinear quadrilateral elements).
%   F = jet.wall_fem(H, opt)    H from jet.nozzle_heat (gas-side h_g and recovery temperature T_aw, coolant-side h_c and T_coolant).
%   The wall is meshed in the unrolled (s, y) plane: s = arc length along the contour, y = depth through the wall (y = 0 hot face).
%   Element matrices of the 4-node rectangle (conductivity K, consistent capacity C) are assembled into sparse global matrices;
%   convective edges (hot face and coolant face) add h*L/6*[2 1;1 2] to K and h*T*L/2 to the load.  Backward Euler in time.
%   opt: k_w [W/mK], rho_w [kg/m3], cp_w [J/kgK], t_w [m], t_end [s], n_s (80), n_y (10), n_t (40), T0 (initial wall temperature, 300 K)
%   F fields: s, y, x, r (contour at the mesh stations), t (n_t+1 times), T (n_y+1 x n_s+1 x n_t+1, K), Tss (steady state), Tmax(t), Tmax_ss, q_hot (W/m2 along s)
d = struct('k_w', 300, 'rho_w', 8900, 'cp_w', 385, 't_w', 1e-3, 't_end', 10, 'n_s', 80, 'n_y', 10, 'n_t', 40, 'T0', 300);
if nargin < 2, opt = struct(); end
for f = fieldnames(d)', if ~isfield(opt, f{1}) || isempty(opt.(f{1})), opt.(f{1}) = d.(f{1}); end, end
ns = opt.n_s;  ny = opt.n_y;  nt = opt.n_t;
x = H.x(:);  r = H.r(:);  sarc = [0; cumsum(hypot(diff(x), diff(r)))];
[sarc, iu] = unique(sarc);  x = x(iu);  r = r(iu);  H.h_g = H.h_g(iu);  H.T_aw = H.T_aw(iu);  H.h_c = H.h_c(iu);  H.T_coolant = H.T_coolant(iu);  H.q = H.q(iu);
sq = linspace(0, sarc(end), ns+1).';                         % mesh stations along the wall
itp = @(v) interp1(sarc, v(:), sq, 'linear');
xs = itp(x);  rs = itp(r);  hg = itp(H.h_g);  Taw = itp(H.T_aw);  hc = itp(H.h_c);  Tc = itp(H.T_coolant);
yq = linspace(0, opt.t_w, ny+1).';
nn = (ns+1)*(ny+1);  id = @(i, j) (j-1)*(ny+1) + i;           % node numbering: i = depth index, j = station index
K = sparse(nn, nn);  C = sparse(nn, nn);  f = zeros(nn, 1);
ke0 = @(a, b) opt.k_w*( b/(6*a)*[2 -2 -1 1; -2 2 1 -1; -1 1 2 -2; 1 -1 -2 2] + a/(6*b)*[2 1 -1 -2; 1 2 -2 -1; -1 -2 2 1; -2 -1 1 2] );
me0 = @(a, b) opt.rho_w*opt.cp_w*a*b/36*[4 2 1 2; 2 4 2 1; 1 2 4 2; 2 1 2 4];
I = zeros(16*ns*ny, 1);  J = I;  Vk = I;  Vc = I;  n = 0;
b = opt.t_w/ny;
for j = 1:ns
    a = sq(j+1) - sq(j);  Ke = ke0(a, b);  Me = me0(a, b);
    for i = 1:ny
        nd = [id(i, j), id(i, j+1), id(i+1, j+1), id(i+1, j)];   % counter-clockwise
        for p = 1:4, for q = 1:4, n = n + 1;  I(n) = nd(p);  J(n) = nd(q);  Vk(n) = Ke(p, q);  Vc(n) = Me(p, q); end, end
    end
end
K = sparse(I(1:n), J(1:n), Vk(1:n), nn, nn);  C = sparse(I(1:n), J(1:n), Vc(1:n), nn, nn);
% convective edges: hot face (i = 1) and coolant face (i = ny+1)
for j = 1:ns
    a = sq(j+1) - sq(j);
    for face = 1:2
        if face == 1, i = 1;   h = 0.5*(hg(j) + hg(j+1));  Tf = 0.5*(Taw(j) + Taw(j+1));
        else,         i = ny+1; h = 0.5*(hc(j) + hc(j+1));  Tf = 0.5*(Tc(j) + Tc(j+1)); end
        nd = [id(i, j), id(i, j+1)];
        K(nd, nd) = K(nd, nd) + h*a/6*[2 1; 1 2];  %#ok<SPRIX>
        f(nd) = f(nd) + h*Tf*a/2*[1; 1];
    end
end
% steady state, then backward Euler in time (constant step, one factorisation)
Tss = K\f;
t = linspace(0, opt.t_end, nt+1);  dt = t(2) - t(1);
A = C/dt + K;  [Lf, Uf, Pf, Qf] = lu(A);
T = zeros(ny+1, ns+1, nt+1);  Tn = opt.T0*ones(nn, 1);  if isfield(opt, 'Tinit') && ~isempty(opt.Tinit), Tn = opt.Tinit(:);  end,  T(:, :, 1) = reshape(Tn, ny+1, ns+1);
for k = 1:nt
    rhs = C*Tn/dt + f;  Tn = Qf*(Uf\(Lf\(Pf*rhs)));  T(:, :, k+1) = reshape(Tn, ny+1, ns+1);
end
Tm = squeeze(max(max(T, [], 1), [], 2)).';
F = struct('s', sq, 'y', yq, 'x', xs, 'r', rs, 't', t, 'T', single(T), 'Tss', reshape(Tss, ny+1, ns+1), 'Tmax', Tm, 'Tmax_ss', max(Tss), ...
    'q_hot', itp(H.q), 'h_g', hg, 'T_aw', Taw, 'h_c', hc, 'T_cool', Tc, 'opt', opt);
end
