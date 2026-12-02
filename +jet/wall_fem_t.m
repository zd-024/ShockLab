function F = wall_fem_t(x, r, tq, HG, TAW, HC, TC, opt)
%WALL_FEM_T  Transient 2-D finite-element conduction in the wall with time-varying thermal boundary conditions.
%   F = jet.wall_fem_t(x, r, tq, HG, TAW, HC, TC, opt)
%   x, r: wall contour (m, nN points);  tq: times (s, nt);  HG, TAW: gas-side coefficient and recovery temperature (nN x nt);
%   HC, TC: coolant-side coefficient and coolant temperature (nN x nt).  Same bilinear-quadrilateral model and backward Euler
%   time stepping as jet.wall_fem, but the convective edge matrices are rebuilt at every step from the CFD-derived loads.
%   opt: k_w, rho_w, cp_w, t_w, n_s (80), n_y (10), T0 (300 K).
d = struct('k_w', 300, 'rho_w', 8900, 'cp_w', 385, 't_w', 1e-3, 'n_s', 80, 'n_y', 10, 'T0', 300);
if nargin < 8, opt = struct(); end
for f = fieldnames(d)', if ~isfield(opt, f{1}) || isempty(opt.(f{1})), opt.(f{1}) = d.(f{1}); end, end
ns = opt.n_s;  ny = opt.n_y;  nt = numel(tq);  x = x(:);  r = r(:);
sarc = [0; cumsum(hypot(diff(x), diff(r)))];  [sarc, iu] = unique(sarc);  x = x(iu);  r = r(iu);
HG = HG(iu,:);  TAW = TAW(iu,:);  HC = HC(iu,:);  TC = TC(iu,:);
sq = linspace(0, sarc(end), ns+1).';  yq = linspace(0, opt.t_w, ny+1).';
xs = interp1(sarc, x, sq);  rs = interp1(sarc, r, sq);
hg = interp1(sarc, HG, sq);  Taw = interp1(sarc, TAW, sq);  hc = interp1(sarc, HC, sq);  Tc = interp1(sarc, TC, sq);
nn = (ns+1)*(ny+1);  id = @(i, j) (j-1)*(ny+1) + i;
ke0 = @(a, b) opt.k_w*( b/(6*a)*[2 -2 -1 1; -2 2 1 -1; -1 1 2 -2; 1 -1 -2 2] + a/(6*b)*[2 1 -1 -2; 1 2 -2 -1; -1 -2 2 1; -2 -1 1 2] );
me0 = @(a, b) opt.rho_w*opt.cp_w*a*b/36*[4 2 1 2; 2 4 2 1; 1 2 4 2; 2 1 2 4];
I = zeros(16*ns*ny, 1);  J = I;  Vk = I;  Vc = I;  n = 0;  b = opt.t_w/ny;
for j = 1:ns
    a = sq(j+1) - sq(j);  Ke = ke0(a, b);  Me = me0(a, b);
    for i = 1:ny
        nd = [id(i, j), id(i, j+1), id(i+1, j+1), id(i+1, j)];
        for p = 1:4, for q = 1:4, n = n + 1;  I(n) = nd(p);  J(n) = nd(q);  Vk(n) = Ke(p, q);  Vc(n) = Me(p, q); end, end
    end
end
K0 = sparse(I(1:n), J(1:n), Vk(1:n), nn, nn);  C = sparse(I(1:n), J(1:n), Vc(1:n), nn, nn);
a = diff(sq);  jj = (1:ns).';
nh1 = (jj-1)*(ny+1) + 1;  nh2 = jj*(ny+1) + 1;                  % hot-face edge nodes
nc1 = (jj-1)*(ny+1) + ny+1;  nc2 = jj*(ny+1) + ny+1;            % coolant-face edge nodes
Tn = opt.T0*ones(nn, 1);  T = zeros(ny+1, ns+1, nt, 'single');  T(:, :, 1) = reshape(Tn, ny+1, ns+1);
qh = zeros(ns+1, nt);  qh(:, 1) = hg(:, 1).*(Taw(:, 1) - opt.T0);
for k = 2:nt
    dt = tq(k) - tq(k-1);
    hh = 0.5*(hg(1:end-1, k) + hg(2:end, k));  Th = 0.5*(Taw(1:end-1, k) + Taw(2:end, k));
    hcc = 0.5*(hc(1:end-1, k) + hc(2:end, k));  Tcc = 0.5*(Tc(1:end-1, k) + Tc(2:end, k));
    w1 = hh.*a/6;  w2 = hcc.*a/6;
    Ii = [nh1; nh1; nh2; nh2; nc1; nc1; nc2; nc2];  Jj = [nh1; nh2; nh1; nh2; nc1; nc2; nc1; nc2];
    Vv = [2*w1; w1; w1; 2*w1; 2*w2; w2; w2; 2*w2];
    f = accumarray([nh1; nh2; nc1; nc2], [hh.*Th.*a/2; hh.*Th.*a/2; hcc.*Tcc.*a/2; hcc.*Tcc.*a/2], [nn 1]);
    Kc = sparse(Ii, Jj, Vv, nn, nn);
    Tn = (C/dt + K0 + Kc)\(C*Tn/dt + f);
    Tm = reshape(Tn, ny+1, ns+1);  T(:, :, k) = Tm;
    qh(:, k) = hg(:, k).*(Taw(:, k) - Tm(1, :).');
end
Tm = squeeze(max(max(T, [], 1), [], 2)).';
F = struct('s', sq, 'y', yq, 'x', xs, 'r', rs, 't', tq(:).', 'T', T, 'Tss', reshape(Tn, ny+1, ns+1), 'Tmax', double(Tm), 'Tmax_ss', max(Tn), ...
    'q_hot_t', qh, 'h_g', hg, 'T_aw', Taw, 'h_c', hc, 'T_cool', Tc, 'opt', opt);
end
