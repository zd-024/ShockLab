function S = nozzle_solve(cfg, progress)
%NOZZLE_SOLVE  2-D axisymmetric Euler solution of the flow INSIDE the nozzle and in the plume, in one domain.
%   S = jet.nozzle_solve(cfg, progress)
%   The nozzle wall is an immersed solid (ghost-cell, free-slip) built from the contour that jet.size_nozzle returns, so the
%   chamber, convergent section, throat, divergent section, exit lip and exhaust plume are all computed together.
%   Inflow at the chamber end is a stagnation-condition (p0, T0) subsonic inlet.  The grid is uniform (Re/nres) around the
%   nozzle and the plume, then stretches geometrically toward the far field so the outer boundaries sit many exit radii away;
%   a sponge layer over the outer part of the stretched zone keeps the boundaries truly ambient.
%   cfg fields
%     gamma, R, p0, T0         hot-gas properties and chamber stagnation state (p0 may be replaced by p0_fun(t))
%     pa, Ta                   ambient pressure (value or function of t) and temperature
%     wall_x, wall_r, Re       contour [m] from chamber to exit (exit is the last point), exit radius [m]
%     u_e                      exit velocity [m/s], used for time scales only
%     nres (cells per exit radius, 16), Lchamber (extra straight chamber length [Re], 1.0)
%     x_uni (uniform zone length past the exit [Re], 22), r_uni (uniform radial extent [Re], 3), Lx (total, 45), Lr (total, 12)
%     nres_in (0): cells per exit radius INSIDE the nozzle (chamber to ref_x_end past the exit, r up to ref_r_max); > nres refines
%       the interior locally and keeps the plume at nres;  ref_x_end (0.6), ref_r_max (1.5), ref_grow (1.12 cell-size growth in the transition)
%     stretch (1.04), sponge_frac (0.4), coflow (0.05 of ambient sound speed), t_ramp (2e-4 s), n_flow, t_end, n_frames, cfl
%   Outputs: S.x, S.r (cell centres, in Re), S.W (rho,u,v,p), S.solid, S.Fhist = [t F_exit mdot_in mdot_throat p_chamber mdot_exit]
if nargin < 2, progress = []; end
c = ndefaults(cfg);
g = c.gamma;  R = c.R;  cp = g*R/(g-1);  NG = 2;  Re = c.Re;
% ---------------------------------------------------------------------------------------------- geometry (units of Re, exit at 0)
xw = (c.wall_x(:).' - c.wall_x(end))/Re;  rw = c.wall_r(:).'/Re;
[xw, iu] = unique(xw);  rw = rw(iu);
Rc = rw(1);  [Rt, ith] = min(rw);  xth = xw(ith);
% The staircase wall quantises the throat radius to whole cells (error up to half a cell in radius, twice that in flow area).
% Snap the resolution to the nearest integer nres (within +-3) for which the throat radius is closest to a whole number of cells.
% Localised refinement: nres_in > nres makes the nozzle interior (chamber to just past the exit, r up to ref_r_max) finer than the plume.
nin = c.nres_in;  if nin <= c.nres, nin = 0; end                      % 0 = no refinement (uniform near-field grid)
nbase = c.nres;  if nin > 0, nbase = nin; end
if c.snap_throat
    cand = max(4, round(nbase) + (-3:3));  frac = abs(cand*Rt - round(cand*Rt));
    [~, kq] = min(frac + 1e-3*abs(cand - nbase));  nbase = cand(kq);
    if nin > 0, c.nres_in = nbase; else, c.nres = nbase; end
end
x_in = xw(1) - c.Lchamber;
dxf = 1/nbase;  dxu = 1/c.nres;  tw = 5.5*dxf;
rinf = @(x) interp1([x_in-1, xw], [Rc, rw], x, 'linear', Inf);          % inner wall radius; Inf where there is no wall
if nin > 0, xfine = c.ref_x_end;  rfine = max(c.ref_r_max, rw(end) + tw + 0.2); else, xfine = x_in;  rfine = 0; end
xfa = axis_faces(x_in, xfine, dxf, dxu, c.ref_grow, c.x_uni, c.Lx, c.stretch);
rfa = axis_faces(0, rfine, dxf, dxu, c.ref_grow, c.r_uni, c.Lr, c.stretch);
nx = numel(xfa)-1;  nr = numel(rfa)-1;
xcR = (xfa(1:end-1) + xfa(2:end))/2;  rcR = (rfa(1:end-1) + rfa(2:end))/2;          % centres in Re
xc = xcR(:)*Re;  rc = rcR*Re;  xf = xfa*Re;  rf = rfa*Re;                           % metres (xc column, rc row)
dxv = diff(xf(:));  drv = diff(rf);
[XC, RC] = ndgrid(xcR, rcR);
RIN = rinf(XC) + c.wall_offset;  solid = RC > RIN & RC <= RIN + tw;
ghost = solid & conv2(double(~solid), ones(5), 'same') > 0;
deep = solid & ~ghost;
[gi, gj] = find(ghost);  nG = numel(gi);
% nearest wall-surface point, image point and bilinear interpolation stencil for every ghost cell
xs = linspace(x_in - 0.25, 0, 8000);
wo = c.wall_offset;
Pb = [xs, xs, zeros(1,300); rinf(xs) + wo, rinf(xs) + wo + tw, linspace(rinf(0) + wo, rinf(0) + wo + tw, 300)];
Pg = [XC(ghost), RC(ghost)];
Dm = (Pg(:,1) - Pb(1,:)).^2 + (Pg(:,2) - Pb(2,:)).^2;
[dmin, kb] = min(Dm, [], 2);  dmin = sqrt(dmin);  Qb = Pb(:, kb).';
nrm = (Qb - Pg)./max(dmin, 1e-9);  Pim = 2*Qb - Pg;
fi = interp1(xcR, 1:nx, Pim(:,1), 'linear', 'extrap');  fj = interp1(rcR, 1:nr, Pim(:,2), 'linear', 'extrap');
i0 = min(max(floor(fi), 1), nx-1);  j0 = min(max(floor(fj), 1), nr-1);
ax = min(max(fi - i0, 0), 1);  ay = min(max(fj - j0, 0), 1);
sz = [nx + 2*NG, nr + 2*NG];
Ii = [i0, i0+1, i0, i0+1];  Jj = [j0, j0, j0+1, j0+1];
Ww = [(1-ax).*(1-ay), ax.*(1-ay), (1-ax).*ay, ax.*ay];
fl = ~solid;  ok = reshape(fl(sub2ind([nx nr], Ii(:), Jj(:))), size(Ii));
Ww = Ww.*ok;  sw = sum(Ww, 2);
bad = sw < 1e-9;
if any(bad)                                                           % fall back to the nearest fluid cell
    [fi_, fj_] = find(fl);  for q = find(bad).'
        [~, m] = min((XC(sub2ind([nx nr], fi_, fj_)) - Pim(q,1)).^2 + (RC(sub2ind([nx nr], fi_, fj_)) - Pim(q,2)).^2);
        Ii(q,:) = fi_(m);  Jj(q,:) = fj_(m);  Ww(q,:) = [1 0 0 0];  sw(q) = 1;
    end
end
Ww = Ww./sw;
Lg = sub2ind(sz, Ii + NG, Jj + NG);  Gl = sub2ind(sz, gi + NG, gj + NG);  nxg = nrm(:,1);  nrg = nrm(:,2);
[di, dj] = find(deep);  dl = sub2ind(sz, di + NG, dj + NG);
solP = false(sz);  solP(NG+1:NG+nx, NG+1:NG+nr) = solid;  solP(1:NG, NG + find(any(solid(1:2,:), 1))) = true;   % padded solid mask for wall fluxes
% ---------------------------------------------------------------------------------------------- state and boundary data
ix = NG+1:NG+nx;  jx = NG+1:NG+nr;
pa0 = pa_of(0);  Ta = c.Ta;  rho_a = pa0/(R*Ta);  ucf = c.coflow*sqrt(g*R*Ta);
rho = rho_a*ones(sz);  u = ucf*ones(sz);  v = zeros(sz);  p = pa0*ones(sz);
jin = find(rcR < Rc);  jext = find(rcR > Rc + tw);  jwl = setdiff(1:nr, [jin jext]);
% sponge
xs0 = c.x_uni + (1 - c.sponge_frac)*(c.Lx - c.x_uni);  rs0 = c.r_uni + (1 - c.sponge_frac)*(c.Lr - c.r_uni);
fx = max((xcR(:) - xs0)/(c.Lx - xs0), 0);  fr = max((rcR - rs0)/(c.Lr - rs0), 0);
SIG = 2*c.u_e/((c.Lx - xs0)*Re)*(fx.^2 + fr.^2);
% diagnostics stations
iex = find(xcR > 0, 1);  jex = rcR <= 1;  ith2 = find(xcR >= xth, 1);  jth = rcR <= RIN(ith2,1);  wd = 2*pi*rc.*diff(rf);
tflow = (c.x_uni - x_in)*Re/c.u_e;
if isfield(c, 't_end'), tend = c.t_end; else, tend = c.n_flow*tflow; end
t = 0;  n = 0;  tcur = 0;  Fhist = zeros(0, 6);
frames = {};  tframes = [];  next_frame = 0;  dtframe = tend/max(c.n_frames - 1, 1);
S = struct('cfg', c, 'x', xcR, 'r', rcR, 'xf', xfa, 'rf', rfa, 'dxv', dxv/Re, 'drv', drv/Re, 'solid', solid, 'ghost', ghost, ...
    'wall_x', xw, 'wall_r', rw, 'wall_thick', tw, 'Rt', Rt, 'Rc', Rc, 'x_in', x_in, 'x_throat', xth, 'tflow', tflow, 'dx', dxu*Re, 'dr', dxu*Re, 'dx_fine', dxf*Re);
hist = zeros(0, 3);  nextprog = 0;
[rho,u,v,p] = bcs(rho,u,v,p);
tic
while t < tend && n < c.max_steps
    tcur = t;  [rho,u,v,p] = bcs(rho,u,v,p);
    a_ = sqrt(g*p(ix,jx)./rho(ix,jx));
    dt = min(min(c.cfl ./ ((abs(u(ix,jx)) + a_)./dxv + (abs(v(ix,jx)) + a_)./drv)));
    dt = min(dt, tend - t + 1e-15);
    U0 = cons(rho(ix,jx), u(ix,jx), v(ix,jx), p(ix,jx));
    L1 = rhs(rho,u,v,p);
    U1 = cellfun(@(a,b) a + dt*b, U0, L1, 'UniformOutput', false);
    [r1,u1,v1,p1] = prim(U1);  rho(ix,jx) = r1;  u(ix,jx) = u1;  v(ix,jx) = v1;  p(ix,jx) = p1;
    t1 = t + dt;  tcur = t1;  [rho,u,v,p] = bcs(rho,u,v,p);
    L2 = rhs(rho,u,v,p);
    U2 = cellfun(@(a,b,dd) 0.5*(a + b + dt*dd), U0, U1, L2, 'UniformOutput', false);
    [r2,u2,v2,p2] = prim(U2);  rho(ix,jx) = r2;  u(ix,jx) = u2;  v(ix,jx) = v2;  p(ix,jx) = p2;
    t = t1;  n = n + 1;
    pa = pa_of(t);
    Fhist(end+1,:) = [t, sum((rho(NG+iex,NG+find(jex)).*u(NG+iex,NG+find(jex)).^2 + p(NG+iex,NG+find(jex)) - pa).*wd(jex)), ...
        sum(rho(NG+1,NG+jin).*u(NG+1,NG+jin).*wd(jin)), sum(rho(NG+ith2,NG+find(jth)).*u(NG+ith2,NG+find(jth)).*wd(jth)), ...
        p(NG+1, NG+1), sum(rho(NG+iex,NG+find(jex)).*u(NG+iex,NG+find(jex)).*wd(jex))]; %#ok<AGROW>
    if t >= next_frame - 1e-15
        frames{end+1} = pack(rho,u,v,p); %#ok<AGROW>
        tframes(end+1) = t; %#ok<AGROW>
        next_frame = next_frame + dtframe;
    end
    if t/tend >= nextprog
        hist(end+1,:) = [t/tflow, max(abs(p(ix,jx)/pa0 - 1), [], 'all'), toc]; %#ok<AGROW>
        nextprog = nextprog + 0.02;
        if ~isempty(progress)
            if nargin(progress) > 3, stopnow = progress(t/tend, t, pack(rho,u,v,p), Fhist);  else, stopnow = progress(t/tend, t, pack(rho,u,v,p));  end
            if stopnow, break, end
        end
    end
end
S.W = pack(rho,u,v,p);  S.frames = frames;  S.t_frames = tframes;  S.t = t;  S.steps = n;  S.history = hist;  S.runtime = toc;  S.Fhist = Fhist;

    % ----------------------------------------------------------------------------------------------------
    function pa = pa_of(tt)
        if isa(c.pa, 'function_handle'), pa = c.pa(tt); else, pa = c.pa; end
    end

    function p0t = p0_of(tt)
        if isfield(c, 'p0_fun'), p0t = c.p0_fun(tt);
        else, s_ = min(max(tt/c.t_ramp, 0), 1);  p0t = pa_of(tt) + (c.p0 - pa_of(tt))*s_^2*(3 - 2*s_);
        end
    end

    function [rho,u,v,p] = bcs(rho,u,v,p)
        pa = pa_of(tcur);  rhoA = pa/(R*Ta);
        % axis: symmetry
        rho(:,2,:) = rho(:,3,:);  u(:,2) = u(:,3);  v(:,2) = -v(:,3);  p(:,2) = p(:,3);
        rho(:,1) = rho(:,4);  u(:,1) = u(:,4);  v(:,1) = -v(:,4);  p(:,1) = p(:,4);
        % top: far-field ambient co-flow
        rho(:,nr+3:nr+4) = rhoA;  u(:,nr+3:nr+4) = ucf;  v(:,nr+3:nr+4) = 0;  p(:,nr+3:nr+4) = pa;
        % outflow: zero gradient, ambient pressure where subsonic
        cl = sqrt(g*p(nx+2,:)./rho(nx+2,:));  sub = u(nx+2,:) < cl;
        for kk = 1:2
            rho(nx+2+kk,:) = rho(nx+2,:);  u(nx+2+kk,:) = u(nx+2,:);  v(nx+2+kk,:) = v(nx+2,:);
            pp = p(nx+2,:);  pp(sub) = pa;  p(nx+2+kk,:) = pp;
        end
        % inlet: stagnation-condition subsonic inflow inside the chamber, ambient co-flow outside, wall band copied
        ci = NG+1;  jj = NG + jin;  jw = NG + jwl;  je = NG + jext;
        uin = max(u(ci,jj), 0);  Tin = max(c.T0 - uin.^2/(2*cp), 0.2*c.T0);
        pin = p0_of(tcur)*(Tin/c.T0).^(g/(g-1));  rin_ = pin./(R*Tin);
        for kk = 1:NG
            col = NG + 1 - kk;
            rho(col,jj) = rin_;  u(col,jj) = uin;  v(col,jj) = 0;  p(col,jj) = pin;
            rho(col,je) = rhoA;  u(col,je) = ucf;  v(col,je) = 0;  p(col,je) = pa;
            rho(col,jw) = rho(ci,jw);  u(col,jw) = u(ci,jw);  v(col,jw) = v(ci,jw);  p(col,jw) = p(ci,jw);
        end
        % immersed wall: free-slip ghost cells (mirror image of the fluid state, normal velocity reversed)
        ri = sum(Ww.*rho(Lg), 2);  pi_ = sum(Ww.*p(Lg), 2);  ui = sum(Ww.*u(Lg), 2);  vi = sum(Ww.*v(Lg), 2);
        vn = ui.*nxg + vi.*nrg;
        rho(Gl) = ri;  p(Gl) = pi_;  u(Gl) = ui - 2*vn.*nxg;  v(Gl) = vi - 2*vn.*nrg;
        rho(dl) = rhoA;  p(dl) = pa;  u(dl) = 0;  v(dl) = 0;
    end

    function dU = rhs(rho,u,v,p)
        W = {rho, u, v, p};
        [WL, WR] = recon(W, 1);
        Fx = hllc(WL{1}(:,jx), WL{2}(:,jx), WL{3}(:,jx), WL{4}(:,jx), WR{1}(:,jx), WR{2}(:,jx), WR{3}(:,jx), WR{4}(:,jx), g);
        % conservative wall: a face between a fluid cell and a solid cell carries pressure only (no mass or energy leaks into the solid)
        mx = xor(solP(2:nx+2, jx), solP(3:nx+3, jx));
        if any(mx(:))
            pfx = WL{4}(:,jx);  sl_ = solP(2:nx+2, jx);  pr_ = WR{4}(:,jx);  pfx(sl_) = pr_(sl_);
            Fx{1}(mx) = 0;  Fx{3}(mx) = 0;  Fx{4}(mx) = 0;  Fx{2}(mx) = pfx(mx);
        end
        [WL, WR] = recon(W, 2);
        G = hllc(WL{1}(ix,:), WL{3}(ix,:), WL{2}(ix,:), WL{4}(ix,:), WR{1}(ix,:), WR{3}(ix,:), WR{2}(ix,:), WR{4}(ix,:), g);
        mr = xor(solP(ix, 2:nr+2), solP(ix, 3:nr+3));
        if any(mr(:))
            pfr = WL{4}(ix,:);  sl_ = solP(ix, 2:nr+2);  pr_ = WR{4}(ix,:);  pfr(sl_) = pr_(sl_);
            G{1}(mr) = 0;  G{3}(mr) = 0;  G{4}(mr) = 0;  G{2}(mr) = pfr(mr);
        end
        Gr = {G{1}, G{3}, G{2}, G{4}};
        dU = cell(1,4);
        for k = 1:4
            dU{k} = -(Fx{k}(2:end,:) - Fx{k}(1:end-1,:))./dxv - (rf(2:end).*Gr{k}(:,2:end) - rf(1:end-1).*Gr{k}(:,1:end-1))./(rc.*drv);
        end
        dU{3} = dU{3} + p(ix,jx)./rc;
        Uc = cons(rho(ix,jx), u(ix,jx), v(ix,jx), p(ix,jx));  Ur = cons(rho_a, ucf, 0, pa_of(tcur));
        for k = 1:4, dU{k} = dU{k} - SIG.*(Uc{k} - Ur{k}); end
    end

    function [WL, WR] = recon(W, dim)
        WL = cell(1,4); WR = cell(1,4);
        for k = 1:4
            A = W{k};
            if dim == 1
                a = A(2:end-1,:) - A(1:end-2,:);  b = A(3:end,:) - A(2:end-1,:);
                s = zeros(size(A));  s(2:end-1,:) = vanalbada(a, b);
                WL{k} = A(2:nx+2,:) + 0.5*s(2:nx+2,:);  WR{k} = A(3:nx+3,:) - 0.5*s(3:nx+3,:);
            else
                a = A(:,2:end-1) - A(:,1:end-2);  b = A(:,3:end) - A(:,2:end-1);
                s = zeros(size(A));  s(:,2:end-1) = vanalbada(a, b);
                WL{k} = A(:,2:nr+2) + 0.5*s(:,2:nr+2);  WR{k} = A(:,3:nr+3) - 0.5*s(:,3:nr+3);
            end
        end
        WL{1} = max(WL{1}, 1e-6);  WR{1} = max(WR{1}, 1e-6);  WL{4} = max(WL{4}, 1e-3);  WR{4} = max(WR{4}, 1e-3);
    end

    function U = cons(r, uu, vv, pp)
        U = {r, r.*uu, r.*vv, pp/(g-1) + 0.5*r.*(uu.^2 + vv.^2)};
    end

    function [r, uu, vv, pp] = prim(U)
        r = max(U{1}, 1e-6);  uu = U{2}./r;  vv = U{3}./r;
        pp = max((g-1)*(U{4} - 0.5*r.*(uu.^2 + vv.^2)), 1e-3);
    end

    function W = pack(rho,u,v,p)
        W = cat(3, single(rho(ix,jx)), single(u(ix,jx)), single(v(ix,jx)), single(p(ix,jx)));
    end
end

function f = axis_faces(x0, xfine, df, dc, grow, xu, L, stretch)
% cell faces: fine spacing df up to xfine, geometric transition to the plume spacing dc, uniform dc up to xu, then stretched to L
f = x0;  d = df;
while f(end) < xfine - 1e-12, f(end+1) = f(end) + d; end %#ok<AGROW>
while d < dc*(1 - 1e-9), d = min(d*grow, dc);  f(end+1) = f(end) + d; end %#ok<AGROW>
while f(end) < xu - 1e-12, f(end+1) = f(end) + dc; end %#ok<AGROW>
d = dc;  while f(end) < L, d = d*stretch;  f(end+1) = f(end) + d; end %#ok<AGROW>
end

function a = vanalbada(a1, b1)
e = 1e-12;
a = (a1.*(b1.*b1 + e) + b1.*(a1.*a1 + e))./(a1.*a1 + b1.*b1 + 2*e);
end

function F = hllc(rl, unl, utl, pl, rr, unr, utr, pr, g)
cl = sqrt(g*pl./rl);  cr = sqrt(g*pr./rr);
sl = min(unl - cl, unr - cr);  sr = max(unl + cl, unr + cr);
El = pl/(g-1) + 0.5*rl.*(unl.^2 + utl.^2);  Er = pr/(g-1) + 0.5*rr.*(unr.^2 + utr.^2);
sm = (pr - pl + rl.*unl.*(sl - unl) - rr.*unr.*(sr - unr))./(rl.*(sl - unl) - rr.*(sr - unr));
Fl = {rl.*unl, rl.*unl.^2 + pl, rl.*unl.*utl, (El + pl).*unl};
Fr = {rr.*unr, rr.*unr.^2 + pr, rr.*unr.*utr, (Er + pr).*unr};
kl = rl.*(sl - unl)./(sl - sm);  kr = rr.*(sr - unr)./(sr - sm);
Usl = {kl, kl.*sm, kl.*utl, kl.*(El./rl + (sm - unl).*(sm + pl./(rl.*(sl - unl))))};
Usr = {kr, kr.*sm, kr.*utr, kr.*(Er./rr + (sm - unr).*(sm + pr./(rr.*(sr - unr))))};
Ul = {rl, rl.*unl, rl.*utl, El};  Ur = {rr, rr.*unr, rr.*utr, Er};
F = cell(1,4);
m1 = sl >= 0;  m2 = ~m1 & sm >= 0;  m3 = ~m1 & ~m2 & sr > 0;
for k = 1:4
    fsl = Fl{k} + sl.*(Usl{k} - Ul{k});  fsr = Fr{k} + sr.*(Usr{k} - Ur{k});
    f = Fr{k};  f(m3) = fsr(m3);  f(m2) = fsl(m2);  f(m1) = Fl{k}(m1);
    F{k} = f;
end
end

function c = ndefaults(c)
d = struct('nres', 16, 'Lchamber', 1.0, 'x_uni', 22, 'r_uni', 3, 'Lx', 45, 'Lr', 12, 'stretch', 1.04, 'sponge_frac', 0.4, ...
    'coflow', 0.05, 't_ramp', 2e-4, 'n_flow', 6, 'n_frames', 14, 'cfl', 0.4, 'Ta', 300, 'max_steps', Inf, 'snap_throat', true, 'wall_offset', 0, 'nres_in', 0, 'ref_x_end', 0.6, 'ref_r_max', 1.5, 'ref_grow', 1.12);
for f = fieldnames(d)', if ~isfield(c, f{1}), c.(f{1}) = d.(f{1}); end, end
end
