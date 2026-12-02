function S = plume_solve(cfg, progress)
%PLUME_SOLVE  Time-accurate 2D axisymmetric Euler solver for a nozzle plume (perfect gas).
%   S = jet.plume_solve(cfg [, progress])
%   Scheme: finite volume, MUSCL reconstruction of primitive variables (van Albada limiter), HLLC Riemann solver,
%   two-stage SSP Runge-Kutta, axisymmetric geometric source term.  Cell-centred (x axial, r radial), axis at r = 0.
%   The domain starts at the nozzle exit plane: jet inflow for r < Re, a slow ambient co-flow for r > Re, far-field
%   ambient at the outer radius, and a non-reflecting-style outflow (zero gradient, ambient pressure where subsonic).
%   Inviscid: there is no boundary layer or turbulent mixing.
%
%   cfg fields
%     gamma, R            gas constants of the (single) gas
%     rho_e, u_e, p_e     exit-plane state [kg/m^3, m/s, Pa];  Re exit radius [m];  theta_e exit flow half-angle [rad]
%     pa, Ta              ambient pressure [Pa] and temperature [K]  (pa may also be a function handle pa(t))
%     nres                cells per exit radius;  Lx, Lr  domain length / radius in exit radii
%     n_flow              run time in jet flow-through times (Lx*Re/u_e)
%     n_frames            number of stored frames (>= 2), for animation
%     cfl, coflow         CFL number (0.4), ambient co-flow as a fraction of the ambient sound speed (0.05)
%     max_steps           optional step limit (used by the regression tests)
%   progress : optional function handle progress(fraction, t, W) called about 50 times; return true to stop.
if nargin < 2, progress = []; end
c = defaults(cfg);
g = c.gamma;  NG = 2;
nx = round(c.Lx*c.nres);  nr = round(c.Lr*c.nres);
dx = c.Lx*c.Re/nx;  dr = c.Lr*c.Re/nr;
nj = round(c.Re/dr);
rc = ((1:nr)-0.5)*dr;  rf = (0:nr)*dr;
rho_a = c.pa0/(c.R*c.Ta);  ucf = c.coflow*sqrt(g*c.R*c.Ta);
vin = tan(c.theta_e)*c.u_e/c.Re*rc(1:nj);
% padded primitive arrays
ix = NG+1:NG+nx;  jx = NG+1:NG+nr;
sz = [nx+2*NG, nr+2*NG];
rho = rho_a*ones(sz);  u = ucf*ones(sz);  v = zeros(sz);  p = c.pa0*ones(sz);
tflow = c.Lx*c.Re/c.u_e;  tend = c.n_flow*tflow;
if isfield(c, 't_end'), tend = c.t_end; end            % absolute run time (pulse runs)
tcur = 0;  Fhist = zeros(0,5);                          % thrust-like diagnostics: t, F_in, F_out, mdot_in, mdot_out
rj = rc(1:nj);  wj = 2*pi*rc*dr;
% sponge (buffer) layer: damps the solution toward ambient in the last fraction c.sponge of x and r so outflow/top junk cannot pollute the plume
xc_ = ((1:nx)'-0.5)*dx;  fx = max((xc_ - (1-c.sponge)*c.Lx*c.Re)/(c.sponge*c.Lx*c.Re + eps), 0);
fr = max((rc - (1-c.sponge)*c.Lr*c.Re)/(c.sponge*c.Lr*c.Re + eps), 0);
SIG = 2*c.u_e/(max(c.sponge, 1e-3)*c.Lx*c.Re)*(fx.^2 + fr.^2);
t = c.t_start;  n = 0;
if isfield(c, 'W0')                                      % restart from a previous state (e.g. steady plume before shutdown)
    rho(ix,jx) = c.W0(:,:,1);  u(ix,jx) = c.W0(:,:,2);  v(ix,jx) = c.W0(:,:,3);  p(ix,jx) = c.W0(:,:,4);
end
frames = {};  tframes = [];  next_frame = t;  dtframe = (tend - t)/max(c.n_frames-1, 1);

S = struct('cfg', c, 'x', ((1:nx)-0.5)*dx/c.Re, 'r', rc/c.Re, 'dx', dx, 'dr', dr, 'tflow', tflow);
hist = zeros(0,3);  nextprog = 0;
tic
while t < tend && n < c.max_steps
    pa = pa_of(c, t);  tcur = t;
    [rho,u,v,p] = bcs(rho,u,v,p, pa);
    dt = min(min(c.cfl ./ ((abs(u(ix,jx)) + sqrt(g*p(ix,jx)./rho(ix,jx)))/dx + (abs(v(ix,jx)) + sqrt(g*p(ix,jx)./rho(ix,jx)))/dr)));
    dt = min(dt, tend - t + 1e-15);
    % stage 1
    U0 = cons(rho(ix,jx), u(ix,jx), v(ix,jx), p(ix,jx));
    L1 = rhs(rho,u,v,p);
    U1 = cellfun(@(a,b) a + dt*b, U0, L1, 'UniformOutput', false);
    [r1,u1,v1,p1] = prim(U1);
    rho(ix,jx) = r1; u(ix,jx) = u1; v(ix,jx) = v1; p(ix,jx) = p1;
    t1 = t + dt;  tcur = t1;
    [rho,u,v,p] = bcs(rho,u,v,p, pa_of(c, t1));
    L2 = rhs(rho,u,v,p);
    U2 = cellfun(@(a,b,d) 0.5*(a + b + dt*d), U0, U1, L2, 'UniformOutput', false);
    [r2,u2,v2,p2] = prim(U2);
    rho(ix,jx) = r2; u(ix,jx) = u2; v(ix,jx) = v2; p(ix,jx) = p2;
    t = t1;  n = n + 1;
    ci = NG+1;  co = NG+nx;                                % first / last interior columns
    Fhist(end+1,:) = [t, sum((rho(ci,jx).*u(ci,jx).^2 + p(ci,jx) - pa).*wj), sum((rho(co,jx).*u(co,jx).^2 + p(co,jx) - pa).*wj), ...
        sum(rho(ci,jx).*u(ci,jx).*wj), sum(rho(co,jx).*u(co,jx).*wj)]; %#ok<AGROW>
    if t >= next_frame - 1e-15
        frames{end+1} = pack(rho,u,v,p); %#ok<AGROW>
        tframes(end+1) = t; %#ok<AGROW>
        next_frame = next_frame + dtframe;
    end
    if (t - c.t_start)/(tend - c.t_start) >= nextprog
        hist(end+1,:) = [t/tflow, max(abs(p(ix,jx)/c.pa0 - 1), [], 'all'), toc]; %#ok<AGROW>
        nextprog = nextprog + 0.02;
        if ~isempty(progress) && progress((t - c.t_start)/(tend - c.t_start), t, pack(rho,u,v,p)), break, end
    end
end
S.W = pack(rho,u,v,p);  S.frames = frames;  S.t_frames = tframes;  S.t = t;  S.steps = n;  S.history = hist;  S.runtime = toc;  S.Fhist = Fhist;

    % ----------------------------------------------------------------------------------------------------
    function es = exit_state(tt)
        if isfield(c, 'exit_fun'), es = c.exit_fun(tt); else, es = struct('rho', c.rho_e, 'u', c.u_e, 'p', c.p_e); end
    end

    function [rho,u,v,p] = bcs(rho,u,v,p, pa)
        % axis: symmetry
        rho(:,2,:) = rho(:,3,:);  u(:,2) = u(:,3);  v(:,2) = -v(:,3);  p(:,2) = p(:,3);
        rho(:,1) = rho(:,4);  u(:,1) = u(:,4);  v(:,1) = -v(:,4);  p(:,1) = p(:,4);
        % top: far-field ambient co-flow
        rho(:,nr+3:nr+4) = rho_a;  u(:,nr+3:nr+4) = ucf;  v(:,nr+3:nr+4) = 0;  p(:,nr+3:nr+4) = pa;
        % outflow: zero gradient, ambient pressure where subsonic
        cl = sqrt(g*p(nx+2,:)./rho(nx+2,:));  sub = u(nx+2,:) < cl;
        for kk = 1:2
            rho(nx+2+kk,:) = rho(nx+2,:);  u(nx+2+kk,:) = u(nx+2,:);  v(nx+2+kk,:) = v(nx+2,:);
            pp = p(nx+2,:);  pp(sub) = pa;  p(nx+2+kk,:) = pp;
        end
        % inlet plane: ambient co-flow outside the exit, jet inside
        for kk = 1:2
            col = NG+1-kk;
            rho(col,jx) = rho_a;  u(col,jx) = ucf;  v(col,jx) = 0;  p(col,jx) = pa;
            jj = NG+(1:nj);
            es = exit_state(tcur);
            if es.u <= 0                                        % jet off: exit plane sees ambient
                rho(col,jj) = rho_a;  u(col,jj) = ucf;  v(col,jj) = 0;  p(col,jj) = pa;
            else
                rho(col,jj) = es.rho;  u(col,jj) = es.u;  v(col,jj) = es.u/c.u_e*vin;  p(col,jj) = es.p;
            end
        end
    end

    function dU = rhs(rho,u,v,p)
        W = {rho, u, v, p};
        % x faces
        [WL, WR] = recon(W, 1);
        Fx = hllc(WL{1}(:,jx), WL{2}(:,jx), WL{3}(:,jx), WL{4}(:,jx), WR{1}(:,jx), WR{2}(:,jx), WR{3}(:,jx), WR{4}(:,jx), g);   % mass, mom_x, mom_r, energy
        % r faces (normal = v, tangential = u)
        [WL, WR] = recon(W, 2);
        G = hllc(WL{1}(ix,:), WL{3}(ix,:), WL{2}(ix,:), WL{4}(ix,:), WR{1}(ix,:), WR{3}(ix,:), WR{2}(ix,:), WR{4}(ix,:), g);   % mass, mom_r, mom_x, energy
        Gr = {G{1}, G{3}, G{2}, G{4}};
        dU = cell(1,4);
        rfm = rf;
        for k = 1:4
            dU{k} = -(Fx{k}(2:end,:) - Fx{k}(1:end-1,:))/dx - (rfm(2:end).*Gr{k}(:,2:end) - rfm(1:end-1).*Gr{k}(:,1:end-1))./(rc*dr);
        end
        dU{3} = dU{3} + p(ix,jx)./rc;
        if c.sponge > 0
            Uc = cons(rho(ix,jx), u(ix,jx), v(ix,jx), p(ix,jx));  Ur = cons(rho_a, ucf, 0, pa_of(c, tcur));
            for k = 1:4, dU{k} = dU{k} - SIG.*(Uc{k} - Ur{k}); end
        end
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

function c = defaults(c)
d = struct('theta_e', 0, 'nres', 10, 'Lx', 24, 'Lr', 5, 'n_flow', 6, 'n_frames', 40, 'cfl', 0.4, 'coflow', 0.05, 'Ta', 300, 'max_steps', Inf, 't_start', 0, 'sponge', 0.2);
for f = fieldnames(d)', if ~isfield(c, f{1}), c.(f{1}) = d.(f{1}); end, end
if isa(c.pa, 'function_handle'), c.pa0 = c.pa(0); else, c.pa0 = c.pa; end
end

function pa = pa_of(c, t)
if isa(c.pa, 'function_handle'), pa = c.pa(t); else, pa = c.pa; end
end
