function A = analyze_shocks(S, W, pa_ref)
%ANALYZE_SHOCKS  Shock structure and thermodynamic diagnostics of a plume solution.
%   A = jet.analyze_shocks(S)         analyse the final state S.W
%   A = jet.analyze_shocks(S, W)      analyse another state of the same grid (one stored frame)
%   Fields and what they mean
%     M, T, p0, s, H     Mach number, temperature, stagnation pressure, entropy relative to the exit state, total enthalpy
%     schlieren          |grad rho| normalized, the usual numerical shadowgraph
%     shock              logical mask of shock cells: strong pressure gradient and compressing flow (div u < 0)
%     axis               centreline profiles of p/pa and M
%     cells              diamond (shock cell) centres from the centreline pressure peaks and their spacing
%     mach_disk          centreline position where M falls through 1 after the first expansion (NaN if none)
%     recovery           mass-flux-weighted stagnation pressure recovery p0/p0_exit of the supersonic core vs x
%     checks             energy (total enthalpy), momentum and mass conservation diagnostics
if nargin < 2 || isempty(W), W = S.W; end
if nargin < 3, pa_ref = S.cfg.pa0; end
c = S.cfg;  g = c.gamma;  R = c.R;  cp = g*R/(g-1);
rho = double(W(:,:,1));  u = double(W(:,:,2));  v = double(W(:,:,3));  p = double(W(:,:,4));
[nx, nr] = size(p);  dx = S.dx;  dr = S.dr;  Re = c.Re;
x = S.x*Re;  r = S.r*Re;
a = sqrt(g*p./rho);  sp = hypot(u, v);  M = sp./a;  T = p./(rho*R);
p0 = p.*(1 + (g-1)/2*M.^2).^(g/(g-1));
ce = sqrt(g*c.p_e/c.rho_e);  Me = c.u_e/ce;  Te = c.p_e/(c.rho_e*R);
p0e = c.p_e*(1 + (g-1)/2*Me^2)^(g/(g-1));  H0 = cp*Te + 0.5*c.u_e^2;
s = cp*log(T/Te) - R*log(p/c.p_e);                         % J/(kg K), relative to the exit state
H = cp*T + 0.5*sp.^2;
% schlieren and shock sensor
gr = hypot(ddx(rho, dx), ddr(rho, dr));
sch = exp(-gr/(0.05*max(gr(:))));
divu = ddx(u, dx) + ddr(v, dr) + v./r;
shock = (hypot(ddx(p, dx), ddr(p, dr))*dx./p > 0.15) & (divu < 0);
% centreline
pax = p(:,1)/pa_ref;  Max = M(:,1);
trust = S.x <= (1 - c.sponge)*c.Lx;                         % outside the sponge (buffer) layer
xt = S.x(trust);
A = struct('x', S.x, 'r', S.r, 'M', M, 'T', T, 'p', p, 'rho', rho, 'p0', p0, 's', s, 'H', H, 'schlieren', sch, 'shock', shock);
A.axis = struct('x', S.x, 'p_over_pa', pax, 'M', Max);
% shock cells: sharp axis Mach maxima (expansion foci) downstream of the exit plane, one per cell.
% Peaks closer than 30 % of the Prandtl-Pack length are merged (keeps the stronger one); spacing = distance between foci.
iv = find(trust(:) & S.x(:) > 0.5);
mx = Max(iv);  rngM = max(mx) - min(mx);
pk = iv(local_peaks(mx, max(0.15*rngM, 0.1)));
Lmin = 0.3*A_ref_len(S, pa_ref);
keep = true(size(pk));
for k = 2:numel(pk)
    if S.x(pk(k)) - S.x(pk(find(keep(1:k-1), 1, 'last'))) < Lmin
        j = find(keep(1:k-1), 1, 'last');
        if Max(pk(k)) > Max(pk(j)), keep(j) = false; else, keep(k) = false; end
    end
end
pk = pk(keep);  cx = S.x(pk);
A.cells = struct('x', cx, 'spacing', diff(cx), 'mean_spacing', mean(diff(cx)));
if isempty(cx) || numel(cx) < 2, A.cells.mean_spacing = NaN; end
% Mach disk: a sharp normal shock on the axis (Mach drops from above 1.2 to below 0.9 within 3 cells, pressure rises above 2x)
% that is also a finite-width disk: the subsonic patch behind it must reach 0.2 R_e off the axis. A thin low-Mach filament along the
% axis (numerical axis artifact of axisymmetric Euler codes) is narrower than that and is rejected.
A.mach_disk = NaN;
rr = S.r(:)';
for i = find(trust(:)')
    j = min(i+3, nx);
    if Max(i) > 1.2 && min(Max(i:j)) < 0.9 && p(j,1)/p(i,1) > 2
        jb = find(M(j,:) >= 1, 1) - 1;  if isempty(jb), jb = nr; end
        if jb >= 1 && rr(jb) >= 0.2, A.mach_disk = S.x(i); break, end
    end
end
% stagnation-pressure recovery of the supersonic core
rec = nan(nx,1);  sloss = nan(nx,1);
for i = 1:nx
    if ~trust(i), continue, end
    jc = find(M(i,:) < 1.0, 1) - 1;  if isempty(jc), jc = nr; end
    if jc >= 2
        w = rho(i,1:jc).*abs(u(i,1:jc)).*r(1:jc);
        rec(i) = sum(w.*p0(i,1:jc))/sum(w)/p0e;
        sloss(i) = sum(w.*s(i,1:jc))/sum(w);
    end
end
A.recovery = struct('x', S.x, 'p0_ratio', rec, 'entropy_rise', sloss);
% reference values
A.ref = jet.reference_jet(c, pa_ref);
% conservation / consistency diagnostics
core = M > 1.5;
if any(core(:))
    dH = abs(H(core) - H0)/H0;  A.checks.energy_core_mean = mean(dH);  A.checks.energy_core_max = max(dH);
else
    A.checks.energy_core_mean = NaN;  A.checks.energy_core_max = NaN;
end
mom = nan(nx,1);  mass = nan(nx,1);
for i = 1:nx
    mom(i) = sum((rho(i,:).*u(i,:).^2 + p(i,:) - pa_ref).*r*dr)*2*pi;
    mass(i) = sum(rho(i,:).*u(i,:).*r*dr)*2*pi;
end
A.momentum_flux = mom;  A.mass_flux = mass;
% global mass balance over the domain: inflow plane, outflow plane and the outer (top) boundary, normalised by the jet mass flow
jj = r <= Re;  mjet = sum(rho(1,jj).*u(1,jj).*r(jj)*dr)*2*pi;
top = sum(rho(:,end).*v(:,end))*dx*2*pi*r(end);
A.checks.mass_jet = mjet;
A.checks.mass_balance_residual = (mass(1) - mass(end) - top)/mjet;
A.checks.p_max_over_pa = max(p(:))/pa_ref;
A.checks.nr_cells_per_radius = c.nres;
end

function L = A_ref_len(S, pa)
L = 0;  try, r = jet.reference_jet(S.cfg, pa); L = r.L_cell/S.cfg.Re; catch, end
if ~isfinite(L) || L <= 0, L = 2; end
end

function pk = local_peaks(y, prom)
pk = [];  n = numel(y);
for i = 2:n-1
    if y(i) >= y(i-1) && y(i) > y(i+1)
        % prominence: drop to the lowest value on each side before a higher peak
        lo = i; while lo > 1 && y(lo-1) <= y(i), lo = lo - 1; end
        hi = i; while hi < n && y(hi+1) <= y(i), hi = hi + 1; end
        base = max(min(y(lo:i)), min(y(i:hi)));
        if y(i) - base >= prom, pk(end+1) = i; end %#ok<AGROW>
    end
end
end

function d = ddx(a, h)
d = zeros(size(a));  d(2:end-1,:) = (a(3:end,:) - a(1:end-2,:))/(2*h);
d(1,:) = (a(2,:) - a(1,:))/h;  d(end,:) = (a(end,:) - a(end-1,:))/h;
end

function d = ddr(a, h)
d = zeros(size(a));  d(:,2:end-1) = (a(:,3:end) - a(:,1:end-2))/(2*h);
d(:,1) = (a(:,2) - a(:,1))/h;  d(:,end) = (a(:,end) - a(:,end-1))/h;
end
