function N = size_nozzle(in)
%SIZE_NOZZLE  Size an axisymmetric nozzle for a perfect gas and return its exit state for the plume solver.
%   N = jet.size_nozzle(in)
%   in fields
%     gas        name from jet.gas_library
%     p0, T0     chamber (stagnation) pressure [Pa] and temperature [K]
%     pa         ambient pressure [Pa]
%     F          target thrust [N] at the design ambient pressure
%     eps        exit/throat area ratio, or 'optimal' (default): the expansion that makes exit pressure equal ambient,
%                which maximizes the thrust coefficient for this p0 and pa
%     type       'conical' (default) or 'bell'
%     alpha      conical half angle [deg] (default 15);  bell: exit angle theta_e [deg] (default 8)
%     CR         chamber contraction ratio A_c/A_t (default 4)
%   Thermodynamics used: isentropic stagnation relations, the area-Mach relation (choked throat), the momentum + pressure
%   thrust equation, and for a conical nozzle the divergence loss lambda = (1 + cos alpha)/2 applied to the momentum thrust.
d = struct('eps','optimal','type','conical','alpha',15,'CR',4);
for f = fieldnames(d)', if ~isfield(in, f{1}), in.(f{1}) = d.(f{1}); end, end
G = jet.gas_library(in.gas);  g = G.gamma;  R = G.R;  g0 = 9.80665;
% exit state
if ischar(in.eps) || isstring(in.eps)
    M_e = jet.isentropic.M_from_pressure_ratio(in.p0/in.pa, g);
    eps = jet.isentropic.A_Astar(M_e, g);
    pe = in.pa;  mode = 'optimal (pe = pa)';
else
    eps = in.eps;
    M_e = jet.isentropic.M_from_area(eps, g, 'supersonic');
    pe = in.p0/jet.isentropic.p0_p(M_e, g);
    mode = 'specified';
end
Te = in.T0/jet.isentropic.T0_T(M_e, g);  ue = M_e*sqrt(g*R*Te);  rhoe = pe/(R*Te);
% divergence loss and thrust coefficient
if strcmp(in.type, 'conical'), th = in.alpha; lam = (1 + cosd(th))/2; else, th = in.alpha; lam = 1; end
pr = pe/in.p0;
CFm = sqrt(2*g^2/(g-1) * (2/(g+1))^((g+1)/(g-1)) * (1 - pr^((g-1)/g)));       % momentum part
CF = lam*CFm + (pr - in.pa/in.p0)*eps;
cstar = sqrt(R*in.T0)/(sqrt(g)*(2/(g+1))^((g+1)/(2*(g-1))));
At = in.F/(CF*in.p0);  Ae = eps*At;  Rt = sqrt(At/pi);  Re = sqrt(Ae/pi);
mdot = in.p0*At/cstar;
N = struct('gas', G, 'in', in, 'mode', mode, 'eps', eps, 'M_e', M_e, 'p_e', pe, 'T_e', Te, 'u_e', ue, 'rho_e', rhoe, ...
    'theta_e', deg2rad(th), 'lambda', lam, 'CF', CF, 'CF_momentum', CFm, 'cstar', cstar, 'At', At, 'Ae', Ae, 'Rt', Rt, 'Re', Re, ...
    'mdot', mdot, 'Isp', in.F/(mdot*g0), 'F', in.F, 'pe_over_pa', pe/in.pa);
% thrust check: momentum + pressure
N.F_check = lam*mdot*ue + (pe - in.pa)*Ae;
[N.x, N.r] = contour(N, in);
% fully expanded jet (pressure matched to ambient), the reference for diamond spacing
Mj = jet.isentropic.M_from_pressure_ratio(in.p0/in.pa, g);
Aj = jet.isentropic.A_Astar(Mj, g)*At;
N.M_j = Mj;  N.D_j = 2*sqrt(Aj/pi);
end

function [x, r] = contour(N, in)
Rt = N.Rt;  Re = N.Re;  ac = 30;                               % convergent half angle for the drawing
Rc = Rt*sqrt(in.CR);
% convergent: arc of radius 1.5 Rt upstream of the throat, then a straight line to the chamber radius
rho_u = 1.5;  if isfield(in, 'rho_u'), rho_u = in.rho_u; end                  % upstream throat arc radius / Rt
rho1 = rho_u*Rt;  t1 = linspace(-ac, 0, 20)*pi/180;
xa = rho1*sin(t1);  ra = Rt + rho1*(1 - cos(t1));
xl = xa(1) - (Rc - ra(1))/tand(ac);
xc = [xl, xa];  rc = [Rc, ra];
if strcmp(in.type, 'conical')
    L = (Re - Rt)/tand(in.alpha);  xd = linspace(0, L, 60);  rd = Rt + xd*tand(in.alpha);
    x = [xc(1:end-1), xd];  r = [rc(1:end-1), rd];
else
    % bell: throat arc (0.382 Rt) to angle theta_n, then a parabola x = a r^2 + b r + c to the exit angle theta_e
    rho_d = 0.382;  if isfield(in, 'rho_d'), rho_d = in.rho_d; end              % downstream throat arc radius / Rt
    thn = 25;  rho2 = rho_d*Rt;  t2 = linspace(0, thn, 15)*pi/180;
    xb = rho2*sin(t2);  rb = Rt + rho2*(1 - cos(t2));
    xN = xb(end);  rN = rb(end);  the = in.alpha;
    a = (cotd(the) - cotd(thn))/(2*(Re - rN));  b = cotd(thn) - 2*a*rN;  c0 = xN - a*rN^2 - b*rN;
    rp = linspace(rN, Re, 50);  xp = a*rp.^2 + b*rp + c0;
    x = [xc(1:end-1), xb(1:end-1), xp];  r = [rc(1:end-1), rb(1:end-1), rp];
end
end
