function H = nozzle_heat(N, opt)
%NOZZLE_HEAT  Heat rejected through the nozzle/chamber wall and the regenerative coolant energy balance.
%   H = jet.nozzle_heat(N)  or  jet.nozzle_heat(N, opt)   (N from jet.size_nozzle)
%   Hot-gas side: Bartz correlation for h_g, adiabatic wall temperature T_aw = T0 (1 + r (g-1)/2 M^2)/(1 + (g-1)/2 M^2),
%   r = Pr^(1/3).  Wall: 1-D conduction.  Coolant side: Dittus-Boelter in rectangular channels.  The coolant flows from the
%   nozzle exit toward the chamber (counterflow), so it picks up the heat load in that order.  First law on the coolant:
%   Q_total = mdot_c cp_c (T_c,out - T_c,in).
%   opt fields (defaults): k_w 300 W/mK (copper alloy), t_w 1.0 mm, Tw_max 800 K, coolant 'generic hydrocarbon fuel'
%   (cp_c 2000 J/kgK, rho_c 800, mu_c 1.5e-3, k_c 0.12, Tc_in 290 K), f_c = coolant flow / total flow (default 0.3),
%   opt.E (optional): CFD wall state from jet.cfd_wall_state (fields hg, Taw on the N.x grid) replaces the Bartz/isentropic gas side;
%   opt.mscale scales the coolant flow (transient start-up).  n_ch channels (default 60), channel aspect: width = 2*height, fill 0.5 of circumference.
d = struct('k_w',300,'t_w',1e-3,'Tw_max',800,'cp_c',2000,'rho_c',800,'mu_c',1.5e-3,'k_c',0.12,'Tc_in',290,'f_c',0.3,'n_ch',60,'mscale',1);
if nargin < 2, opt = struct(); end
for f = fieldnames(d)', if ~isfield(opt, f{1}), opt.(f{1}) = d.(f{1}); end, end
g = N.gas.gamma;  R = N.gas.R;  cp = g*R/(g-1);  T0 = N.in.T0;  p0 = N.in.p0;
x = N.x(:);  r = N.r(:);  A = pi*r.^2;  eps = A/N.At;  Dt = 2*N.Rt;
% local Mach number: subsonic upstream of the throat (x<0), supersonic downstream
M = zeros(size(x));
for i = 1:numel(x)
    if eps(i) <= 1+1e-9, M(i) = 1;
    elseif x(i) < 0,     M(i) = jet.isentropic.M_from_area(eps(i), g, 'subsonic');
    else,                M(i) = jet.isentropic.M_from_area(eps(i), g, 'supersonic');
    end
end
Tst = 1 + (g-1)/2*M.^2;  T = T0./Tst;
mu0 = 1.184e-7*sqrt(N.gas.MW)*T0^0.6;                 % hot-gas viscosity estimate at stagnation (SI)
Pr = 4*g/(9*g-5);  rec = Pr^(1/3);
Taw = T0*(1 + rec*(g-1)/2*M.^2)./Tst;
hasE = isfield(opt,'E') && ~isempty(opt.E);
if hasE, Taw = opt.E.Taw(:); end
Rcurv = 1.5*N.Rt;                                      % throat curvature radius used in the contour
Tw = 0.6*Taw;  h_g = zeros(size(x));  q = zeros(size(x));  Twc = Tw;  Tcool = opt.Tc_in*ones(size(x));
% coolant channels (flow area per channel from the local wall circumference)
mdc = opt.f_c*N.mdot*opt.mscale;
% arc length along the wall
s = [0; cumsum(hypot(diff(x), diff(r)))];
% march from the exit (end) toward the chamber (start): coolant picks up heat in that order
Tc = opt.Tc_in;  Q = 0;  qlocal = zeros(size(x));  hc = zeros(size(x));
for i = numel(x):-1:1
    circ = 2*pi*r(i);  wch = 0.5*circ/opt.n_ch;  hch = wch/2;
    Dh = 2*wch*hch/(wch + hch);  Ach = wch*hch;
    Re_c = (mdc/opt.n_ch)*Dh/(Ach*opt.mu_c);  Pr_c = opt.mu_c*opt.cp_c/opt.k_c;
    hc(i) = 0.023*Re_c^0.8*Pr_c^0.4*opt.k_c/Dh * 1.5;      % x1.5 : rib/fin and entrance enhancement
    for it = 1:(2 + 28*~hasE)                               % wall temperature iteration
        if hasE
            h_g(i) = opt.E.hg(i);
        else
            sig = 1/((0.5*Tw(i)/T0*Tst(i) + 0.5)^0.68 * Tst(i)^0.12);
            h_g(i) = (0.026/Dt^0.2)*(mu0^0.2*cp/Pr^0.6)*(p0/N.cstar)^0.8*(Dt/Rcurv)^0.1*(N.At/A(i))^0.9*sig;
        end
        Rtot = 1/h_g(i) + opt.t_w/opt.k_w + 1/hc(i);
        q(i) = (Taw(i) - Tc)/Rtot;
        Tw(i) = Taw(i) - q(i)/h_g(i);
    end
    Twc(i) = Tc + q(i)/hc(i);
    if i < numel(x)
        dA = pi*(r(i)+r(i+1))*(s(i+1)-s(i));  Q = Q + 0.5*(q(i)+q(i+1))*dA;      % trapezoid, so the coolant enthalpy gain equals the integrated wall heat exactly
        Tc = opt.Tc_in + Q/(mdc*opt.cp_c);
    end
    Tcool(i) = Tc;
end
% integrate wall flux properly (trapezoid over wetted area)
dAw = pi*(r(1:end-1)+r(2:end)).*diff(s);
qm = 0.5*(q(1:end-1)+q(2:end));  Qseg = qm.*dAw;
H = struct('x', x, 'r', r, 'M', M, 'T_gas', T, 'T_aw', Taw, 'h_g', h_g, 'h_c', hc, 'q', q, ...
    'T_wall_hot', Tw, 'T_wall_cold', Twc, 'T_coolant', Tcool, 'Q_total', sum(Qseg), ...
    'Q_throat_flux', q(find(abs(eps-1) == min(abs(eps-1)),1)), 'mdot_coolant', mdc, ...
    'dT_coolant', Tcool(1) - opt.Tc_in, 'Tw_max_actual', max(Tw), 'Tw_limit', opt.Tw_max, 'opt', opt);
H.ok = H.Tw_max_actual <= opt.Tw_max;
H.coolant_boil_margin = [];
H.Q_over_Pjet = H.Q_total/(0.5*N.mdot*N.u_e^2);
H.f_c_required = H.Q_total/(opt.cp_c*(300)*N.mdot);   % coolant fraction needed for a 300 K rise
end
