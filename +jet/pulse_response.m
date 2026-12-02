function P = pulse_response(N, pl)
%PULSE_RESPONSE  Thrust history of a valve-commanded on/off pulse (start-up, steady burn, shutdown).
%   P = jet.pulse_response(N, pl)       N from jet.size_nozzle
%   pl fields (defaults): t_on 0.05 s (valve open duration), t_end 0.2 s, t_valve 0.004 s (valve opening/closing ramp),
%                         Lstar 1.0 m (chamber volume V = L* A_t), flow_scale 1.0 (valve flow / design flow),
%                         eta_cstar 1.0 (combustion efficiency: c* = eta c*_ideal, stagnation temperature eta^2 T0, exit velocity eta u_e),
%                         OF 2.3 (oxidiser / fuel mass ratio of the injected flow), dp_inj 0.2 (injector pressure drop / chamber pressure at design flow)
%   Test-fire channels returned: mdot_ox, mdot_fuel, p_ox, p_fuel (injector manifold pressures, dp ~ mdot^2), cstar_meas = p0 A_t / mdot_in,
%   cstar_eff = cstar_meas / c*_ideal, Isp_inst = F / (mdot_in g)  (NaN while the valves are closed).
%   Chamber (0-D, perfect gas at fixed stagnation temperature T0, volume V):
%       dp0/dt = (R T0 / V) * ( mdot_in(t) - p0 A_t / c* )                    mass balance, choked nozzle outflow
%   so the chamber fills and empties with time constant tau = V c* /(R T0 A_t) = L* c*/(R T0);
%   mdot_in(t) follows a trapezoid command.  Exit state is quasi-steady with the nozzle started (supersonic exit):
%       Me fixed by the area ratio, pe = p0/p0_p, ue fixed, mdot_out = p0 A_t/c*,  F = mdot_out ue + (pe - pa) A_e.
%   Flags the interval where pe/pa < Summerfield (about 0.4): in a real nozzle the flow separates there and the
%   calculated thrust is optimistic.
d = struct('t_on',0.05,'t_end',0.2,'t_valve',0.004,'Lstar',1.0,'flow_scale',1.0,'pa',N.in.pa,'eta_cstar',1.0,'OF',2.3,'dp_inj',0.2,'tank_drop',0.0);
if nargin < 2, pl = struct(); end
for f = fieldnames(d)', if ~isfield(pl, f{1}), pl.(f{1}) = d.(f{1}); end, end
g = N.gas.gamma;  R = N.gas.R;  eta = pl.eta_cstar;  T0 = N.in.T0*eta^2;  At = N.At;  Ae = N.Ae;  cs = N.cstar*eta;  ue = N.u_e*eta;
V = pl.Lstar*At;
cmd = @(t) trap(t, pl.t_valve, pl.t_on, pl.t_valve);                 % 0..1 valve opening
mdin = @(t) pl.flow_scale*N.mdot*cmd(t);
pcrit = pl.pa*jet.isentropic.p0_p(1, g);                              % choking pressure for ambient pa
out = @(p0) p0*At/cs.*min(1, sqrt(max((p0 - pl.pa)/(pcrit - pl.pa), 0)));   % smooth blend below choking
rhs = @(t,p0) (R*T0/V)*(mdin(t) - out(p0));
opts = odeset('RelTol',1e-8,'AbsTol',1e-3,'MaxStep',pl.t_valve/4);
[t, p0] = ode45(rhs, [0 pl.t_end], max(pl.pa,1), opts);
p0 = max(p0, pl.pa);                                                 % chamber starts at ambient
mdo = out(p0);
pe = p0/jet.isentropic.p0_p(N.M_e, g);
w = min(1, sqrt(max((p0 - pl.pa)/(pcrit - pl.pa), 0)));              % nozzle-started weight: 0 until p0 > ambient, 1 once choked
F = w.*(mdo*ue + (pe - pl.pa)*Ae);  F = max(F, 0);
I = cumtrapz(t, F);  mp = cumtrapz(t, arrayfun(mdin, t));
P = struct('t', t, 'p0', p0, 'mdot_in', arrayfun(mdin, t), 'mdot', mdo, 'pe', pe, 'pe_over_pa', pe/pl.pa, 'F', F, ...
    'impulse', I, 'propellant', mp, 'w', w, 'separated', (pe < 0.4*pl.pa) & (w > 0), 'pl', pl);
mi = P.mdot_in;  on = mi > 0.3*max(mi);  g0 = 9.80665;
P.mdot_ox = mi*pl.OF/(1 + pl.OF);  P.mdot_fuel = mi/(1 + pl.OF);  P.OF = pl.OF*ones(size(t));  P.OF(~on) = NaN;
dpd = pl.dp_inj*N.in.p0*eta;                                              % design injector drop [Pa] (chamber p0 = eta p0_design at design flow)
mo_d = N.mdot*pl.flow_scale*pl.OF/(1 + pl.OF);  mf_d = N.mdot*pl.flow_scale/(1 + pl.OF);
P.p_ox = p0 + dpd*(P.mdot_ox/mo_d).^2;  P.p_fuel = p0 + dpd*(P.mdot_fuel/mf_d).^2;
P.cstar_meas = nan(size(t));  P.cstar_meas(on) = p0(on)*At./mi(on);  P.cstar_eff = P.cstar_meas/N.cstar;
P.Isp_inst = nan(size(t));  P.Isp_inst(on) = F(on)./(mi(on)*g0);
P.mdot_in_total = cumtrapz(t, mi);
P.exit_fun = @(tt) exit_state(tt, P, N, pl, pcrit);
Fmax = max(F);  i10 = crossing(t, F, 0.1*Fmax, 1);  i90 = crossing(t, F, 0.9*Fmax, 1);
[~, ipk] = max(F);
j90 = crossing(t(ipk:end), F(ipk:end), 0.9*Fmax, -1) ;  j10 = crossing(t(ipk:end), F(ipk:end), 0.1*Fmax, -1);
P.metrics = struct('F_peak', Fmax, 'F_steady_design', N.F, 'rise_10_90', i90 - i10, 'delay_10', i10, ...
    'fall_90_10', j10 - j90, 'total_impulse', I(end), 'impulse_ideal_square', N.F*pl.t_on, ...
    'impulse_ratio', I(end)/(N.F*pl.t_on), 'propellant_mass', mp(end), 'Isp_delivered', I(end)/(mp(end)*9.80665), ...
    'chamber_tau', V*cs/(R*T0*At), ...
    'pulse_width_half', width_half(t, F, 0.5*Fmax), 'separation_time', sum(P.separated.*[diff(t); 0]));
end

function y = trap(t, tr, ton, tf)
if t < 0, y = 0; elseif t < tr, y = t/tr; elseif t < ton, y = 1; elseif t < ton + tf, y = 1 - (t - ton)/tf; else, y = 0; end
end

function tc = crossing(t, y, level, dir)
% first time y crosses level; dir=+1 rising, -1 falling
tc = NaN;
for i = 1:numel(t)-1
    if dir > 0 && y(i) < level && y(i+1) >= level || dir < 0 && y(i) > level && y(i+1) <= level
        tc = t(i) + (level - y(i))/(y(i+1) - y(i))*(t(i+1) - t(i)); return
    end
end
end

function w = width_half(t, y, level)
i1 = crossing(t, y, level, 1);  [~, ip] = max(y);  i2 = crossing(t(ip:end), y(ip:end), level, -1);
w = i2 - i1;
end

function es = exit_state(tt, P, N, pl, pcrit)
% exit-plane state for the plume solver: blends smoothly from ambient (nozzle not flowing) to the started-nozzle state
p0 = interp1(P.t, P.p0, min(max(tt, 0), P.t(end)));
w = min(1, sqrt(max((p0 - pl.pa)/(pcrit - pl.pa), 0)));
pe = p0/jet.isentropic.p0_p(N.M_e, N.gas.gamma);
p = pl.pa + w*(pe - pl.pa);  u = w*N.u_e*pl.eta_cstar;  Te = N.T_e*pl.eta_cstar^2;
es = struct('rho', p/(N.gas.R*Te), 'u', u, 'p', p);
end
