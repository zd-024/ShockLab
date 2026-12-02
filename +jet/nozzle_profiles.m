function T = nozzle_profiles(S, N, file)
%NOZZLE_PROFILES  Compare the computed flow inside the nozzle with quasi-1-D isentropic theory.
%   T = jet.nozzle_profiles(S, N, file)   Table columns: x/Re, A/At, M (solver, axis), M (1-D), p/p0 (solver, mass-flux
%   average over the core), p/p0 (1-D), T/T0 (solver, axis), T/T0 (1-D).  The 1-D theory uses the local geometric area ratio,
%   the subsonic branch upstream of the throat and the supersonic branch downstream.  Differences show the 2-D effects
%   (flow divergence, curved sonic line, staircase wall) that quasi-1-D theory neglects.  Saves a 3-panel plot if file is given.
c = S.cfg;  g = c.gamma;  W = double(S.W);  rho = W(:,:,1);  u = W(:,:,2);  v = W(:,:,3);  p = W(:,:,4);
xw = S.wall_x;  rw = S.wall_r;  ii = find(S.x >= xw(1) & S.x <= 0);
x = S.x(ii).';  rin = interp1(xw, rw, x, 'linear', rw(1));  Ar = (rin/S.Rt).^2;
Mx = nan(size(x));  Mt = Mx;  pa_ = Mx;  p1 = Mx;  Ta_ = Mx;  T1 = Mx;
for k = 1:numel(ii)
    i = ii(k);  j = find(S.r < rin(k)*0.8);                       % core: inside 80 % of the local wall radius
    Mc = hypot(u(i,1), v(i,1))/sqrt(g*p(i,1)/rho(i,1));  Mx(k) = Mc;
    w = rho(i,j).*abs(u(i,j)).*S.r(j);  pa_(k) = sum(w.*p(i,j))/sum(w)/c.p0;
    Ta_(k) = (p(i,1)/(rho(i,1)*c.R))/c.T0;
    if Ar(k) <= 1.0005, Mt(k) = 1; elseif x(k) < S.x_throat, Mt(k) = jet.isentropic.M_from_area(Ar(k), g, 'subsonic');
    else, Mt(k) = jet.isentropic.M_from_area(Ar(k), g, 'supersonic'); end
    p1(k) = 1/jet.isentropic.p0_p(Mt(k), g);  T1(k) = 1/jet.isentropic.T0_T(Mt(k), g);
end
T = table(x(:), Ar(:), Mx(:), Mt(:), pa_(:), p1(:), Ta_(:), T1(:), 'VariableNames', {'x_over_Re','A_over_At','M_solver','M_1D','p_over_p0_solver','p_over_p0_1D','T_over_T0_solver','T_over_T0_1D'});
if nargin > 2 && ~isempty(file)
    f = figure('Position', [50 50 1100 900], 'Visible', 'on');
    subplot(3,1,1); plot(x, Mx, 'LineWidth', 1.8); hold on; plot(x, Mt, '--', 'LineWidth', 1.5); xline(S.x_throat, ':'); ylabel('Mach'); grid on; legend('solver (axis)', 'quasi-1-D', 'Location', 'northwest'); title('Flow inside the nozzle: solver vs quasi-1-D isentropic theory');
    subplot(3,1,2); plot(x, pa_, 'LineWidth', 1.8); hold on; plot(x, p1, '--', 'LineWidth', 1.5); xline(S.x_throat, ':'); set(gca, 'YScale', 'log'); ylabel('p / p_0'); grid on;
    subplot(3,1,3); plot(x, Ta_, 'LineWidth', 1.8); hold on; plot(x, T1, '--', 'LineWidth', 1.5); xline(S.x_throat, ':'); ylabel('T / T_0'); xlabel('x / R_e (exit at 0)'); grid on;
    exportgraphics(f, file, 'Resolution', 200);
end
end
