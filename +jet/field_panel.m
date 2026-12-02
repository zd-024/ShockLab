function cb = field_panel(ax, S, field, W, xl, rmax, up, cfix, clean)
%FIELD_PANEL  Draw one flow field of a nozzle_solve result into the axes AX, mirrored about the axis, with the nozzle wall on top.
%   cb = jet.field_panel(ax, S, field, W, xl, rmax, up)
%   field 'mach' | 'schlieren' | 'pressure' | 'temperature' | 'mesh' (cell edges, every edge drawn);  W state (nx x nr x 4, default S.W);  xl = [xmin xmax] in R_e;
%   rmax radial extent in R_e (use <= r_uni so the grid is uniform);  up spline upsampling factor (default 3).
if nargin < 4 || isempty(W), W = S.W; end
if nargin < 5, xl = [S.x_in, 18]; end
if nargin < 6, rmax = 3; end
if nargin < 7, up = 3; end
if nargin < 8, cfix = []; end
if nargin < 9, clean = false; end
c = S.cfg;  g = c.gamma;  W = double(W);
rho = W(:,:,1);  u = W(:,:,2);  v = W(:,:,3);  p = W(:,:,4);  cb = [];
if strcmp(field, 'mesh')
    xe = S.xf(S.xf >= xl(1) - 1e-9 & S.xf <= xl(2) + 1e-9);  re_ = S.rf(S.rf <= rmax + 1e-9);
    cla(ax);  hold(ax, 'on');
    for sg = [1 -1]
        plot(ax, [xe; xe], sg*[0; re_(end)]*ones(1, numel(xe)), 'Color', [0.45 0.55 0.75], 'LineWidth', 0.3);
        plot(ax, [xl(1); xl(2)]*ones(1, numel(re_)), sg*[re_; re_], 'Color', [0.45 0.55 0.75], 'LineWidth', 0.3);
    end
    xw = [S.x_in, S.wall_x];  rw = [S.Rc, S.wall_r];  tw = S.wall_thick;
    for sg = [1 -1]
        patch(ax, [xw, fliplr(xw)], sg*[rw, fliplr(rw) + tw], [0.35 0.35 0.38], 'EdgeColor', 'k', 'LineWidth', 1.2);
    end
    axis(ax, 'image');  xlim(ax, xl);  ylim(ax, [-rmax rmax]);  xlabel(ax, 'x / R_e  (exit plane at 0)');  ylabel(ax, 'r / R_e');
    return
end
switch field
    case 'mach',        F = hypot(u, v)./sqrt(g*p./rho);  cl = [0 max(F(~S.solid))];  if ~isempty(cfix), cl = cfix; end,  cm = turbo(256);  lab = 'Mach number';
    case 'pressure',    F = p/1e5;  cl = [0 max(F(~S.solid))];  if ~isempty(cfix), cl = cfix; end,  cm = turbo(256);  lab = 'pressure [bar]';
    case 'temperature', F = p./(rho*c.R);  cl = [0 c.T0];  if ~isempty(cfix), cl = cfix; end,  cm = hot(256);  lab = 'static temperature [K]';
    otherwise
        gx = zeros(size(rho));  gr = gx;
        gx(2:end-1,:) = (rho(3:end,:) - rho(1:end-2,:))./(S.x(3:end).' - S.x(1:end-2).');
        gr(:,2:end-1) = (rho(:,3:end) - rho(:,1:end-2))./(S.r(3:end) - S.r(1:end-2));
        G = hypot(gx, gr);  G(S.solid) = 0;  gm = max(G(:));  if ~isempty(cfix), gm = cfix(1); end,  G = min(G/(0.12*gm), 1).^0.5;  F = 1 - G;  cl = [0 1];  cm = gray(256);  lab = '';
        if clean, rp = linspace(0, 1, 256).';  cm = flipud([0.02 + 0.80*rp.^1.2, 0.05 + 0.93*rp.^1.1, 0.10 + 0.90*rp.^0.8]); end
end
ix = find(S.x >= xl(1) & S.x <= xl(2));  jx = find(S.r <= rmax);
xs = S.x(ix);  rs = S.r(jx);  Fi = F(ix, jx);
xi = linspace(xs(1), xs(end), round(numel(xs)*up));  ri = linspace(rs(1), rs(end), round(numel(rs)*up));
Fu = interp2(rs, xs(:), Fi, ri, xi(:), 'spline');
FF = [flipud(Fu.'); Fu.'];  rr = [-fliplr(ri), ri];
cla(ax);  imagesc(ax, xi, rr, FF, cl);  set(ax, 'YDir', 'normal');  colormap(ax, cm);  axis(ax, 'image');  hold(ax, 'on');
xw = [S.x_in, S.wall_x];  rw = [S.Rc, S.wall_r];  tw = S.wall_thick;
for sg = [1 -1]
    if clean
        patch(ax, [xw, fliplr(xw)], sg*[rw, fliplr(rw) + tw], [0.50 0.57 0.68], 'EdgeColor', [0.80 0.88 1], 'LineWidth', 1.4);
    else
        patch(ax, [xw, fliplr(xw)], sg*[rw, fliplr(rw) + tw], [0.35 0.35 0.38], 'EdgeColor', 'k', 'LineWidth', 1.2);
        plot(ax, xw, sg*rw, 'k', 'LineWidth', 1.6);
    end
end
if clean, xlim(ax, xl);  ylim(ax, [-rmax rmax]);  axis(ax, 'normal');  axis(ax, 'off');  ax.Position = [0 0 1 1];  return, end
plot(ax, xl, [0 0], 'k:', 'LineWidth', 0.5);
xline(ax, S.x_throat, '--', 'Color', [1 1 1], 'LineWidth', 1);  xline(ax, 0, ':', 'Color', [1 1 1]*0.2, 'LineWidth', 1);
xlim(ax, xl);  ylim(ax, [-rmax rmax]);  xlabel(ax, 'x / R_e  (exit plane at 0)');  ylabel(ax, 'r / R_e');
if ~isempty(lab), cb = colorbar(ax); cb.Label.String = lab; else, colorbar(ax, 'off'); end
end
