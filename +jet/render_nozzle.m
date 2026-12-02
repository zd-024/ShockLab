function render_nozzle(S, N, file, opt)
%RENDER_NOZZLE  Two-panel picture of a nozzle + plume solution with the nozzle geometry drawn on top.
%   jet.render_nozzle(S, N, file, opt)    S from jet.nozzle_solve, N from jet.size_nozzle
%   opt: field 'mach' (default) | 'schlieren' | 'pressure' | 'temperature';  W (state, default S.W);  title;  dpi (250);
%        x_view (downstream extent in Re, default 18);  r_view (radial extent in Re, default 3.2);  up (upsampling, 3)
%   Top panel: the nozzle interior (chamber, convergent section, throat, divergent section, lip) with stations marked.
%   Bottom panel: the exhaust plume, mirrored about the axis, with the wall drawn.  The wall is the true contour from the sizer.
if nargin < 4, opt = struct(); end
d = struct('field', 'mach', 'W', S.W, 'title', '', 'dpi', 250, 'x_view', 18, 'r_view', 3.0, 'up', 3);
for f = fieldnames(d)', if ~isfield(opt, f{1}), opt.(f{1}) = d.(f{1}); end, end
c = S.cfg;  g = c.gamma;  W = double(opt.W);
fig = figure('Visible','on','Units','pixels','Position',[40 40 1700 1000]);
tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
ax1 = nexttile(tl);  jet.field_panel(ax1, S, opt.field, opt.W, [S.x_in, 1.0], 1.45, opt.up);
title(ax1, sprintf('Nozzle interior   (A_e/A_t = %.2f,  R_t = %.1f mm,  R_e = %.1f mm,  design p_e/p_a = %.2f)', N.eps, N.Rt*1e3, N.Re*1e3, N.pe_over_pa));
st = {(S.x_in + S.wall_x(1))/2, 'chamber', 1.38; (S.wall_x(1) + S.x_throat)/2, 'convergent', 1.22; S.x_throat, 'THROAT', 1.38; S.x_throat/2, 'divergent', 1.38; 0, 'EXIT', 1.38};
for k = 1:size(st,1)
    text(ax1, st{k,1}, st{k,3}, st{k,2}, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'BackgroundColor', [1 1 1 0.75], 'Margin', 1);
end
ax2 = nexttile(tl);  jet.field_panel(ax2, S, opt.field, opt.W, [S.x_in, opt.x_view], opt.r_view, opt.up);
title(ax2, opt.title, 'Interpreter', 'none');
exportgraphics(fig, file, 'Resolution', opt.dpi);
end
