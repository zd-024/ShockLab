function I = render_schlieren(S, file, opt)
%RENDER_SCHLIEREN  High-resolution numerical schlieren of an axisymmetric plume solution, mirrored about the axis.
%   I = jet.render_schlieren(S, file, opt)
%   opt: W (state to draw, default S.W), up (spline upsampling factor, default 4), gain (contrast, default 0.12),
%        gamma (display exponent, default 0.5), title (string), dpi (default 300), mode 'schlieren' (default) or 'mach'.
%   Numerical schlieren = |grad rho| / rho_ref, shown dark on light.  The field is spline-interpolated before display so shock
%   lines and the slip layer are drawn smoothly instead of as individual cells; it adds no information beyond the solver grid.
if nargin < 3, opt = struct(); end
d = struct('W', S.W, 'up', 4, 'gain', 0.12, 'gamma', 0.5, 'title', '', 'dpi', 300, 'mode', 'schlieren');
for f = fieldnames(d)', if ~isfield(opt, f{1}), opt.(f{1}) = d.(f{1}); end, end
c = S.cfg;  Re = c.Re;  W = double(opt.W);
rho = W(:,:,1);  u = W(:,:,2);  v = W(:,:,3);  p = W(:,:,4);
x = S.x;  r = S.r;  dx = S.dx/Re;  dr = S.dr/Re;
if strcmp(opt.mode, 'mach')
    F = hypot(u, v)./sqrt(c.gamma*p./rho);  cl = [0 max(F(:))];  cm = turbo(256);  lab = 'Mach number';
else
    gx = zeros(size(rho));  gr = gx;
    gx(2:end-1,:) = (rho(3:end,:) - rho(1:end-2,:))/(2*dx);  gr(:,2:end-1) = (rho(:,3:end) - rho(:,1:end-2))/(2*dr);
    G = hypot(gx, gr);  G = G/(max(G(:))*opt.gain);  G = min(G, 1).^opt.gamma;
    F = 1 - G;  cl = [0 1];  cm = gray(256);  lab = '';
end
% spline upsampling, then mirror about the axis
xi = linspace(x(1), x(end), round(numel(x)*opt.up));  ri = linspace(r(1), r(end), round(numel(r)*opt.up));
Fi = interp2(r, x(:), F, ri, xi(:), 'cubic');
if ~strcmp(opt.mode, 'mach'), Fi = min(max(Fi, 0), 1); end
Ff = [flipud(Fi.'); Fi.'];  rr = [-fliplr(ri), ri];
I = Ff;
fig = figure('Visible','on','Units','pixels','Position',[50 50 1800 round(1800*(max(rr)-min(rr))/(xi(end)-xi(1))*1.0)+140]);
ax = axes(fig);  imagesc(ax, xi, rr, Ff, cl);  set(ax, 'YDir', 'normal');  colormap(ax, cm);  axis(ax, 'image');
xlabel(ax, 'x / R_e');  ylabel(ax, 'r / R_e');  title(ax, opt.title, 'Interpreter', 'none');
if ~isempty(lab), cb = colorbar(ax); cb.Label.String = lab; end
exportgraphics(fig, file, 'Resolution', opt.dpi);
end
