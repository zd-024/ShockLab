function M = export_case(S, N, pa, outdir, tag, opt)
%EXPORT_CASE  Write the images and the numbers of one plume solution for the ShockLab interface.
%   M = jet.export_case(S, N, pa, outdir, tag, opt)    images <tag>_<field>.png in OUTDIR, M = metrics struct (JSON friendly).
%   opt: width [px] (default 1500), view_x [R_e] right edge of the view (default min(18, x_uni)), rmax (default min(3, r_uni)), asData (return PNG bytes as base64 instead of files)
if nargin < 6, opt = struct(); end
d = struct('width', 1500, 'view_x', [], 'rmax', [], 'asData', false);
for f = fieldnames(d)', if ~isfield(opt, f{1}) || isempty(opt.(f{1})), opt.(f{1}) = d.(f{1}); end, end
c = S.cfg;  xr = min(18, c.x_uni);  if ~isempty(opt.view_x), xr = opt.view_x; end
rmax = min(3, c.r_uni);  if ~isempty(opt.rmax), rmax = opt.rmax; end
xl = [S.x_in, xr];
Wd = opt.width;  Hd = round(Wd*2*rmax/(xl(2) - xl(1)));
V = jet.plume_view(S, N, pa);  A = jet.analyze_shocks(V);
Pm = double(V.W(:,:,4));  pmax = max(Pm(:))/1e5;
fields = {'mach', 'schlieren', 'pressure', 'temperature'};
cf = {[0 5.5], [], [0 max(1.05*pmax, 0.1)], [0 c.T0]};
fig = figure('Visible', 'off', 'Color', [0.03 0.05 0.09], 'Position', [10 10 Wd Hd], 'MenuBar', 'none', 'ToolBar', 'none', 'InvertHardcopy', 'off');
ax = axes(fig, 'Position', [0 0 1 1]);
files = struct();  data = struct();
for k = 1:numel(fields)
    jet.field_panel(ax, S, fields{k}, S.W, xl, rmax, 2, cf{k}, true);
    drawnow;  fr = getframe(fig);  im = fr.cdata;
    if opt.asData
        fn = [tempname '.png'];  imwrite(im, fn);  fid = fopen(fn, 'r');  by = fread(fid, Inf, 'uint8=>uint8');  fclose(fid);  delete(fn);
        data.(fields{k}) = ['data:image/png;base64,' matlab.net.base64encode(by)];
    else
        files.(fields{k}) = [tag '_' fields{k} '.png'];  imwrite(im, fullfile(outdir, files.(fields{k})));
    end
end
close(fig);
Fh = S.Fhist;  m = max(1, size(Fh, 1) - 300):size(Fh, 1);
Fan = N.mdot*N.u_e + (N.p_e - pa)*N.Ae;
ax_x = A.axis.x(:);  sel = ax_x >= S.x_in & ax_x <= xr;  idx = find(sel);  idx = idx(1:max(1, floor(numel(idx)/320)):end);
M = struct('pa_kpa', pa/1e3, 'pe_over_pa', N.p_e/pa, 'view', struct('x0', xl(1), 'x1', xl(2), 'rmax', rmax, 'w', Wd, 'h', Hd), ...
    'range', struct('mach', [0 5.5], 'pressure_bar', [0 cf{3}(2)], 'temperature_k', [0 c.T0]), ...
    'cells', A.cells.x(:)', 'spacing', A.cells.mean_spacing, 'pp_spacing', A.ref.L_cell/N.Re, 'mach_disk', A.mach_disk, ...
    'recovery_min', min(A.recovery.p0_ratio), 'cd', mean(Fh(m, 4))/N.mdot, 'F_cfd', mean(Fh(m, 2)), 'F_analytic', Fan, 'runtime', S.runtime, ...
    'grid', [numel(S.x) numel(S.r)], 'axis', struct('x', ax_x(idx)', 'p_over_pa', A.axis.p_over_pa(idx)', 'mach', A.axis.M(idx)'));
if opt.asData, M.images = data; else, M.files = files; end
end
