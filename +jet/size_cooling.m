function C = size_cooling(N, opt)
%SIZE_COOLING  Smallest coolant flow fraction (over a few channel designs) keeping the hot wall and coolant within limits.
%   C = jet.size_cooling(N, opt)   opt as in jet.nozzle_heat plus Tc_max (coolant outlet limit, default 650 K),
%   f_grid (default 0.05:0.025:1), n_list (channel counts, default [60 100 150 200]), t_list (wall thickness [m], default [1.0 0.6]e-3).
%   f_c = coolant mass flow / total propellant mass flow.  Returns the sweep and the best feasible design.
if nargin < 2, opt = struct(); end
if ~isfield(opt, 'Tc_max'), opt.Tc_max = 650; end
if ~isfield(opt, 'f_grid'), opt.f_grid = 0.05:0.025:1; end
if ~isfield(opt, 'n_list'), opt.n_list = [60 100 150 200]; end
if ~isfield(opt, 't_list'), opt.t_list = [1.0 0.6]*1e-3; end
tw_lim = 800;  if isfield(opt, 'Tw_max'), tw_lim = opt.Tw_max; end
best = struct('f_c', Inf, 'n_ch', NaN, 't_w', NaN, 'Tw', NaN, 'Tc_out', NaN, 'Q', NaN);
rows = zeros(0,6);
for nc = opt.n_list
  for tw = opt.t_list
    for fc = opt.f_grid
        o = opt;  o.f_c = fc;  o.n_ch = nc;  o.t_w = tw;  H = jet.nozzle_heat(N, o);
        ok = H.Tw_max_actual <= tw_lim && H.T_coolant(1) <= opt.Tc_max;
        rows(end+1,:) = [nc tw fc H.Tw_max_actual H.T_coolant(1) ok]; %#ok<AGROW>
        if ok && fc < best.f_c, best = struct('f_c', fc, 'n_ch', nc, 't_w', tw, 'Tw', H.Tw_max_actual, 'Tc_out', H.T_coolant(1), 'Q', H.Q_total); end
        if ok, break, end                                          % smallest f_c for this channel design found
    end
  end
end
C = struct('rows', rows, 'best', best, 'Tw_limit', tw_lim, 'Tc_limit', opt.Tc_max, 'feasible', isfinite(best.f_c));
if ~C.feasible, [~, i] = min(rows(:,4)); C.closest = rows(i,:); end
end
