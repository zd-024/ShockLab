function shocklab(varargin)
%SHOCKLAB  Interactive thermodynamics virtual laboratory (AME 310): one app, five steps.
%   Run  shocklab  from the project folder.  1 Setup (size the nozzle live)  2 Steady state (axisymmetric Euler plume, watched
%   while it converges)  3 Ignition (start-up transient, CFD against the 0-D chamber model, live data)  4 Cooling (finite-element
%   thermal map of the wall)  5 Results (theory, numbers and an exportable report).  The interface is ui/index.html shown in a
%   uihtml component; this file is the solver bridge.  shocklab('selftest') exercises every handler without a person.
here = fileparts(mfilename('fullpath'));  addpath(here);
istest = ~isempty(varargin) && strcmp(varargin{1}, 'selftest');
[~, in0] = jet.engine_ref();
st = struct('in', in0, 'N', [], 'stop', false, 'busy', false, 'rf', [], 'St', struct('alt', {}, 'S', {}), 'Sig', [], 'IgTfin', [], 'parts', {{}});
if ~istest
    fig = uifigure('Name', 'ShockLab', 'Position', [40 30 1400 820], 'Color', [0.02 0.04 0.07]);
    icf = fullfile(here, 'shocklab_icon.png');  if exist(icf, 'file'), fig.Icon = icf; end
    if ~istest, fig.WindowState = 'maximized'; end
    g0 = uigridlayout(fig, [1 1], 'Padding', 0);
    hx = uihtml(g0, 'HTMLSource', fullfile(here, 'ui', 'index.html'), 'HTMLEventReceivedFcn', @onEvent);
    fig.CloseRequestFcn = @(~,~) delete(fig);
end
if istest
    fprintf('SHOCKLAB SELFTEST\n');
    onEvent([], struct('HTMLEventName', 'msg', 'HTMLEventData', struct('type', 'ready', 'data', [])));  fprintf('  ready ok\n');
    r = doSize(in0);  fprintf('  size ok: Me %.2f eps %.2f\n', r.M_e, r.eps);
    c = doSteady(struct('alt', 10, 'res', 'preview', 'nfl', 1), 0, 1);  fprintf('  steady ok: F %.0f N (analytic %.0f), %d images\n', c.F_cfd, c.F_analytic, numel(fieldnames(c.src)));
    q = doCool(struct('mat', 'Copper alloy', 'tw', 1.0, 'fc', 0.5, 'nch', 100, 'tburn', 5, 'alt', 10, 'src', 'steady'));  fprintf('  cooling ok: Tmax %.0f K, FEM %dx%dx%d\n', q.Tmax_ss, q.dims);  fprintf('  audit: Qhot %.1f kW, Qcold %.1f kW, Qenth %.1f kW, closure %.2f %%, Tc_out %.0f K\n', q.audit.Qhot/1e3, q.audit.Qcold/1e3, q.audit.Qenth/1e3, q.audit.closure, q.audit.Tc_out);
    ig = doIgnite(struct('tv', 2, 'Lstar', 1, 'alt', 0, 'res', 'preview'));  fprintf('  ignition ok: %d frames, CFD pts %d\n', numel(ig.frames_m), numel(ig.cfd.t_ms));
    q2 = doCool(struct('mat', 'Copper alloy', 'tw', 1.0, 'fc', 0.5, 'nch', 100, 'tburn', 5, 'alt', 0, 'src', 'ignition'));  fprintf('  ignition heat ok: peak wall %.1f K, peak throat flux %.1f MW/m2, %d frames\n', q2.Tmax_ss, q2.Q_throat/1e6, q2.nk);
    rf0 = doFire(struct('gas', 'Hot products, methane/O2 (generic)', 'p0', 4e6, 'pa', 60e3, 'F', 1e4, 'type', 'bell', 'alpha', 8, 'eps', 15, 'mat', 'Copper alloy', 'tw', 1, 'fc', 0.5, 'nch', 100));  fprintf('  fire ok: Isp %.1f s, Twmax %.0f K, Tc_out %.0f K, margin %.2f\n', rf0.Isp, rf0.Twmax, rf0.Tc_out, rf0.smargin);
    ra = doAuto(struct('mat', 'Copper alloy', 'tw', 0.5, 'tburn', 5, 'alt', 10));  fprintf('  autosize ok=%d: fc %.2f, nch %d, Tmax %.0f K\n', ra.ok, ra.fc, ra.nch, ra.Tmax);
    pkq = st.Sig.pk;  fprintf('  fields ok: %d bytes density, stats %s\n', numel(pkq.pack(st.Sig.S.frames{50}, 'density')), mat2str(round(pkq.stats(st.Sig.S.frames{50}), 2)));
    qb = doVideoThermal(struct('mat', 'Copper alloy', 'tw', 0.5, 'fc', 0.5, 'nch', 400, 'tburn', 5, 'alt', 0));  fprintf('  video thermal ok: ign peak %.0f K -> burn peak %.0f K\n', qb.ign.Tmax_ss, qb.burn.Tmax_ss);
    fprintf('SHOCKLAB SELFTEST PASSED\n');  return
end

    function onEvent(~, e)
        if ~strcmp(e.HTMLEventName, 'msg'), return, end
        m = e.HTMLEventData;  d = [];  if isfield(m, 'data'), d = m.data; end
        try
            switch m.type
                case 'ready'
                    mats = {'Copper alloy', 'Stainless steel 304', 'Inconel 718'};
                    out = struct('defaults', rmfield(st.in, intersect({'eps', 'T0', 'CR'}, fieldnames(st.in))), 'gases', {jet.gas_library()}, 'materials', {mats});
                    gf = fullfile(prefdir, 'shocklab_game.json');  if exist(gf, 'file'), try, out.game = fileread(gf); catch, end, end
                    reply('init', out);
                case 'gameSave'
                    try, fid = fopen(fullfile(prefdir, 'shocklab_game.json'), 'w', 'n', 'UTF-8');  fwrite(fid, jsonencode(d), 'char');  fclose(fid);  catch, end
                case 'fire', reply('fireResult', doFire(d));
                case 'size',   reply('size', doSize(d));
                case 'cool',   q = doCool(d);  if isfield(d, 'gtag'), q.gtag = d.gtag;  end,  reply('cool', q);
                case 'autosize', reply('autosize', doAuto(d));
                case 'steady', gm_ = isfield(d, 'gtag');  if ~gm_, busy(true, 'Steady-state solve'); end,  c = doSteady(d, 0, 1);  if ~gm_, busy(false); end,  if ~isempty(c), if gm_, c.gtag = d.gtag; end, reply('steadyDone', c); end
                case 'sweep'
                    alts = [0 10 20 40];  busy(true, 'Altitude sweep');
                    for k = 1:numel(alts)
                        dd = d;  dd.alt = alts(k);  c = doSteady(dd, (k-1)/numel(alts), 1/numel(alts));
                        if isempty(c), break, end,  reply('sweepCase', c);
                    end
                    busy(false);
                case 'ignite', busy(true, 'Ignition transient');  ig = doIgnite(d);  busy(false);  if ~isempty(ig), reply('igDone', ig);  sendExtras(); end
                case 'vidThermal', busy(true, 'Thermal data for the video');  reply('vidThermal', doVideoThermal(d));  busy(false);
                case 'vidChunk', saveVideoChunk(d);
                case 'cancel', st.stop = true;
                case 'saveReport'
                    od = fullfile(here, 'results');  if ~exist(od, 'dir'), mkdir(od); end
                    fn = fullfile(od, 'ShockLab_report.html');  fid = fopen(fn, 'w', 'n', 'UTF-8');  fwrite(fid, d, 'char');  fclose(fid);
                    reply('status', ['Report saved: ' fn]);  try, web(fn, '-browser'); catch, end
            end
        catch err
            busy(false);  reply('status', ['Error: ' err.message]);  warning('shocklab:handler', '%s', err.message);
        end
    end

    function reply(t, d), if istest, return, end,  sendEventToHTMLSource(hx, 'msg', struct('type', t, 'data', d)); end
    function busy(b, msg), st.busy = b;  if b, reply('busy', msg); else, reply('busy', false); end, end

    function in = fullIn(d)
        in = st.in;
        if nargin > 0 && isstruct(d)
            for f = {'gas', 'p0', 'pa', 'F', 'type', 'alpha'}, if isfield(d, f{1}), in.(f{1}) = d.(f{1}); end, end
        end
        in.eps = 'optimal';  G = jet.gas_library(in.gas);  in.T0 = G.T0_default;  in.CR = 4;
    end

    function r = doSize(d)
        in = fullIn(d);  N = jet.size_nozzle(in);  st.in = in;  st.N = N;
        k = unique(round(linspace(1, numel(N.x), min(160, numel(N.x)))));
        r = struct('x', N.x(k).', 'r', N.r(k).', 'eps', N.eps, 'M_e', N.M_e, 'p_e', N.p_e, 'u_e', N.u_e, 'mdot', N.mdot, 'Isp', N.Isp, 'At', N.At, 'Ae', N.Ae, ...
            'Rt', N.Rt, 'Re', N.Re, 'cstar', N.cstar, 'F_check', N.F_check, 'gamma', N.gas.gamma, 'T0', in.T0, 'p0', in.p0, 'F', in.F, 'pa', in.pa, 'type', in.type);
    end

    % ---------------------------------------------------------------- mission game: re-check a design with the real sizing and cooling model
    function r = doFire(d)
        in = st.in;  for f = {'gas', 'p0', 'pa', 'F', 'type', 'alpha', 'eps'}, if isfield(d, f{1}), in.(f{1}) = d.(f{1}); end, end
        G = jet.gas_library(in.gas);  in.T0 = G.T0_default;  in.CR = 4;
        N = jet.size_nozzle(in);
        mats = struct('n', {'Copper alloy', 'Stainless steel 304', 'Inconel 718'}, 'k', {300, 20, 15}, 'Tlim', {800, 1100, 1250});
        mt = mats(find(strcmp({mats.n}, d.mat), 1));  if isempty(mt), mt = mats(1); end
        [cv, Tcin, ~] = coolantOf(in.gas);
        o = struct('k_w', mt.k, 't_w', d.tw*1e-3, 'Tw_max', mt.Tlim, 'cp_c', cv(1), 'rho_c', cv(2), 'mu_c', cv(3), 'k_c', cv(4), 'Tc_in', Tcin, 'f_c', d.fc, 'n_ch', d.nch);
        H = jet.nozzle_heat(N, o);  mm = matProps(d.mat);
        dT = H.Q_throat_flux*d.tw*1e-3/mt.k;  sig = mm.E*mm.alpha*dT/(2*(1 - mm.nu));  Twm = H.Tw_max_actual;  sy = max(mm.sy0 - mm.dsy*(Twm - 300), 0.1*mm.sy0);
        r = struct('Isp', N.Isp, 'eps', N.eps, 'p_e', N.p_e, 'mdot', N.mdot, 'Twmax', Twm, 'Tc_out', Tcin + H.dT_coolant, 'q_throat', H.Q_throat_flux, 'sigma', sig/1e6, 'sy', sy/1e6, 'smargin', sy/max(sig, 1));
    end

    function ensureN(), if isempty(st.N), doSize([]); end, end

    % ---------------------------------------------------------------- steady state
    function c = doSteady(d, f0, fw)
        gtg = '';  if isfield(d, 'gtag'), gtg = d.gtag;  end
        ensureN();  N = st.N;  in = st.in;  pa = jet.isa(d.alt);  nfl = 2;  if isfield(d, 'nfl'), nfl = d.nfl; end
        res = 'preview';  if isfield(d, 'res'), res = d.res; end
        cfg = jet.plume_cfg(N, in, pa, res, nfl);  st.stop = false;
        rf = renderer(cfg, N, 1500, 'jpg');
        last = 0;  tflow = 17*N.Re/N.u_e;  minfl = 5;  if isfield(d, 'minfl'), minfl = d.minfl; end
        Mprev = [];  tprev = -Inf;  cerr = NaN;  tstop = NaN;  gm = N.gas.gamma;
        function stop = cbS(f, t, W, Fh)
            % steady-state test: the start-up jet head and acoustic front are slow, so run until the axis Mach profile has stopped changing
            Wd = double(W);  Mx = squeeze(hypot(Wd(:, 1, 2), Wd(:, 1, 3))./sqrt(gm*Wd(:, 1, 4)./max(Wd(:, 1, 1), 1e-6)));
            if t - tprev >= 0.5*tflow
                if ~isempty(Mprev) && numel(Mprev) == numel(Mx), cerr = max(abs(Mx - Mprev)); end
                Mprev = Mx;  tprev = t;
            end
            conv_ok = isfinite(cerr) && cerr < 0.06 && t >= minfl*tflow;
            if conv_ok && isnan(tstop), tstop = t/tflow;  end
            pt = [f, Fh(end, 2), Fh(end, 3)];  msg = sprintf('Alt %.0f km: %.1f flow-throughs, axis Mach change %s', d.alt, t/tflow, ternary(isfinite(cerr), sprintf('%.3f', cerr), '--'));  img = '';
            if toc(rf.t0) - last > 1.0, img = rf.draw(W, 'mach');  last = toc(rf.t0); end
            reply('steadyProg', struct('frac', f0 + fw*f, 'msg', msg, 'pt', pt, 'img', img, 'alt', d.alt, 'gtag', gtg));  if ~istest, drawnow limitrate; end,  stop = st.stop || conv_ok;
        end
        S = jet.nozzle_solve(cfg, @cbS);  rf.close();
        if st.stop, c = [];  return, end
        kk = find([st.St.alt] == d.alt, 1);  if isempty(kk), kk = numel(st.St) + 1; end,  st.St(kk) = struct('alt', d.alt, 'S', S);
        reply('progress', struct('frac', f0 + fw*0.97, 'msg', 'Rendering images'));
        M = jet.export_case(S, N, pa, tempdir, 'live', struct('asData', true));
        c = M;  c.src = M.images;  c = rmfield(c, 'images');  c.alt = d.alt;  c.res = res;
        Fh = S.Fhist;  k = unique(round(linspace(1, size(Fh, 1), min(150, size(Fh, 1)))));
        c.conv = struct('f', Fh(k, 1).'/Fh(end, 1), 'F', Fh(k, 2).', 'mdot', Fh(k, 3).');
        c.mdot_in = mean(Fh(max(1, end-300):end, 3));  c.tflow = tflow;  c.nflow_run = S.t/tflow;  c.axis_change = cerr;  c.converged = isfinite(tstop);
    end

    % ---------------------------------------------------------------- ignition transient
    function ig = doIgnite(d)
        ensureN();  N = st.N;  in = st.in;  pa = jet.isa(d.alt);  tv = d.tv*1e-3;  Ls = d.Lstar;
        P = jet.pulse_response(N, struct('t_on', 1, 't_end', 1.1, 't_valve', tv, 'Lstar', Ls, 'pa', pa));
        tau = P.metrics.chamber_tau;  tflow = 17*N.Re/N.u_e;  tend = tv + 3*tau + 3*tflow;
        jj = find(P.t <= tend*1.02);  jj = jj(unique(round(linspace(1, numel(jj), min(220, numel(jj))))));
        model = struct('t_ms', P.t(jj).'*1e3, 'F', P.F(jj).', 'p0', P.p0(jj).', 'mdot', P.mdot(jj).');
        Fd = N.mdot*N.u_e + (N.p_e - pa)*N.Ae;
        cfg = jet.plume_cfg(N, in, pa, d.res, 1);  cfg.n_frames = 100;  cfg.t_end = tend;  cfg.t_ramp = 1e-9;
        cfg.p0_fun = @(tt) interp1(P.t, P.p0, min(max(tt, 0), P.t(end)));
        pk = packer(cfg);
        reply('igModel', struct('model', model, 'grid', pk.grid, 't_end_ms', tend*1e3, 'F_design', Fd, 'p0_design', in.p0, 'mdot_design', N.mdot, 'tau_ms', tau*1e3, 'tflow_ms', tflow*1e3, 'pa_kpa', pa/1e3));
        st.stop = false;  t0 = tic;  last = -1;
        function stop = cbI(f, t, W, Fh)
            img = '';  if toc(t0) - last > 0.25, img = struct('m', pk.pack(W, 'mach'), 'd', pk.pack(W, 'density'), 'p', pk.pack(W, 'pressure'), 't', pk.pack(W, 'temperature'), 's', pk.pack(W, 'schlieren'));  last = toc(t0); end
            reply('igProg', struct('frac', f, 'msg', sprintf('Solving start-up flow %d%%', round(100*f)), 'pt', [t*1e3, Fh(end, 2), Fh(end, 5), Fh(end, 3), pk.stats(W)], 'img', img));  if ~istest, drawnow limitrate; end,  stop = st.stop;
        end
        S = jet.nozzle_solve(cfg, @cbI);
        if st.stop, ig = [];  return, end
        st.Sig = struct('S', S, 'E', {cell(1, numel(S.frames))}, 'alt', d.alt, 'pk', pk);
        Fh = S.Fhist;  k = unique(round(linspace(1, size(Fh, 1), min(400, size(Fh, 1)))));
        nf = numel(S.frames);  fm = cell(1, nf);  fs = cell(1, nf);
        for q = 1:nf
            fm{q} = pk.pack(S.frames{q}, 'mach');  fs{q} = pk.pack(S.frames{q}, 'schlieren');
        end
        fst = zeros(nf, 7);  for q = 1:nf, fst(q, :) = pk.stats(S.frames{q});  end
        ig = struct('model', model, 'ex', struct('t_ms', S.t_frames(:).'*1e3, 'v', fst), 'cfd', struct('t_ms', Fh(k, 1).'*1e3, 'F', Fh(k, 2).', 'p_ch', Fh(k, 5).', 'mdot', Fh(k, 3).'), 'frames_m', {fm}, 'frames_s', {fs}, ...
            't_frames_ms', S.t_frames(:).'*1e3, 't_end_ms', tend*1e3, 'F_design', Fd, 'p0_design', in.p0, 'mdot_design', N.mdot, 'tau_ms', tau*1e3, 'tflow_ms', tflow*1e3, ...
            'pa_kpa', pa/1e3, 'metrics', numericOnly(P.metrics));
    end

    % uniform-grid uint8 field packer for the HTML canvas (smooth spline resample, drawn client-side)
    function o = numericOnly(s)
        o = struct();  f = fieldnames(s);
        for i = 1:numel(f), v = s.(f{i});  if isnumeric(v) && isscalar(v) && isfinite(v), o.(f{i}) = double(v); end, end
    end
    function pk = packer(cfg)
        c2 = cfg;  c2.max_steps = 1;  S0 = jet.nozzle_solve(c2);
        rmax = min(2.5, cfg.r_uni);  xl = [S0.x_in, 14];
        ix = find(S0.x >= xl(1) & S0.x <= xl(2));  jx = find(S0.r <= rmax);
        xs = S0.x(ix);  rs = S0.r(jx);  nxo = 320;  nro = 64;
        xi = linspace(xs(1), xs(end), nxo);  ri = linspace(rs(1), rs(end), nro);
        kw = unique(round(linspace(1, numel(S0.wall_x), min(120, numel(S0.wall_x)))));
        rhohi = cfg.p0/(cfg.R*cfg.T0);  rg = struct('M', [0 5.5], 'rho', [0.01 rhohi], 'p', [2e3 cfg.p0], 'T', [0 cfg.T0]);
        iex = find(S0.x > 0, 1);  jex = S0.r <= 1;  xc = S0.x_in + 0.4*(S0.x_throat - S0.x_in);  ich = find(S0.x >= xc, 1);  ith = find(S0.x >= S0.x_throat, 1);
        pk = struct('pack', @pack, 'stats', @stats, 'grid', struct('nx', nxo, 'nr', nro, 'x0', xs(1), 'x1', xs(end), 'r1', rs(end), 'x_in', S0.x_in, 'Rc', S0.Rc, 'tw', S0.wall_thick, ...
            'wall_x', S0.wall_x(kw), 'wall_r', S0.wall_r(kw), 'ranges', rg));
        function b64 = pack(W, kind)
            W = double(W);  rho = max(W(:,:,1), 1e-6);  u = W(:,:,2);  v = W(:,:,3);  p = max(W(:,:,4), 1);  g = cfg.gamma;
            lg = @(q, r) (log10(q) - log10(r(1)))/(log10(r(2)) - log10(r(1)));
            switch kind
                case 'mach',        F = hypot(u, v)./sqrt(g*p./rho)/5.5;
                case 'density',     F = lg(rho, rg.rho);
                case 'pressure',    F = lg(p, rg.p);
                case 'temperature', F = p./(rho*cfg.R)/cfg.T0;
                otherwise
                    gx = zeros(size(rho));  gr = gx;
                    gx(2:end-1,:) = (rho(3:end,:) - rho(1:end-2,:))./(S0.x(3:end).' - S0.x(1:end-2).');
                    gr(:,2:end-1) = (rho(:,3:end) - rho(:,1:end-2))./(S0.r(3:end) - S0.r(1:end-2));
                    G = hypot(gx, gr);  G(S0.solid) = 0;  F = min(G/(0.12*max(G(:)) + eps), 1).^0.5;
            end
            Fu = interp2(rs, xs(:), F(ix, jx), ri, xi(:), 'spline');
            Q = uint8(255*min(max(Fu, 0), 1));
            b64 = char(matlab.net.base64encode(reshape(Q, [], 1)));
        end
        function v = stats(W)                      % [exit Mach, exit p, exit T, chamber rho, chamber T, peak Mach, throat-axis p]
            W = double(W);  rho = max(W(:,:,1), 1e-6);  u = W(:,:,2);  vv = W(:,:,3);  p = W(:,:,4);  Tg = p./(rho*cfg.R);  Mg = hypot(u, vv)./sqrt(cfg.gamma*p./rho);
            v = [mean(Mg(iex, jex)), mean(p(iex, jex)), mean(Tg(iex, jex)), rho(ich, 1), Tg(ich, 1), max(Mg(~S0.solid)), p(ith, 1)];
        end
    end

    % ---------------------------------------------------------------- cooling: CFD heat loads + regenerative coolant + finite-element wall
    function q = doCool(d)
        q = doCool0(d);  mt = matProps(d.mat);  [~, ~, cn] = coolantOf(st.in.gas);
        q.stress = thermStress(q, mt);  q.Tc_lim = coolantLimit(cn);  q.Tc_name = cn;  q.matinfo = struct('E', mt.E/1e9, 'alpha', mt.alpha*1e6, 'nu', mt.nu, 'sy300', mt.sy0/1e6);
    end

    function mt = matProps(nm)
        % typical handbook values (room-temperature modulus, mean expansion, Poisson ratio, yield and its linear fall-off with temperature)
        M = struct('n', {'Copper alloy', 'Stainless steel 304', 'Inconel 718'}, 'E', {117e9, 193e9, 200e9}, 'alpha', {17e-6, 17.3e-6, 13e-6}, 'nu', {0.34, 0.29, 0.29}, 'sy0', {300e6, 215e6, 1000e6}, 'dsy', {0.40e6, 0.15e6, 0.35e6});
        mt = M(find(strcmp({M.n}, nm), 1));  if isempty(mt), mt = M(1); end
    end

    function sr = thermStress(q, mt)
        % through-wall temperature difference dT gives a thermal stress  sigma = E*alpha*dT / (2*(1-nu))  (hot face in compression)
        T = reshape(q.T, q.dims);  dT = squeeze(T(1, :, :) - T(end, :, :));  [dTm, ij] = max(dT(:));  [js, ~] = ind2sub(size(dT), ij);
        Th = squeeze(T(1, js, :));  [~, kk] = max(squeeze(T(1, js, :)) - squeeze(T(end, js, :)));  Thot = Th(kk);
        sig = mt.E*mt.alpha*dTm/(2*(1 - mt.nu));  sy = max(mt.sy0 - mt.dsy*(Thot - 300), 0.1*mt.sy0);
        sr = struct('dT', dTm, 'sigma', sig/1e6, 'sy', sy/1e6, 'margin', sy/max(sig, 1), 'Thot', Thot, 'x_mm', 1e3*(q.x(js) - q.x(find(q.r == min(q.r), 1))));
    end

    function L = coolantLimit(nm)
        nm = lower(nm);  if contains(nm, 'kerosene') || contains(nm, 'rp'), L = 560;  elseif contains(nm, 'methane'), L = 700;  else, L = 900;  end
    end

    function q = doCool0(d)
        ensureN();  N = st.N;
        mats = struct('n', {'Copper alloy', 'Stainless steel 304', 'Inconel 718'}, 'k', {300, 20, 15}, 'rho', {8900, 8000, 8190}, 'cp', {385, 500, 435}, 'Tlim', {800, 1100, 1250});
        mt = mats(find(strcmp({mats.n}, d.mat), 1));  if isempty(mt), mt = mats(1); end
        [cv, Tcin, cname] = coolantOf(st.in.gas);
        o = struct('k_w', mt.k, 't_w', d.tw*1e-3, 'Tw_max', mt.Tlim, 'cp_c', cv(1), 'rho_c', cv(2), 'mu_c', cv(3), 'k_c', cv(4), 'Tc_in', Tcin, 'f_c', d.fc, 'n_ch', d.nch);
        mode = 'steady';  if isfield(d, 'src'), mode = d.src; end
        if strcmp(mode, 'ignition') && ~isempty(st.Sig)
            q = coolIgnition(N, o, mt, d);
        else
            S = [];  if ~isempty(st.St), [~, kk] = min(abs([st.St.alt] - d.alt));  S = st.St(kk).S;  q0 = st.St(kk).alt;  end
            if ~isempty(S), o.E = jet.cfd_wall_state(S, S.W, N);  srcname = sprintf('CFD steady plume (%.0f km)', q0);
            else, srcname = '1-D Bartz estimate (run the steady state for CFD loads)'; end
            H = jet.nozzle_heat(N, o);
            fo = struct('k_w', mt.k, 'rho_w', mt.rho, 'cp_w', mt.cp, 't_w', d.tw*1e-3, 't_end', d.tburn, 'n_s', 90, 'n_y', 10, 'n_t', 40);
            if isfield(d, 'cont') && d.cont && ~isempty(st.IgTfin), fo.Tinit = st.IgTfin;  end
            F = jet.wall_fem(H, fo);
            k = unique(round(linspace(1, numel(H.x), min(120, numel(H.x)))));
            Tss_ = F.Tss;  Thot = Tss_(1, :).';  Tcld = Tss_(end, :).';  A2 = 2*pi*F.r(:);
            Qhot = trapz(F.s(:), A2.*F.h_g(:).*(F.T_aw(:) - Thot));  Qcld = trapz(F.s(:), A2.*F.h_c(:).*(Tcld - F.T_cool(:)));
            Qenth = H.mdot_coolant*o.cp_c*H.dT_coolant;
            aud = struct('Qhot', Qhot, 'Qcold', Qcld, 'Qmarch', H.Q_total, 'Qenth', Qenth, 'closure', 100*(Qcld - Qhot)/max(Qhot, 1), 'fe_vs_march', 100*(Qhot - H.Q_total)/max(H.Q_total, 1), ...
                'Tc_out', o.Tc_in + H.dT_coolant, 'frac_jet', 100*H.Q_over_Pjet, 'Tgas_mean', mean(F.T_aw), 'hg_throat', max(F.h_g));
            q = struct('s', F.s.', 'x', F.x.', 'r', F.r.', 'y', F.y.', 't', F.t, 'dims', size(F.T), 'T', round(double(F.T(:))).', 'Tss', round(F.Tss(:)).', 'Tmax', F.Tmax, 'Tmax_ss', F.Tmax_ss, ...
                'q_hot', F.q_hot.', 'Tlim', mt.Tlim, 'ok', logical(H.ok), 'Q_total', H.Q_total, 'mdot_coolant', H.mdot_coolant, 'dT_coolant', H.dT_coolant, 'f_req', H.f_c_required, ...
                'Taw', round(interp1(H.x(:), H.T_aw(:), F.x(:), 'linear', 'extrap')).', 'Tw_hot', H.T_wall_hot(k).', 'Tcool', H.T_coolant(k).', 'hx', H.x(k).', 'q_flux', H.q(k).', 'Q_throat', H.Q_throat_flux, 'mat', mt.n, ...
                'audit', aud, 'mode', 'steady', 'tscale', 1, 'tunit', 's', 'source', srcname, 'coolant', cname, 'Tc_in', Tcin);
        end
    end

    function sendExtras()
        S = st.Sig.S;  pk = st.Sig.pk;  nf = numel(S.frames);
        for kd = {'density', 'pressure', 'temperature'}
            fr = cell(1, nf);  for q = 1:nf, fr{q} = pk.pack(S.frames{q}, kd{1}); end
            reply('igExtra', struct('kind', kd{1}, 'frames', {fr}));  if ~istest, drawnow limitrate; end
        end
    end

    function o = ternary(c, a, b), if c, o = a; else, o = b; end, end
    function r = doVideoThermal(d)
        d.src = 'ignition';  cI = doCool(d);
        d.src = 'steady';  d.cont = true;  cB = doCool(d);
        r = struct('ign', cI, 'burn', cB);
    end

    function saveVideoChunk(d)
        if d.i == 1, st.parts = cell(1, d.n); end
        st.parts{d.i} = d.data;
        if d.i == d.n
            od = fullfile(here, 'results');  if ~exist(od, 'dir'), mkdir(od); end
            fn = fullfile(od, ['ShockLab_ignition_burn.' d.ext]);
            fid = fopen(fn, 'w');  fwrite(fid, matlab.net.base64decode(strjoin(st.parts, '')), 'uint8');  fclose(fid);
            reply('status', ['Video saved: ' fn]);  st.parts = {};
        end
    end

    function r = doAuto(d)
        % smallest jacket fuel flow (at the most channels) that keeps the steady wall under its limit with margin, the coolant under its
        % breakdown temperature and the thermal-stress margin acceptable; falls back to the first two criteria if stress cannot be met
        d.src = 'steady';  d.nch = 400;  r = struct('ok', false, 'fc', 0.6, 'nch', 400, 'Tmax', NaN, 'stress_ok', false, 'margin', NaN, 'note', '');
        good = @(q, strict) q.Tmax_ss <= q.Tlim - 40 && (~isfield(q, 'audit') || q.audit.Tc_out <= q.Tc_lim) && (~strict || q.stress.margin >= 1.3);
        for strict = [true false]
            for fc = 0.15:0.05:0.60
                d.fc = fc;  q = doCool(d);  r.fc = fc;  r.Tmax = q.Tmax_ss;  r.margin = q.stress.margin;
                if good(q, strict), r.ok = true;  r.stress_ok = strict;  break, end
            end
            if r.ok, break, end
        end
        if r.ok
            for nch = [100 150 200 250 300 350]
                d.nch = nch;  q = doCool(d);
                if good(q, r.stress_ok), r.nch = nch;  r.Tmax = q.Tmax_ss;  r.margin = q.stress.margin;  break, end
            end
            if ~r.stress_ok, r.note = sprintf('Stress margin is only %.1fx: the wall is too thick or too weak for this flux; use a thinner wall or another material.', r.margin);  end
        end
    end

    function q = coolIgnition(N, o, mt, d)
        S = st.Sig.S;  nfr = numel(S.frames);  idx = unique(round(linspace(1, nfr, min(nfr, 50))));  nk = numel(idx);
        tF = S.t_frames(idx);  tF = tF(:).';  Fh = S.Fhist;
        ratio = interp1(Fh(:,1), Fh(:,3)/N.mdot, tF, 'linear', 'extrap');  ratio = min(max(ratio, 0.02), 1.3);
        nN = numel(N.x);  HG = zeros(nN, nk);  TAW = HG;  HC = HG;  TC = HG;  QQ = HG;  Qt = zeros(1, nk);
        for m = 1:nk
            if isempty(st.Sig.E{idx(m)}), st.Sig.E{idx(m)} = jet.cfd_wall_state(S, S.frames{idx(m)}, N);  end
            oo = o;  oo.E = st.Sig.E{idx(m)};  oo.mscale = ratio(m);  H = jet.nozzle_heat(N, oo);
            HG(:, m) = H.h_g;  TAW(:, m) = H.T_aw;  HC(:, m) = H.h_c;  TC(:, m) = H.T_coolant;  QQ(:, m) = H.q;  Qt(m) = H.Q_total;
            reply('progress', struct('frac', m/nk, 'msg', sprintf('Heat loads from start-up CFD %d/%d', m, nk)));  if ~istest, drawnow limitrate; end
        end
        F = jet.wall_fem_t(N.x, N.r, tF, HG, TAW, HC, TC, struct('k_w', mt.k, 'rho_w', mt.rho, 'cp_w', mt.cp, 't_w', d.tw*1e-3, 'n_s', 90, 'n_y', 10, 'T0', 300));
        st.IgTfin = F.Tss(:);
        TAWf = zeros(nk, numel(F.x));  for m = 1:nk, TAWf(m, :) = interp1(N.x(:), TAW(:, m), F.x(:), 'linear', 'extrap').';  end
        kx = unique(round(linspace(1, nN, min(100, nN))));  [~, ith] = min(N.r);  [~, ~, cnm] = coolantOf(st.in.gas);
        q = struct('s', F.s.', 'x', F.x.', 'r', F.r.', 'y', F.y.', 't', F.t, 'dims', size(F.T), 'T', round(double(F.T(:))*10)/10, 'Tss', round(F.Tss(:)).', 'Tmax', F.Tmax, 'Tmax_ss', max(F.Tmax), ...
            'q_hot', F.q_hot_t(:, end).', 'Tlim', mt.Tlim, 'ok', max(F.Tmax) <= mt.Tlim, 'Q_total', max(Qt), 'mdot_coolant', o.f_c*N.mdot, 'dT_coolant', 0, 'f_req', 0, ...
            'Taw', round(TAWf), 'Tw_hot', [], 'Tcool', [], 'hx', N.x(kx).', 'q_flux', QQ(kx, end).', 'qt', round(QQ(kx, :)/1e3).', 'q_throat_t', QQ(ith, :), 'Q_throat', max(QQ(ith, :)), 'mat', mt.n, ...
            'mode', 'ignition', 'tscale', 1e3, 'tunit', 'ms', 'source', 'CFD start-up frames', 'coolant', cnm, 'Tc_in', o.Tc_in);
        q.nk = nk;  q.nx = numel(kx);
    end

    function [cv, Tcin, name] = coolantOf(gname)
        g = lower(gname);
        if contains(g, 'hydrogen'),   cv = [14300 70 1.3e-5 0.10];  Tcin = 40;   name = 'Hydrogen (fuel)';
        elseif contains(g, 'methane'), cv = [3500 420 1.2e-4 0.19];  Tcin = 120;  name = 'Methane (fuel)';
        else,                          cv = [2000 800 1.5e-3 0.12];  Tcin = 290;  name = 'Kerosene (fuel)';
        end
    end

    % ---------------------------------------------------------------- off-screen field renderer (one figure per run)
    function rf = renderer(cfg, N, width, fmt)
        c2 = cfg;  c2.max_steps = 1;  S0 = jet.nozzle_solve(c2);
        xr = min(18, cfg.x_uni);  rmax = min(3, cfg.r_uni);  xl = [S0.x_in, xr];
        if isfield(cfg, 'p0_fun'), rmax = min(2.5, cfg.r_uni);  xl = [S0.x_in, 14]; end
        Hd = round(width*2*rmax/(xl(2) - xl(1)));
        fg = figure('Visible', 'off', 'Color', [0.03 0.05 0.09], 'Position', [10 10 width Hd], 'MenuBar', 'none', 'ToolBar', 'none', 'InvertHardcopy', 'off');
        ax = axes(fg, 'Position', [0 0 1 1]);
        rf = struct('t0', tic, 'draw', @draw, 'close', @() close(fg));
        function uri = draw(W, field)
            S0.W = W;  cf = [];  if strcmp(field, 'mach'), cf = [0 5.5]; end
            jet.field_panel(ax, S0, field, W, xl, rmax, 2, cf, true);  drawnow;
            im = getframe(fg).cdata;  fn = [tempname '.jpg'];  imwrite(im, fn, 'Quality', 80);
            fid = fopen(fn, 'r');  by = fread(fid, Inf, 'uint8=>uint8');  fclose(fid);  delete(fn);
            uri = ['data:image/jpeg;base64,' matlab.net.base64encode(by)];
        end
    end
end
