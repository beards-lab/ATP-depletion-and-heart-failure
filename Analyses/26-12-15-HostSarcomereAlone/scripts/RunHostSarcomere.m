%% RunHostSarcomere  The host's own sarcomere, in TriSeg and alone (#130).
%
% Model: beards-lab/Multiscale-Hx-P21-Model @ 80f86d3, fit Nx51 (P21 rat, 325 bpm).
% The sarcomere is the host's XB_model/model_xb.m, called unchanged through hsRhs,
% with the parameter values of the Nx51 TriSeg fit (hsPars). Nothing is refitted.
%   S1  TriSeg: the stored beat of the host (outputs/outputs_Nx51.mat), per wall.
%   S1b Replay: the isolated sarcomere driven by each wall's stored Ls(t) and the
%       host's Ca(t). Parity with the stored wall stress = the wrapper is the wall.
%   S2  Force-Ca at 2.2 um -> the saturating Ca used below.
%   S3  Force-velocity: isovelocity ramps 2.2 -> 2.0 um (our FV protocol) and
%       isotonic releases from 2.2 um (Tewari's protocol).
%   S4  Baker's ktr, staircase and slack + re-stretch length protocols (03/27, 8 mM).
% ML (muscle length) = 2.0 um of sarcomere length, as in this repo's velocity tables.
% Results -> results/hostSarcomere.mat, log -> results/hostSarcomere_log.txt

here = fileparts(mfilename('fullpath'));  ana = fileparts(here);  root = fileparts(fileparts(ana));
if ~exist('HOSTROOT', 'var'), HOSTROOT = fullfile(fileparts(root), 'Multiscale-Hx-P21-Model'); end
if ~isfolder(HOSTROOT), HOSTROOT = 'C:\home\git\Multiscale-Hx-P21-Model'; end   % from a worktree
addpath(here);  addpath(fullfile(root, 'Organ'));  addpath(fullfile(root, 'Model'));
addpath(fullfile(HOSTROOT, 'XB_model'));
if ~isfolder(fullfile(ana, 'results')), mkdir(fullfile(ana, 'results')); end
fid = fopen(fullfile(ana, 'results', 'hostSarcomere_log.txt'), 'w');  tStart = tic;
lg = @(varargin) logBoth(fid, varargin{:});                          % console and log file
ML = 2.0;  res = struct();
P = hsPars('Nx51', HOSTROOT);  H = hostP21Load('Nx51', HOSTROOT);  T = H.T;
lg('=== RunHostSarcomere %s, host Nx51 @ %s, HR %.0f bpm ===\n', datestr(now), H.hostCommit, H.HR); %#ok<TNOW1,DATST>
lg('host metabolites: MgATP %.2f, MgADP %.3f, Pi %.2f mM; bench: 8 / 0 / 0\n', P.metHost.MgATP, P.metHost.MgADP, P.metHost.Pi);

%% S1  the stored TriSeg beat
S = load(fullfile(HOSTROOT, 'outputs', 'outputs_Nx51.mat'));  o = S.outputs;  tAll = o.time(:);
walls = {'LV', 'SEP', 'RV'};  r = H.ref;
for i = 1:3
    w = walls{i};
    % beat-to-beat change of the stored two beats (periodicity of the host's own run)
    sx = o.stresses.active.(['sigma_XB_' w])(:);
    k2 = tAll >= tAll(end) - T - 1e-9;  t2 = tAll(k2);
    s1 = interp1(tAll, sx, t2 - T);
    res.S1.(w).beatChange = max(abs(sx(k2) - s1))/max(sx(k2));
    ppL = pchip(r.t, r.Ls(:, i));  ppC = pchip(r.t, r.Lsc(:, i));
    tf = linspace(0, r.t(end), 4001)';
    vLs = ppval(ppder(ppL), tf);  vLsc = ppval(ppder(ppC), tf);
    res.S1.(w).t = r.t;  res.S1.(w).Ls = r.Ls(:, i);  res.S1.(w).Lsc = r.Lsc(:, i);
    res.S1.(w).sigmaXB = r.sigma_XB(:, i);  res.S1.(w).sigma = r.sigma(:, i);  res.S1.(w).sigmaPas = r.sigma_pas(:, i);
    res.S1.(w).vLsPeak = -min(vLs);  res.S1.(w).vLscPeak = -min(vLsc);
    lg('S1 %-3s: Ls %.3f..%.3f um, peak XB stress %.1f kPa, peak shortening dLs/dt %.2f um/s = %.2f ML/s, dLsc/dt %.2f um/s = %.2f ML/s (1 ms samples), beat-to-beat %.2g\n', ...
        w, min(r.Ls(:, i)), max(r.Ls(:, i)), max(r.sigma_XB(:, i)), -min(vLs), -min(vLs)/ML, -min(vLsc), -min(vLsc)/ML, res.S1.(w).beatChange);
end
res.S1.Ca = r.Ca;

%% S1b  replay: the isolated sarcomere on each wall's stored length and the host's Ca
nB = 10;  CaFun = @(t) hostP21Ca(mod(t, T) + H.tPhase, H);
for i = 1:3
    w = walls{i};
    ppL = pchip(r.t, r.Ls(:, i));
    LsFun = @(t) ppval(ppL, min(mod(t, T), r.t(end)));
    x0 = P.x0rest;  x0(1) = LsFun(0);
    tOut = (nB - 1)*T + linspace(0, T, 3693);                 % 0.05 ms
    R = hsRun(P, P.metHost, LsFun, CaFun, (0:nB)*T, tOut, x0);
    k = R.t >= (nB - 1)*T - 1e-12;  tb = R.t(k) - (nB - 1)*T;
    sRef = interp1(r.t, r.sigma_XB(:, i), tb, 'linear', NaN);
    ok = ~isnan(sRef);
    sa = R.sigmaAct(k);
    par = max(abs(sa(ok) - sRef(ok)))/max(sRef(ok));
    q = struct('t', tb, 'Ls', R.Ls(k), 'Lsc', R.Lsc(k), 'dLsc', R.dLsc(k), 'sigmaAct', R.sigmaAct(k), ...
               'sigma', R.sigma(k), 'N', R.N(k), 'attached', R.attached(k), 'UNR', R.UNR(k), 'parity', par);
    q.vLs = ppval(ppder(ppL), min(tb, r.t(end)));
    [vp, ip] = max(-q.dLsc);  q.vLscPeak = vp;  q.tPeak = tb(ip);  q.sigmaAtPeak = q.sigmaAct(ip);
    q.NAtPeak = q.N(ip);  q.LscAtPeak = q.Lsc(ip);  q.CaAtPeak = CaFun(tb(ip));
    % S1c  the same Ca transient with the length held at the length of peak shortening:
    % the stress ratio at that instant is what the shortening costs at matched activation
    LsHold = interp1(tb, q.Ls, q.tPeak);  xh = P.x0rest;  xh(1) = LsHold;
    Rh = hsRun(P, P.metHost, @(t) LsHold, CaFun, (0:nB)*T, tOut, xh);
    q.isoT = Rh.t(k) - (nB - 1)*T;  q.isoSigmaAct = Rh.sigmaAct(k);  q.LsHold = LsHold;
    q.isoAtPeak = interp1(q.isoT, q.isoSigmaAct, q.tPeak);  q.retained = q.sigmaAtPeak/q.isoAtPeak;
    lg('S1c %-3s: isometric twitch at %.3f um, same Ca: XB stress %.1f kPa at the instant of peak shortening (peak %.1f kPa) -> the wall keeps %.0f %% of it at %.1f ML/s\n', ...
        w, LsHold, q.isoAtPeak, max(q.isoSigmaAct), 100*q.retained, vp/ML);
    res.S1b.(w) = q;
    lg('S1b %-3s: replay vs stored XB stress, max diff %.2f %% of peak; peak contractile shortening %.2f um/s = %.2f ML/s at t = %.1f ms (XB stress %.1f kPa, N %.3f, Lsc %.3f um, Ca %.2f uM); peak XB stress %.1f kPa\n', ...
        w, 100*par, vp, vp/ML, 1e3*q.tPeak, q.sigmaAtPeak, q.NAtPeak, q.LscAtPeak, q.CaAtPeak, max(q.sigmaAct));
end

%% S2  force-Ca at 2.2 um, bench metabolites
CaGrid = [logspace(-1, 2, 31), 1000];  F = zeros(size(CaGrid));  Fh = F;
for j = 1:numel(CaGrid)
    [~, R] = hsSteady(P, P.metBench, 2.2, CaGrid(j));  F(j) = R.sigmaAct(end);
    [~, R] = hsSteady(P, P.metHost,  2.2, CaGrid(j));  Fh(j) = R.sigmaAct(end);
end
CaSat = CaGrid(find(F >= 0.99*F(end), 1));
Ca50 = interp1(F(1:end-1)/F(end), CaGrid(1:end-1), 0.5);
res.S2 = struct('Ca', CaGrid, 'Fbench', F, 'Fhost', Fh, 'CaSat', CaSat, 'Ca50', Ca50);
lg('S2: isometric XB stress at 2.2 um: %.1f kPa (bench), %.1f kPa (host metabolites) at Ca 1000 uM; Ca50 %.2f uM; saturating (99 %%) at Ca %.1f uM\n', F(end), Fh(end), Ca50, CaSat);

%% S3  force-velocity
sets = struct('name', {'bench_sat', 'host_sat', 'host_Ca216'}, ...
              'met', {P.metBench, P.metHost, P.metHost}, 'Ca', {CaSat, CaSat, max(r.Ca)});
vML = [0 0.25 0.5 1 1.5 2 3 4 5 6 8 10 12 15 20 25 30];
for s = 1:numel(sets)
    met = sets(s).met;  Ca = sets(s).Ca;  nm = sets(s).name;
    x22 = hsSteady(P, met, 2.2, Ca);  [~, R20] = hsSteady(P, met, 2.0, Ca);  [~, R22] = hsSteady(P, met, 2.2, Ca);
    F0 = R20.sigmaAct(end);  F0tot = R20.sigma(end);
    % (a) isovelocity ramps ending at 2.0 um; force read at the end of the ramp, as runFVExperiment does.
    %     'short' = from 2.2 um (0.1 ML of travel, our FV protocol); 'long' = from 2.4 um (0.2 ML).
    q = struct('vML', vML, 'F0', F0, 'F0tot', F0tot, 'F0_22', R22.sigmaAct(end));
    for arm = {'short', 'long'}
        Ls0 = 2.2 + 0.2*strcmp(arm{1}, 'long');  xs = hsSteady(P, met, Ls0, Ca);
        Fa = zeros(size(vML));  Ft = Fa;  vc = Fa;  att = Fa;  occ = Fa;  s3 = Fa;
        Fa(1) = F0;  Ft(1) = F0tot;  att(1) = R20.attached(end);
        for j = 2:numel(vML)
            v = vML(j)*ML;  tEnd = (Ls0 - 2.0)/v;
            R = hsRun(P, met, @(t) Ls0 - v*t, @(t) Ca, [0 tEnd], linspace(0, tEnd, 401), xs);
            Fa(j) = R.sigmaAct(end);  Ft(j) = R.sigma(end);  vc(j) = -R.dLsc(end)/ML;  att(j) = R.attached(end);
            occ(j) = R.minOcc;  s3(j) = R.x(end, 9)/R.x(end, 8);
            if R.failed, Fa(j) = NaN;  Ft(j) = NaN; end
        end
        a = struct('Fact', Fa, 'Ftot', Ft, 'vc', vc, 'attached', att, 'minOcc', occ, 'strainA3', s3);
        a.V0act = zeroCross(vML, Fa);  a.V0tot = zeroCross(vML, Ft);
        a.vValid = max(vML(occ >= -1e-6 & ~isnan(Fa)));
        q.(arm{1}) = a;
    end
    Fa = q.short.Fact;
    % (b) isotonic releases from the isometric state at 2.2 um (force control on the series element)
    Fiso = R22.sigma(end);  rel = [0 0.02 0.05:0.05:0.95];  vi = zeros(size(rel));  vi80 = vi;
    for j = 1:numel(rel)
        ld = rel(j)*Fiso;
        op = odeset('RelTol', 1e-7, 'AbsTol', 1e-10, 'Events', @(t, x) stopAt(t, x, 1.75));
        ws = warning('off', 'MATLAB:ode15s:IntegrationTolNotMet');
        [tt, xx] = ode15s(@(t, x) hsRhs(t, x, P, met, [], @(t) Ca, ld), [0 0.1], x22, op);
        warning(ws);
        d = zeros(size(tt));  for k = 1:numel(tt), dd = hsRhs(tt(k), xx(k, :)', P, met, [], @(t) Ca, ld);  d(k) = dd(1); end
        Ls = xx(:, 1) + ld/P.Kse;
        kx = find(Ls <= 2.0, 1);
        if isempty(kx), vi(j) = -d(end)/ML; else, vi(j) = -d(kx)/ML; end      % velocity when Ls passes 2.0 um, else the last one
        vi80(j) = -interp1(tt, d, min(0.001, tt(end)))/ML;                    % 1 ms after the release
        kn = find(min(xx(:, [2 5 8 12]), [], 2) < -1e-6, 1);  tNeg = NaN;  if ~isempty(kn), tNeg = tt(kn); end
        q.iso(j) = struct('t', tt, 'Ls', Ls, 'v', -d/ML, 'tNeg', tNeg, 'tEnd', tt(end), 'reached', ~isempty(kx));
    end
    q.isoRel = rel;  q.isoV = vi;  q.isoV1ms = vi80;  q.Fiso22 = Fiso;
    res.S3.(nm) = q;
    lg('S3 %-10s (Ca %.2f uM): F0 %.1f kPa at 2.0 um (%.1f at 2.2). Isovelocity, XB stress/F0 at 1, 2, 4, 8, 15 ML/s: short %s | long %s. V0 (XB stress = 0): short %.1f, long %.1f ML/s. Probabilities stay >= 0 up to %.1f (short), %.1f (long) ML/s\n', ...
        nm, Ca, F0, R22.sigmaAct(end), mat2str(round(interp1(vML, q.short.Fact, [1 2 4 8 15])/F0, 2)), mat2str(round(interp1(vML, q.long.Fact, [1 2 4 8 15])/F0, 2)), ...
        q.short.V0act, q.long.V0act, q.short.vValid, q.long.vValid);
    lg('S3 %-10s isotonic from 2.2 um: load/Fiso %s -> v at 1 ms %s ML/s; first negative probability at %s ms\n', nm, mat2str(rel([1 3 6 11 16])), ...
        mat2str(round(vi80([1 3 6 11 16]), 1)), mat2str(round(1e3*[q.iso([1 3 6 11 16]).tNeg], 1)));
end

%% S4  Baker's protocols on the isolated sarcomere (bench metabolites, saturating Ca)
prot = struct('name', {'ktr', 'stairs', 'slack'}, ...
              'file', {'protocol_03_27_2026_velocitytable_ktr.mat', 'protocol_03_27_2026_velocitytable_stairs.mat', 'protocol_03_27_2026_8mM_slack.mat'});
% Two arms. 'asis': the model unchanged. 'srxFrozen' (diagnostic only): the force-dependent
% recruitment from the super-relaxed state switched off (kforce = 0) with ksr raised so that
% the isometric U_NR is unchanged; this removes the term that changes sign under negative XB stress.
[~, Riso] = hsSteady(P, P.metBench, 2.0, CaSat);
Pf = P;  Pf.pars(24) = P.pars(24)*(1 + P.pars(25)*Riso.sigmaAct(end));  Pf.pars(25) = 0;
arms = struct('name', {'asis', 'srxFrozen'}, 'P', {P, Pf});
for p = 1:numel(prot)
  for a = 1:numel(arms)
    Pa = arms(a).P;
    D = load(fullfile(root, 'data', prot(p).file));  vt = D.velocitytable;  dt = D.datatable;
    tB = vt(:, 1);  SLp = 2*vt(:, 4);                      % col 4 = half-sarcomere length at the row's start
    tB(1) = tB(2) - 0.5;                                   % the first row is a long hold: start 0.5 s before the first move
    LsFun = @(t) interp1(tB, SLp, min(max(t, tB(1)), tB(end)));
    x0 = hsSteady(Pa, P.metBench, SLp(1), CaSat);
    tOut = unique([dt(dt(:, 1) > tB(1) & dt(:, 1) < tB(end), 1)', linspace(tB(1), tB(end), 40001)]);
    R = hsRun(Pa, P.metBench, LsFun, @(t) CaSat, tB, tOut, x0);
    switch prot(p).name
        case 'ktr',    tRef = vt(2, 1);
        case 'stairs', tRef = vt(find(vt(:, 2) ~= 0, 1), 1);
        case 'slack',  tRef = vt(2, 1);
    end
    Fref = interp1(R.t, R.sigma, tRef - 1e-4);
    kn = find(min(R.x(:, [2 5 8 12]), [], 2) < -1e-6, 1);  tNeg = NaN;  if ~isempty(kn), tNeg = R.t(kn); end
    q = struct('t', R.t, 'Ls', R.Ls, 'Lsc', R.Lsc, 'sigma', R.sigma, 'sigmaAct', R.sigmaAct, 'sigmaPas', R.sigmaPas, ...
               'attached', R.attached, 'UNR', R.UNR, 'Fref', Fref, 'tRef', tRef, 'vt', vt, 'data', dt, 'minSigma', min(R.sigma), ...
               'failed', R.failed, 'tFail', R.tFail, 'tNeg', tNeg);
    if strcmp(prot(p).name, 'ktr') && ~R.failed
        q.featHost = extractKtrAttributes(R.t, R.sigma/Fref, vt);
        q.featData = extractKtrAttributes(dt(:, 1), dt(:, 3), vt);
        lg('S4 ktr (%s): host k80 %.1f /s, k63 %.1f /s, F20 %.2f | data k80 %.1f /s, k63 %.1f /s, F20 %.2f\n', arms(a).name, ...
            q.featHost.ktrP_k80, q.featHost.ktrP_k63, q.featHost.ktrP_F20, q.featData.ktrP_k80, q.featData.ktrP_k63, q.featData.ktrP_F20);
    end
    res.S4.(prot(p).name).(arms(a).name) = q;
    lg('S4 %-6s (%-9s): reference force %.1f kPa; force %.1f..%.1f kPa (%.2f..%.2f of reference); failed %d at t = %.4f s (protocol %.4f..%.4f); first negative probability at t = %.4f s\n', ...
        prot(p).name, arms(a).name, Fref, min(R.sigma), max(R.sigma), min(R.sigma)/Fref, max(R.sigma)/Fref, R.failed, R.tFail, tB(2), tB(end), tNeg);
  end
end

res.P = P;  res.ML = ML;  res.CaSat = CaSat;
save(fullfile(ana, 'results', 'hostSarcomere.mat'), 'res');
lg('saved results/hostSarcomere.mat, %.0f s\n', toc(tStart));
fclose(fid);

%% ---- local functions
function d = ppder(pp)
[br, c, ~, ord] = unmkpp(pp);  d = mkpp(br, c(:, 1:ord-1).*(ord-1:-1:1));
end
function v0 = zeroCross(v, F)
k = find(F(1:end-1) > 0 & F(2:end) <= 0, 1);
if isempty(k), v0 = NaN; else, v0 = interp1(F([k k+1]), v([k k+1]), 0); end
end
function [val, term, dir] = stopAt(~, x, LscMin)
val = x(1) - LscMin;  term = 1;  dir = -1;
end
function logBoth(fid, varargin)
fprintf(varargin{:});  fprintf(fid, varargin{:});
end
