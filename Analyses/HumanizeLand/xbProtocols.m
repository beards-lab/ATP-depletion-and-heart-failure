function R = xbProtocols(P0, PR, opt)
%XBPROTOCOLS  The protocolSpec battery on the cross-bridge model, with Land's human thin
%   filament (CaModel 'land') so that only the cross-bridge core differs from the Land reference.
%
%   R = XBPROTOCOLS(P0, PR, OPT)
%     P0   loaded params struct (loadParams + scaling; getParams is called here)
%     PR   protocolSpec()
%     OPT  .parallel (default true: parfeval on the current pool), .SL0 (default 2.2 um),
%          .what (cellstr subset of {'pCa','ktr','twitch','fv'}, default all)
%   Returns the same fields as landProtocols (forces are ACTIVE cross-bridge force, kPa),
%   plus attached/ATP diagnostics at max Ca: att, R2T (ATP use per head, 1/s), SRX.
%   Isometric steady states run for opt.Tiso s (default 4) at constant Ca.
if nargin < 3, opt = struct(); end
par  = getf(opt, 'parallel', true) && ~isempty(gcp('nocreate'));
SL0  = getf(opt, 'SL0', 2.2);
Tiso = getf(opt, 'Tiso', 4);
what = getf(opt, 'what', {'pCa', 'ktr', 'twitch', 'fv'});
fcn = @dPUdT_CombinedTransitions;

B = P0;  B.Velocity = 0;  B.SL0 = SL0;  B.ValuesInTime = 1;
B.UseSlack = 0;  B.UseKtrProtocol = 0;  B.RunSlack = 0;  B.RunForceVelocity = 0;  B.RunKtr = 0;  B.RunStairs = 0;
B.CaModel = 'land';  B.CaInput = 'const';
B.odeRelTol = 1e-3;
if isfield(B, 'PU0'), B = rmfield(B, 'PU0'); end

% ---- isometric steady states (all pCa + max) ----
pcs = [PR.pCa, PR.pCaMax];
jobs = cell(1, numel(pcs));
for i = 1:numel(pcs)
    p = B;  p.pCa = pcs(i);  p = getParams(p, [], true, false);
    jobs{i} = {fcn, [0 Tiso], p};
end
twJob = any(strcmp(what, 'twitch'));
if twJob
    th = struct('CaModel', 'land', 'CaInput', 'tworld', 'CaTworld', struct('coupling', 'signal'), ...
        'pre', getf(opt, 'twPre', 2), 'nb', getf(opt, 'twNb', 2), 'T', PR.T, 'maxStep', getf(opt, 'twMaxStep', 2e-3));
    pt = B;  pt.CaInput = 'tworld';  % simHumanTwitch sets the rest
    jobs{end+1} = {@twitchJob, pt, th, PR.tb};
end
outs = runJobs(jobs, par);
if twJob, twOut = outs{end};  outs(end) = []; end
F = cellfun(@(o) o.FXB(end), outs);
oM = outs{end};  pM = jobs{numel(pcs)}{3};
R.Fmax = F(end);  R.pCa = PR.pCa;  R.F_pCa = F(1:end-1);  R.Fn_pCa = R.F_pCa/R.Fmax;
if isempty(PR.pCa), R.pCa50 = NaN;  R.nH = NaN; else, [R.pCa50, R.nH] = hillFit(R.pCa, R.Fn_pCa); end
R.att = oM.p1_0(end) + oM.p2_0(end);  R.R2T = oM.R2T(end);  R.SRX = oM.SR(end) + oM.SRD(end);
R.settle = abs(oM.FXB(end) - oM.FXB(find(oM.t >= 0.9*Tiso, 1)))/R.Fmax;

jobs = {};  tags = {};
yss = oM.PU(end, :);  Ns = pM.NumberOfStates;  ss = pM.ss;
if any(strcmp(what, 'ktr'))      % all attached heads to PD, everything else (thin filament included) kept
    y0 = yss;  y0(1:Ns*ss) = 0;  y0(Ns*ss+5) = y0(Ns*ss+5) + R.att;
    pk = pM;  pk.PU0 = y0;  pk.UseSpaceExtension = 0;
    jobs{end+1} = {fcn, [0 PR.Tktr], pk};  tags{end+1} = 'ktr';
end
if any(strcmp(what, 'fv'))
    for j = 1:numel(PR.vels)
        pv = pM;  pv.PU0 = yss;  pv.LXBpivot = oM.params.LXBpivot;  pv.Velocity = -PR.vels(j);
        jobs{end+1} = {fcn, [0 PR.fvDist/PR.vels(j)], pv};  tags{end+1} = sprintf('fv%d', j); %#ok<AGROW>
    end
end
outs = runJobs(jobs, par);
if twJob, R.tb = PR.tb;  R.Ftw = twOut;  R.Ftw_n = twOut/R.Fmax;  R.tw = twitchMetrics(PR.tb, twOut); end
for k = 1:numel(tags)
    o = outs{k};
    switch tags{k}
        case 'ktr'
            [R.ktr, R.ktr_t50] = ktrFit(o.t(:), o.FXB(:));
            R.ktr_t = o.t(:);  R.ktr_F = o.FXB(:);
        otherwise
            j = sscanf(tags{k}, 'fv%d');
            R.FV_f(j + 1) = o.FXB(end);
    end
end
if any(strcmp(what, 'fv'))
    R.FV_v = [0 PR.vels];  R.FV_f(1) = R.Fmax;  R.FV_fn = R.FV_f/R.Fmax;
end
end

function F = twitchJob(p, th, tb)
opts = odeset('AbsTol', 1e-4, 'RelTol', 1e-3, 'MaxStep', th.maxStep);
[~, S] = simHumanTwitch(p, th, tb, opts);
F = S.Fxb(:);
end

function outs = runJobs(jobs, par)
n = numel(jobs);  outs = cell(1, n);
if par
    pool = gcp('nocreate');  fut = parallel.FevalFuture.empty;
    for k = 1:n
        if isequal(jobs{k}{1}, @twitchJob)
            fut(k) = parfeval(pool, jobs{k}{1}, 1, jobs{k}{2:end});
        else
            fut(k) = parfeval(pool, @evalJob, 1, jobs{k}{:});
        end
    end
    for k = 1:n, outs{k} = fetchOutputs(fut(k)); end
else
    for k = 1:n
        if isequal(jobs{k}{1}, @twitchJob), outs{k} = twitchJob(jobs{k}{2:end});
        else, outs{k} = evalJob(jobs{k}{:}); end
    end
end
end

function o = evalJob(fcn, ts, p)
[~, o] = evaluateModel(fcn, ts, p);
o = struct('t', o.t, 'FXB', o.FXB, 'PU', o.PU(end, :), 'p1_0', o.p1_0(end), 'p2_0', o.p2_0(end), ...
    'R2T', o.R2T(end), 'SR', o.SR(end), 'SRD', o.SRD(end), 'params', struct('LXBpivot', o.params.LXBpivot));
end

function v = getf(s, f, d)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
