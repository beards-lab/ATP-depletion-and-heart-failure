function F = fitLand(name)
%FITLAND  Fit the cross-bridge core to the Land-in-T-World reference battery, moving only the
%   rate groups that the literature says differ between rodent alpha-MHC and human beta-MHC.
%   The thin filament is Land's (CaModel 'land'), the Ca is T-World's 1 Hz beat; stiffness,
%   step size, force scale, SRX, passive and series elements stay rodent.
%
%   F = FITLAND(NAME), NAME one of (see cfgFor):
%     'base'    no fit: rodent incumbent (robust1_seed) on the battery
%     'prior'   no fit: literature beta/alpha ratios x temperature factor (Q10 3.5, 22 -> 37 C)
%     'g4'      fit: four group factors (attachment, power stroke, detachment, hydrolysis)
%     'g4_ktrH' as g4, but the k_tr target is the measured human 37 C value (17 /s) not Land's
%     'g4_valid'  as g4 on Land's calibrated outputs only (twitch, force-Ca) + human 37 C k_tr 18 /s, no FV
%     'g4_twonly' as g4 on twitch + force-Ca only
%     'g2'      fit: one isoform factor on the six alpha/beta rates + one factor on all eight
%   Every evaluation is appended to results/<name>.log; the result is results/<name>_fit.mat.
here = fileparts(mfilename('fullpath'));  res = fullfile(here, 'results');
if ~exist(res, 'dir'), mkdir(res); end
cfg = cfgFor(name);
PR = cfg.PR;
Lref = landReference(PR);
logFile = fullfile(res, [name '.log']);
P0 = loadParams('robust1_seed');  P0.mods = {};  P0.g = [];
% fit loop: force-pCa is not refitted (it matches Land to 0.1 % before any fit: thin filament);
% FV only where it is scored. Each evaluation runs serially; the finite-difference Jacobian
% runs in parallel across the pool (UseParallel).
PRf = PR;  PRf.pCa = [];
whatf = {'ktr', 'twitch'};  if cfg.w.fv > 0, whatf{end+1} = 'fv'; end
xf = struct('Tiso', 3, 'twPre', 1, 'twNb', 2, 'twMaxStep', 5e-3, 'parallel', false, 'what', {whatf});
resid = @(x) fitResid(x, P0, cfg, PRf, xf, Lref, logFile, name);

x0 = cfg.x0(:);
if ~isempty(cfg.lb)
    o = optimoptions('lsqnonlin', 'Display', 'iter', 'FiniteDifferenceStepSize', 0.03, ...
        'MaxIterations', cfg.maxIter, 'FunctionTolerance', 1e-5, 'StepTolerance', 1e-3, ...
        'UseParallel', ~isempty(gcp('nocreate')));
    [xopt, ~, ~, ~, ~, ~, J] = lsqnonlin(resid, x0, cfg.lb(:), cfg.ub(:), o);
    J = full(J);
else
    xopt = x0;  J = [];
end
% final read-out on the full battery (force-pCa and FV included, protocols in parallel)
X = xbProtocols(scaleCore(P0, cfg, xopt), PR, struct('Tiso', 3, 'twPre', 1, 'twNb', 2, 'twMaxStep', 5e-3));
r = residual(X, Lref, cfg);
F = struct('name', name, 'cfg', cfg, 'x', xopt, 'factor', 10.^xopt, 'r', r, 'cost', sum(r.^2), ...
    'X', X, 'L', Lref, 'J', J, 'blocks', blockCost(r, cfg));
save(fullfile(res, [name '_fit.mat']), 'F');
end

% ------------------------------------------------------------------------------------------
function r = fitResid(x, P0, cfg, PR, xo, L, logFile, name)
X = xbProtocols(scaleCore(P0, cfg, x), PR, xo);
r = residual(X, L, cfg);
fid = fopen(logFile, 'a');
fprintf(fid, '[%s] x = %s  cost %.5f  ktr %.1f  TTP %g  RT50 %.0f  RT90 %.0f  amp/Fmax %.3f\n', name, ...
    mat2str(10.^x(:)', 4), sum(r.^2), X.ktr, X.tw.TTP, X.tw.RT50, X.tw.RT90, X.tw.amp/X.Fmax);
fclose(fid);
end

function cfg = cfgFor(name)
cfg.PR = protocolSpec();
cfg.PR.pCa = [7.0 6.6 6.4 6.2 6.0 5.8 5.6 5.4 5.0];
G = struct('att', {{'ka', 'kd'}}, 'ps', {{'k1', 'k_1'}}, 'det', {{'k2', 'k_2'}}, 'hyd', {{'kah', 'kamh'}});
cfg.w = struct('tw', 1, 'pCa', 1, 'ktr', 1, 'fv', 0.3);   % FV down-weighted: Land's FV at 37 C is an extrapolation
cfg.ktrTarget = [];  cfg.lb = [];  cfg.ub = [];  cfg.maxIter = 15;
rT = 3.5^1.5;                                             % Q10 3.5 from ~22 C (rig, assumed) to 37 C
switch name
    case 'base'
        cfg.groups = {};  cfg.x0 = [];
    case 'prior'
        cfg.groups = {G.att, G.ps, G.det, G.hyd};
        cfg.x0 = log10([0.1 0.3 0.1 0.1]*rT);
    case {'g4', 'g4_ktrH', 'g4_valid', 'g4_twonly'}
        cfg.groups = {G.att, G.ps, G.det, G.hyd};
        cfg.x0 = log10([0.1 0.3 0.1 0.1]*rT);
        cfg.lb = log10([0.02 0.02 0.02 0.02]);  cfg.ub = log10([20 20 20 20]);
        switch name
            case 'g4_ktrH'      % Land's own k_tr replaced by the measured human value
                cfg.ktrTarget = 17;
            case 'g4_valid'     % only what Land-in-T-World was calibrated on (twitch, force-Ca) + measured human k_tr
                cfg.ktrTarget = 18;  cfg.w.fv = 0;
            case 'g4_twonly'    % only what Land-in-T-World was calibrated on
                cfg.w.ktr = 0;  cfg.w.fv = 0;
        end
    case 'g2'
        cfg.groups = {[G.att, G.det, G.hyd], [G.att, G.ps, G.det, G.hyd]};
        cfg.x0 = log10([0.1 rT]);
        cfg.lb = log10([0.01 1]);  cfg.ub = log10([1 30]);
    otherwise
        error('fitLand:name', 'unknown fit %s', name);
end
cfg.gnames = cellfun(@(g) strjoin(g, ','), cfg.groups, 'UniformOutput', false);
end

function P = scaleCore(P, cfg, x)
for i = 1:numel(cfg.groups)
    for f = cfg.groups{i}
        P.(f{1}) = P.(f{1})*10^x(i);
    end
end
end

function r = residual(X, L, cfg)
% blocks, each normalised to an rms-like scale: twitch in units of Land's twitch peak,
% pCa in units of F/Fmax, ktr as a log ratio, FV in units of F/F0
ktrT = L.ktr;  if ~isempty(cfg.ktrTarget), ktrT = cfg.ktrTarget; end
rtw = (X.Ftw_n - L.Ftw_n)/max(L.Ftw_n)/sqrt(numel(L.Ftw_n));
if isempty(X.pCa), rp = zeros(numel(L.Fn_pCa), 1); else, rp = (X.Fn_pCa(:) - L.Fn_pCa(:))/sqrt(numel(L.Fn_pCa)); end
rk  = log(X.ktr/ktrT);
if isfield(X, 'FV_fn'), rfv = (X.FV_fn(2:end)' - L.FV_fn(2:end)')/sqrt(numel(L.FV_fn) - 1); else, rfv = zeros(numel(L.FV_fn) - 1, 1); end
r = [cfg.w.tw*rtw(:); cfg.w.pCa*rp; cfg.w.ktr*rk; cfg.w.fv*rfv(:)];
end

function b = blockCost(r, cfg)
n = numel(cfg.PR.tb);  m = numel(cfg.PR.pCa);  v = numel(cfg.PR.vels);
b.tw = sum(r(1:n).^2);  b.pCa = sum(r(n+(1:m)).^2);  b.ktr = r(n+m+1)^2;  b.fv = sum(r(n+m+1+(1:v)).^2);
end

function L = landReference(PR)
persistent cache key
if isequal(key, PR) && ~isempty(cache), L = cache; return; end
P = loadParams('robust1_seed');
P.CaModel = 'land';  P.CaInput = 'tworld';  P.CaPeriod = PR.T;  P.CaFirstBeat = 1;
P.CaTworld = struct('coupling', 'signal');
P = getParams(P, [], true, false);
L = landProtocols(landParams('intact'), P.ca.tw.ref, PR);
cache = L;  key = PR;
end
