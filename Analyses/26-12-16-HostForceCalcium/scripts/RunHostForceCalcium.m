%% RunHostForceCalcium  Force against calcium of the host's sarcomere, and the beat on a Ca-normalised axis (#133).
%
% Model: beards-lab/Multiscale-Hx-P21-Model @ 80f86d3, fit Nx51, through the wrapper of
% Analyses/26-12-15-HostSarcomereAlone/scripts (hsPars, hsRhs, hsRun, hsSteady). Nothing refitted.
%   S1  Steady isometric XB stress on a pCa x sarcomere-length grid, bench and host metabolites; Hill fits.
%   S2  Replay of the stored beat per wall (as #130 S1b) and the steady stress available at each
%       instant's Ca and Ls (host metabolites) -> Ca-normalised wall force against shortening velocity.
%   S3  Isometric twitch at 2.0 um: lag of force behind Ca.
% Results -> results/forceCalcium.mat, log -> results/forceCalcium_log.txt

here = fileparts(mfilename('fullpath'));  ana = fileparts(here);  root = fileparts(fileparts(ana));
hs = fullfile(fileparts(ana), '26-12-15-HostSarcomereAlone');
if ~exist('HOSTROOT', 'var'), HOSTROOT = fullfile(fileparts(root), 'Multiscale-Hx-P21-Model'); end
if ~isfolder(HOSTROOT), HOSTROOT = 'C:\home\git\Multiscale-Hx-P21-Model'; end
addpath(here);  addpath(fullfile(hs, 'scripts'));  addpath(fullfile(root, 'Organ'));  addpath(fullfile(HOSTROOT, 'XB_model'));
if ~isfolder(fullfile(ana, 'results')), mkdir(fullfile(ana, 'results')); end
fid = fopen(fullfile(ana, 'results', 'forceCalcium_log.txt'), 'w');  tStart = tic;
lg = @(varargin) logBoth(fid, varargin{:});
ML = 2.0;  res = struct();
P = hsPars('Nx51', HOSTROOT);  H = hostP21Load('Nx51', HOSTROOT);  T = H.T;  r = H.ref;
lg('=== RunHostForceCalcium %s, host Nx51 @ %s ===\n', datestr(now), H.hostCommit); %#ok<TNOW1,DATST>

%% S1  steady force on the pCa x Ls grid
pCa = [4.5:.1:5.8, 5.85:.05:6.2, 6.3:.1:7.0];          % the grid of the host's RUN_force_Ca.m
Ca  = 1e6*10.^(-pCa);                                   % uM
Ls  = 1.8:0.1:2.3;
mets = struct('name', {'bench', 'host'}, 'met', {P.metBench, P.metHost});
for m = 1:2
    F = zeros(numel(Ls), numel(Ca));  N = F;  U = F;  Lsc = F;  conv = F;
    for i = 1:numel(Ls)
        for j = 1:numel(Ca)
            tEnd = 5;
            while true
                [x, R] = hsSteady(P, mets(m).met, Ls(i), Ca(j), tEnd);
                k = R.t >= 0.8*tEnd;  fr = R.sigmaAct(k);
                c = (max(fr) - min(fr))/max(abs(fr(end)), 1e-3);
                if c < 1e-3 || tEnd >= 80, break; end
                tEnd = 4*tEnd;
            end
            F(i, j) = R.sigmaAct(end);  N(i, j) = x(11);  U(i, j) = x(12);  Lsc(i, j) = x(1);  conv(i, j) = c;
        end
        Fn = F(i, :)/F(i, 1);
        hill = fminsearch(@(q) sum((1./(1 + 10.^(q(2)*(pCa - q(1)))) - Fn).^2), [5.9 3], optimset('TolX', 1e-6, 'TolFun', 1e-12));
        fit(i) = struct('Ls', Ls(i), 'Fmax', F(i, 1), 'pCa50', hill(1), 'nH', hill(2), ...
                        'pCa50interp', interp1(Fn, pCa, 0.5), 'rms', sqrt(mean((1./(1 + 10.^(hill(2)*(pCa - hill(1)))) - Fn).^2))); %#ok<SAGROW>
        lg('S1 %-5s Ls %.1f um: Fmax (pCa 4.5) %.2f kPa, pCa50 %.3f (interp %.3f), Hill %.2f, fit rms %.3f, worst convergence %.1e\n', ...
            mets(m).name, Ls(i), fit(i).Fmax, fit(i).pCa50, fit(i).pCa50interp, fit(i).nH, fit(i).rms, max(conv(i, :)));
    end
    pf = polyfit(Ls, [fit.pCa50], 1);
    lg('S1 %-5s: pCa50 shift %.3f pCa per um (linear over 1.8-2.3 um); Fmax 1.8 -> 2.3 um: %.1f -> %.1f kPa\n', mets(m).name, pf(1), fit(1).Fmax, fit(end).Fmax);
    res.S1.(mets(m).name) = struct('pCa', pCa, 'Ca', Ca, 'Ls', Ls, 'F', F, 'N', N, 'UNR', U, 'Lsc', Lsc, 'conv', conv, 'fit', fit, 'dpCa50dLs', pf(1));
end
% check against #130: saturating isometric force at 2.0 um
L0 = load(fullfile(hs, 'results', 'hostSarcomere.mat'));  r130 = L0.res;
F130 = r130.S3.bench_sat.F0;  Fme = res.S1.bench.F(Ls == 2.0, 1);
[~, Rs] = hsSteady(P, P.metBench, 2.0, r130.CaSat);
res.check = struct('F130', F130, 'FpCa45', Fme, 'FatCaSat', Rs.sigmaAct(end), 'CaSat', r130.CaSat);
lg('check: #130 saturating isometric stress at 2.0 um %.3f kPa (Ca %.1f uM); here at the same Ca %.3f, at pCa 4.5 (%.1f uM) %.3f kPa (%.2f %% apart)\n', ...
    F130, r130.CaSat, Rs.sigmaAct(end), Ca(1), Fme, 100*(Fme/F130 - 1));

%% S1b  lookup grid for the beat: the host-metabolite grid extended down to 1.6 um
% The septum works at 1.61-1.81 um, below the six lengths of S1 (review of 2026-12-22). The two extra
% lengths serve the lookup of S2 only; the Hill fits and the pCa50 shift stay on 1.8-2.3 um.
LsLow = [1.6 1.7];  Flo = zeros(numel(LsLow), numel(Ca));  Nlo = Flo;  clo = Flo;
for i = 1:numel(LsLow)
    for j = 1:numel(Ca)
        tEnd = 5;
        while true
            [x, R] = hsSteady(P, P.metHost, LsLow(i), Ca(j), tEnd);
            k = R.t >= 0.8*tEnd;  fr = R.sigmaAct(k);
            c = (max(fr) - min(fr))/max(abs(fr(end)), 1e-3);
            if c < 1e-3 || tEnd >= 80, break; end
            tEnd = 4*tEnd;
        end
        Flo(i, j) = R.sigmaAct(end);  Nlo(i, j) = x(11);  clo(i, j) = c;
    end
    lg('S1b host  Ls %.1f um (lookup only): Fmax (pCa 4.5) %.2f kPa, worst convergence %.1e\n', LsLow(i), Flo(i, 1), max(clo(i, :)));
end
G = res.S1.host;
G = struct('pCa', pCa, 'Ca', Ca, 'Ls', [LsLow, G.Ls], 'F', [Flo; G.F], 'N', [Nlo; G.N], 'conv', [clo; G.conv]);
res.S1.lookup = G;

%% S2  the beat on the Ca-normalised axis
logCa = log10(G.Ca(end:-1:1));  Fg = G.F(:, end:-1:1);  Ng = G.N(:, end:-1:1);
Fss = @(ca, ls) interp2(logCa, G.Ls, Fg, log10(ca), min(max(ls, G.Ls(1)), G.Ls(end)), 'makima');
Nss = @(ca, ls) interp2(logCa, G.Ls, Ng, log10(ca), min(max(ls, G.Ls(1)), G.Ls(end)), 'makima');
fv = r130.S3.host_sat;  fvF = fv.short.Fact/fv.F0;  okv = ~isnan(fvF);
FV = @(v) interp1(fv.vML(okv), fvF(okv), min(max(v, 0), max(fv.vML(okv))));
walls = {'LV', 'SEP', 'RV'};  nB = 10;  CaFun = @(t) hostP21Ca(mod(t, T) + H.tPhase, H);
for i = 1:3
    w = walls{i};
    ppL = pchip(r.t, r.Ls(:, i));  LsFun = @(t) ppval(ppL, min(mod(t, T), r.t(end)));
    x0 = P.x0rest;  x0(1) = LsFun(0);
    tOut = (nB - 1)*T + linspace(0, T, 3693);
    R = hsRun(P, P.metHost, LsFun, CaFun, (0:nB)*T, tOut, x0);
    k = R.t >= (nB - 1)*T - 1e-12;  tb = R.t(k) - (nB - 1)*T;
    q = struct('t', tb, 'Ls', R.Ls(k), 'Lsc', R.Lsc(k), 'sigmaAct', R.sigmaAct(k), 'N', R.N(k));
    q.Ca = arrayfun(CaFun, tb);
    q.vLs = -ppval(ppder(ppL), min(tb, r.t(end)))/ML;          % shortening positive, ML/s
    q.vLsc = -R.dLsc(k)/ML;
    q.Fss = Fss(q.Ca, q.Ls);  q.Nss = Nss(q.Ca, q.Ls);
    q.Fsat = interp1(G.Ls, G.F(:, 1), min(max(q.Ls, G.Ls(1)), G.Ls(end)));
    q.norm = q.sigmaAct./q.Fss;                                 % share of the Ca-available steady force
    q.normSat = q.sigmaAct./q.Fsat;                             % share of the saturating force at that length
    q.shareBelowGrid = mean(q.Ls < G.Ls(1));  q.shareBelowS1 = mean(q.Ls < 1.8);
    q.ej = q.vLs > 0.1*max(q.vLs);                              % "ejection": shortening faster than 10 % of its peak
    q.dev = q.norm - FV(q.vLs);
    [~, ic] = max(q.Ca);  [~, ifo] = max(q.sigmaAct);  [~, iv] = max(q.vLs);
    q.tCaPeak = tb(ic);  q.tFpeak = tb(ifo);  q.tVpeak = tb(iv);
    q.shareAtCaPeak = q.Fss(ic)/q.Fsat(ic);
    q.devMax = max(abs(q.dev(q.ej)));  q.normRange = [min(q.norm(q.ej)), max(q.norm(q.ej))];
    q.normAtVpeak = q.norm(iv);  q.normSatAtVpeak = q.normSat(iv);  q.fvAtVpeak = FV(q.vLs(iv));
    res.S2.(w) = q;
    lg('S2 %-3s: Ca peak %.2f uM at %.1f ms, Ls there %.3f um: steady force %.1f kPa = %.1f %% of saturating (%.1f kPa). XB stress peak %.1f kPa at %.1f ms (lag %.1f ms)\n', ...
        w, q.Ca(ic), 1e3*q.tCaPeak, q.Ls(ic), q.Fss(ic), 100*q.shareAtCaPeak, q.Fsat(ic), max(q.sigmaAct), 1e3*q.tFpeak, 1e3*(q.tFpeak - q.tCaPeak));
    lg('S2 %-3s: ejection %.1f..%.1f ms; peak shortening %.1f ML/s at %.1f ms: stress/Ca-available %.2f, stress/saturating %.2f, host FV curve there %.2f. Over ejection stress/Ca-available %.2f..%.2f, max |departure from FV curve| %.2f\n', ...
        w, 1e3*min(tb(q.ej)), 1e3*max(tb(q.ej)), q.vLs(iv), 1e3*q.tVpeak, q.normAtVpeak, q.normSatAtVpeak, q.fvAtVpeak, q.normRange(1), q.normRange(2), q.devMax);
    lg('S2 %-3s: Ls %.3f..%.3f um over the beat; %.1f %% of the samples below 1.8 um (beat), %.1f %% (ejection); below the lookup grid (%.1f um): %.1f %%\n', ...
        w, min(q.Ls), max(q.Ls), 100*q.shareBelowS1, 100*mean(q.Ls(q.ej) < 1.8), G.Ls(1), 100*q.shareBelowGrid);
end

%% S3  isometric twitch at 2.0 um, host Ca and metabolites: lag of force behind Ca
x0 = P.x0rest;  x0(1) = 2.0;  tOut = (nB - 1)*T + linspace(0, T, 3693);
R = hsRun(P, P.metHost, @(t) 2.0, CaFun, (0:nB)*T, tOut, x0);
k = R.t >= (nB - 1)*T - 1e-12;  tb = R.t(k) - (nB - 1)*T;  ca = arrayfun(CaFun, tb);
tw = struct('t', tb, 'Ca', ca, 'sigmaAct', R.sigmaAct(k), 'N', R.N(k), 'Fss', Fss(ca, 2.0*ones(size(ca))));
[~, ic] = max(ca);  [fp, ifo] = max(tw.sigmaAct);
tw.lag = tb(ifo) - tb(ic);  tw.peakShare = fp/max(tw.Fss);
res.S3 = tw;
lg('S3: isometric twitch at 2.0 um: peak XB stress %.1f kPa = %.0f %% of the steady force at peak Ca (%.1f kPa); force peaks %.1f ms after Ca\n', fp, 100*tw.peakShare, max(tw.Fss), 1e3*tw.lag);

res.P = P;  res.ML = ML;  res.fv = struct('vML', fv.vML, 'F', fvF);
save(fullfile(ana, 'results', 'forceCalcium.mat'), 'res');
lg('saved results/forceCalcium.mat, %.0f s\n', toc(tStart));
fclose(fid);

%% ---- local functions
function d = ppder(pp)
[br, c, ~, ord] = unmkpp(pp);  d = mkpp(br, c(:, 1:ord-1).*(ord-1:-1:1));
end
function logBoth(fid, varargin)
fprintf(varargin{:});  fprintf(fid, varargin{:});
end
