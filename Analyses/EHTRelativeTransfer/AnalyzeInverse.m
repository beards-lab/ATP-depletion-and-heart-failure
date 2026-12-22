%% AnalyzeInverse.m -- X4: mechanism-informed transfer vs ratio transfer (from the X2 dose curves, no new runs)
%   B1  synthetic: truth = one lever at one dose on the EHT fit E_t1. "Observed" = its effect vector on the
%       offset-free metrics (dF %, dC10pk, dRT50, dRT90 ms). Every (lever, E member) hypothesis is fitted to it
%       (dose by 1-D search on the pchip-interpolated curve, misfit in units of the control-well SD);
%       hypotheses within chi2(4) 95 % (misfit^2 <= 9.49) are accepted and carried to the adult (A_t1) at
%       their fitted dose. Reported: truth in the adult, ratio-transfer prediction, the accepted-hypothesis
%       range, and which levers were confused with each other.
%   B2  force-only (the Prism situation): the same with dF only (chi2(1), misfit^2 <= 3.84)
%   B3  mavacamten demonstration: -33/-71/-91 % force -> ka or SRXstab readings on each E member ->
%       adult prediction, plus a mechanism-invariance scan (adult dose = EHT dose^kappa, kappa 0.5/1/2)
here = fileparts(mfilename('fullpath'));  res = fullfile(here, 'results');  addpath(here);
load(fullfile(res, 'contexts.mat'), 'C', 'names');
Y = load(fullfile(res, 'x2_dose.mat'));  T2 = Y.T;
L = leverSet();  lv = {L.name};
mets = {'Fpk', 'C10pk', 'RT50', 'RT90'};  sd = [11.1 3.0 4.5 5.9];
ctxE = {'E_t1', 'E_s3', 'E_s3c', 'E_caFast'};  ctxA = 'A_t1';
cur = @(cn, i) curveSet(T2, C, names, cn, i, mets);
hypLev = find(~strcmp(lv, 'k1'));        % k1 barely moves anything: excluded as a hypothesis, kept as truth

%% B1/B2
out = table();
for useMet = {1:4, 1}
    um = useMet{1};  thr = chi2inv(0.95, numel(um));
    for it = 1:numel(L)
        c0 = cur('E_t1', it);
        for q = 2:numel(c0.lf)
            if abs(c0.lf(q)) < 1e-9, continue; end
            obs = c0.eff(q, :);  fTrue = exp(c0.lf(q));
            cA = cur(ctxA, it);  truthA = interpEff(cA, c0.lf(q));
            ratioA = ratioPred(c0, q, cA);
            acc = [];  pred = [];  lab = {};
            for ie = 1:numel(ctxE)
                for ih = hypLev
                    ch = cur(ctxE{ie}, ih);
                    [lfh, mis] = fitDose(ch, obs, um, sd);
                    if mis <= thr
                        cAh = cur(ctxA, ih);  pA = interpEff(cAh, lfh);
                        acc(end+1) = mis; pred(end+1, :) = pA; lab{end+1} = sprintf('%s@%s x%.2g', lv{ih}, ctxE{ie}, exp(lfh)); %#ok<SAGROW,AGROW>
                    end
                end
            end
            for j = 1:numel(mets)
                if isempty(pred), lo = NaN; hi = NaN; else, lo = min(pred(:, j)); hi = max(pred(:, j)); end
                out = [out; table(numel(um), string(lv{it}), fTrue, string(mets{j}), obs(j), truthA(j), ratioA(j), lo, hi, ...
                    numel(acc), string(strjoin(unique(regexprep(lab, '@.*', '')), ',')), ...
                    'VariableNames', {'nMet', 'truthLever', 'f', 'metric', 'effEHT', 'adultTruth', 'adultRatioPred', 'adultMechLo', 'adultMechHi', 'nAccepted', 'acceptedLevers'})]; %#ok<AGROW>
            end
        end
    end
end
out.ratioErr = out.adultRatioPred - out.adultTruth;
tolCov = 0.5;      % % or ms: the fitted dose sits on a 400-point grid, so the true hypothesis lands within ~0.2
out.mechCovers = out.adultMechLo - tolCov <= out.adultTruth & out.adultTruth <= out.adultMechHi + tolCov;
out.mechWidth = out.adultMechHi - out.adultMechLo;
writetable(out, fullfile(res, 'b_inverse.csv'));  save(fullfile(res, 'b_inverse.mat'), 'out');
for nm = [4 1]
    o = out(out.nMet == nm, :);
    fprintf('\nB%d (%d metrics observed): per metric, median |ratio-transfer error| vs median width of the mechanism-informed adult range, coverage of the truth\n', 1 + (nm == 1), nm);
    for j = 1:numel(mets)
        oj = o(o.metric == mets{j}, :);
        fprintf('  %-6s |ratio err| median %6.2f, max %6.2f | mech range width median %6.2f, covers truth %d/%d, median accepted hypotheses %d\n', ...
            mets{j}, median(abs(oj.ratioErr)), max(abs(oj.ratioErr)), median(oj.mechWidth, 'omitnan'), nnz(oj.mechCovers), height(oj), median(oj.nAccepted));
    end
end

%% B3 -- mavacamten force-only demonstration
obsF = [-33 -71 -91];  M = table();
for ie = 1:numel(ctxE)
    for hn = {'ka', 'SRXstab'}
        ih = find(strcmp(lv, hn{1}));  ch = cur(ctxE{ie}, ih);  cAh = cur(ctxA, ih);
        for q = 1:numel(obsF)
            [lfh, mis] = fitDose(ch, [obsF(q) 0 0 0], 1, sd);
            for kap = [0.5 1 2]
                pA = interpEff(cAh, kap*lfh);
                M = [M; table(string(ctxE{ie}), string(hn{1}), obsF(q), exp(lfh), sqrt(mis)*sd(1), kap, pA(1), pA(3), pA(2), ...
                    'VariableNames', {'EHTfit', 'lever', 'obsdF', 'fEHT', 'resid_pct', 'kappa', 'adult_dF', 'adult_dRT50', 'adult_dC10pk'})]; %#ok<AGROW>
            end
        end
    end
end
writetable(M, fullfile(res, 'b3_mava.csv'));
fprintf('\nB3 mavacamten: EHT -33/-71/-91 %% force -> adult force change (kappa = 1), by lever and EHT fit\n');
disp(M(M.kappa == 1, :));
fprintf('kappa scan (adult dose = EHT dose^kappa), E_t1:\n');  disp(M(M.EHTfit == "E_t1", :));

function c = curveSet(T2, C, names, cn, i, mets)
% effect curves (dF in %, times in ms) vs log dose, baseline inserted
k = find(strcmp(names, cn));  t = T2(T2.ctx == k & T2.lever == i, :);
f0 = 1;  if t.leverName(1) == "MgATP", f0 = 8; end
lf = log([f0; t.f]/f0);  [lf, o] = sort(lf);  c.lf = lf;  c.eff = zeros(numel(lf), numel(mets));
for j = 1:numel(mets)
    y = [C(k).m0.(mets{j}); t.(mets{j})];  y = y(o);  y0 = C(k).m0.(mets{j});
    if j == 1, c.eff(:, j) = 100*(y/y0 - 1); else, c.eff(:, j) = y - y0; end
end
c.m0 = cellfun(@(m) C(k).m0.(m), mets);  c.f0 = f0;
end

function e = interpEff(c, lf)
% effect vector at log dose LF (pchip, clamped to the simulated range: no extrapolation)
lf = min(max(lf, c.lf(1)), c.lf(end));  e = zeros(1, size(c.eff, 2));
for j = 1:size(c.eff, 2)
    ok = isfinite(c.eff(:, j));
    if nnz(ok) >= 2, e(j) = pchip(c.lf(ok), c.eff(ok, j), lf); else, e(j) = NaN; end
end
end

function p = ratioPred(cE, q, cA)
% ratio transfer: adult metric = adult baseline x (EHT ratio); returned as an effect in the same units
rE = 1 + cE.eff(q, 1)/100;  p = zeros(1, size(cE.eff, 2));  p(1) = 100*(rE - 1);
for j = 2:size(cE.eff, 2), p(j) = cA.m0(j)*((cE.m0(j) + cE.eff(q, j))/cE.m0(j) - 1); end
end

function [lfb, mis] = fitDose(c, obs, um, sd)
% 1-D dose fit on a fine grid within the simulated range; misfit = sum of squared SD-scaled residuals
g = linspace(c.lf(1), c.lf(end), 400);  best = Inf;  lfb = 0;
for x = g
    e = interpEff(c, x);  r = (e(um) - obs(um))./sd(um);  s = sum(r.^2, 'omitnan');
    if s < best, best = s; lfb = x; end
end
mis = best;
end
