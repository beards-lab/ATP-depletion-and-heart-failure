%% AnalyzeTransfer.m -- tables and figures from RunTransfer's results
%   A1  X1: local log-gains S at the EHT corner (F00 = t1_isoT fit) and the adult corner (F29: adult Ca,
%       activation 0.40, speed x2, core t1, kSE x2); factorial main effects of the five context factors on S
%   A2  X2: transfer maps L_A vs L_E (E ensemble, adult variants), transfer error in metric units at the
%       doses where the EHT effect is "typical", versus the control-well SD
%   A3  X3: spread of the EHT read-out across E and the heterogeneity set vs the transfer error
here = fileparts(mfilename('fullpath'));  res = fullfile(here, 'results');
addpath(here);
load(fullfile(res, 'contexts.mat'), 'C', 'names', 'bits');
L = leverSet();  lv = {L.name};
mets = {'Fpk', 'C10pk', 'RT50', 'RT90', 'W50'};
isTime = [false true true true true];
% between-well SD of the 15 Plate 6 controls (plate6_stim_wellmetrics.csv): F CV 11.1 %, times in ms
wellSD = struct('Fpk', 11.1, 'C10pk', 3.0, 'RT50', 4.5, 'RT90', 5.9, 'W50', 6.9);
fac = {'Ca shape', 'activation', 'TF speed', 'core', 'kSE'};
m0 = @(k, m) C(k).m0.(m);

%% A1 -- local gains on the factorial
X = load(fullfile(res, 'x1_local.mat'));  T = X.T;
S = nan(32, numel(L), numel(mets));       % log-gain d log m / d log f
D = nan(32, numel(L), numel(mets));       % for times: ms per unit log f; for force: % per unit log f
for k = 1:32
    for i = 1:numel(L)
        r = T(T.ctx == k & T.lever == i, :);  [~, o] = sort(r.f);  r = r(o, :);
        lf = log(r.f(2)) - log(r.f(1));
        for j = 1:numel(mets)
            y = r.(mets{j});  base0 = m0(k, mets{j});
            S(k, i, j) = (log(y(2)) - log(y(1)))/lf;
            if isTime(j), D(k, i, j) = (y(2) - y(1))/lf; else, D(k, i, j) = 100*(y(2) - y(1))/base0/lf; end
        end
    end
end
kE = 1;  kA = bin2dec('11101') + 1;
fprintf('\nA1  local log-gains S = dlog m/dlog f (EHT corner F00 -> adult corner F29); D = change per unit log f (%% or ms)\n');
fprintf('%-8s', 'lever');  fprintf(' | %-27s', mets{:});  fprintf('\n');
G = table();
for i = 1:numel(L)
    fprintf('%-8s', lv{i});
    for j = 1:numel(mets)
        sE = S(kE, i, j);  sA = S(kA, i, j);  dE = D(kE, i, j);  dA = D(kA, i, j);
        fprintf(' | S %+6.3f -> %+6.3f (%5.2fx)', sE, sA, sA/sE);
        G = [G; table(string(lv{i}), string(mets{j}), sE, sA, sA/sE, dE, dA, 'VariableNames', ...
            {'lever', 'metric', 'S_E', 'S_A', 'ratio', 'D_E', 'D_A'})]; %#ok<AGROW>
    end
    fprintf('\n');
end
% main effects (two-level factorial, orthogonal): effect of moving each factor EHT -> adult on S
pm = 2*bits - 1;
ME = nan(numel(L), numel(mets), 5);  IE = nan(numel(L), numel(mets), 5, 5);
for i = 1:numel(L)
    for j = 1:numel(mets)
        s = S(:, i, j);  if any(~isfinite(s)), continue; end
        for a = 1:5
            ME(i, j, a) = mean(s(pm(:, a) > 0)) - mean(s(pm(:, a) < 0));
            for b2 = a+1:5, IE(i, j, a, b2) = mean(s.*pm(:, a).*pm(:, b2))*2; end
        end
    end
end
fprintf('\nA1b main effect of each context factor (EHT -> adult level) on the log-gain S, averaged over the other factors\n');
for j = 1:numel(mets)
    fprintf('-- %s\n%-8s', mets{j}, 'lever');  fprintf(' %10s', fac{:});  fprintf(' | largest 2-way\n');
    for i = 1:numel(L)
        fprintf('%-8s', lv{i});  fprintf(' %+10.3f', squeeze(ME(i, j, :)));
        ie = squeeze(IE(i, j, :, :));  [v, q] = max(abs(ie(:)));
        if ~isempty(v) && isfinite(v) && v > 0, [a, b2] = ind2sub([5 5], q);  fprintf(' | %s x %s %+.3f', fac{a}, fac{b2}, ie(q)); end
        fprintf('\n');
    end
end
writetable(G, fullfile(res, 'a1_corner_gains.csv'));
save(fullfile(res, 'a1_gains.mat'), 'S', 'D', 'ME', 'IE', 'G', 'mets', 'lv', 'fac');

%% A2/A3 -- transfer maps
Y = load(fullfile(res, 'x2_dose.mat'));  T2 = Y.T;
ctxE = {'E_t1', 'E_s3', 'E_s3c', 'E_caFast'};  ctxH = {'H_kon-', 'H_kon+', 'H_dec-', 'H_dec+'};
ctxA = {'A_t1', 'A_s3', 'A_t1_a25', 'A_t1_a60', 'A_t1_Ehat'};
eff = @(cn, i, met) effectCurve(T2, C, names, cn, i, met);
fprintf('\nA2  transfer at each dose: EHT effect (E_t1) vs adult effect (A_t1); force in %% change, times in ms change\n');
fprintf('    "ratio-transfer prediction" = m_A0 * (m_E(f)/m_E0); error = truth(A_t1) - prediction; |error| in units of the control-well SD\n');
Q = table();
for i = 1:numel(L)
    for j = 1:numel(mets)
        [f, yE, rE] = eff('E_t1', i, mets{j});  [~, yA, rA] = eff('A_t1', i, mets{j});
        a0 = m0(find(strcmp(names, 'A_t1')), mets{j});  e0 = m0(find(strcmp(names, 'E_t1')), mets{j});
        predR = a0*rE;  predD = a0 + (yE - e0);          % ratio and difference transfer
        truth = yA;
        if isTime(j)
            errR = truth - predR;  errD = truth - predD;  sc = wellSD.(mets{j});  dE = yE - e0;  dA = yA - a0;
        else
            errR = 100*(truth - predR)/a0;  errD = NaN*errR;  sc = wellSD.Fpk;  dE = 100*(rE - 1);  dA = 100*(rA - 1);
        end
        % E-ensemble spread of the relative read-out at the same f
        rr = nan(numel(ctxE) + numel(ctxH), numel(f));
        for q = 1:numel(ctxE), [~, ~, rq] = eff(ctxE{q}, i, mets{j});  rr(q, :) = rq; end
        for q = 1:numel(ctxH), [~, ~, rq] = eff(ctxH{q}, i, mets{j});  rr(numel(ctxE) + q, :) = rq; end
        spreadE = (max(rr(1:numel(ctxE), :)) - min(rr(1:numel(ctxE), :)));
        spreadH = (max(rr(numel(ctxE)+1:end, :)) - min(rr(numel(ctxE)+1:end, :)));
        for q = 1:numel(f)
            Q = [Q; table(string(lv{i}), string(mets{j}), f(q), dE(q), dA(q), errR(q), errD(q), abs(errR(q))/sc, ...
                spreadE(q), spreadH(q), 'VariableNames', {'lever', 'metric', 'f', 'effEHT', 'effAdult', 'errRatio', 'errDiff', ...
                'errRatio_wellSD', 'spreadE_ratio', 'spreadH_ratio'})]; %#ok<AGROW>
        end
    end
end
writetable(Q, fullfile(res, 'a2_transfer.csv'));
save(fullfile(res, 'a2_transfer.mat'), 'Q');
disp(Q(:, {'lever', 'metric', 'f', 'effEHT', 'effAdult', 'errRatio', 'errDiff', 'errRatio_wellSD'}));

%% figure: transfer maps (adult effect vs EHT effect), one panel per lever, force and RT50
fig = figure('Color', 'w', 'Position', [20 20 1800 1000], 'Visible', 'off');
tl = tiledlayout(fig, 4, numel(L), 'TileSpacing', 'compact', 'Padding', 'compact');
mm = {'Fpk', 'C10pk', 'RT50', 'RT90'};  col = lines(numel(ctxA));
for j = 1:numel(mm)
    jj = find(strcmp(mets, mm{j}));
    for i = 1:numel(L)
        ax = nexttile(tl);  hold(ax, 'on');
        [~, yE, rE] = eff('E_t1', i, mm{j});  e0 = m0(find(strcmp(names, 'E_t1')), mm{j});
        if isTime(jj), xE = yE - e0; else, xE = 100*(rE - 1); end
        for q = 1:numel(ctxA)
            [~, yA, rA] = eff(ctxA{q}, i, mm{j});  a0 = m0(find(strcmp(names, ctxA{q})), mm{j});
            if isTime(jj), xA = yA - a0;  xR = a0*(rE - 1); else, xA = 100*(rA - 1);  xR = xE; end
            plot(ax, xE, xA, 'o-', 'Color', col(q, :), 'MarkerSize', 3, 'DisplayName', ctxA{q});
            if q == 1, plot(ax, xE, xR, 'k--', 'DisplayName', 'ratio transfer'); end
        end
        for q = 2:numel(ctxE)           % other EHT fits read the same mechanism: horizontal spread
            [~, yq, rq] = eff(ctxE{q}, i, mm{j});  eq0 = m0(find(strcmp(names, ctxE{q})), mm{j});
            if isTime(jj), xq = yq - eq0; else, xq = 100*(rq - 1); end
            [~, yA] = eff('A_t1', i, mm{j});  a0 = m0(find(strcmp(names, 'A_t1')), mm{j});
            if isTime(jj), yy = yA - a0; else, yy = 100*(yA/a0 - 1); end
            plot(ax, xq, yy, '.', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
        end
        lim = [min([xE(:); 0]) max([xE(:); 0])];  if diff(lim) == 0, lim = lim + [-1 1]; end
        grid(ax, 'on');  axis(ax, 'tight');
        if j == 1, title(ax, lv{i}, 'Interpreter', 'none'); end
        if i == 1, ylabel(ax, sprintf('adult \\Delta%s', mm{j})); end
        if j == numel(mm), xlabel(ax, 'EHT \Delta'); end
        if i == numel(L) && j == 1, legend(ax, 'Location', 'eastoutside', 'Interpreter', 'none', 'FontSize', 7); end
    end
end
title(tl, 'Transfer maps: adult effect vs EHT effect of the same mechanism (force %, times ms); dashed = ratio transfer from A\_t1''s baseline; grey = other EHT fits');
exportgraphics(fig, fullfile(res, 'transfer_maps.png'), 'Resolution', 130);

function [f, y, r] = effectCurve(T2, C, names, cn, i, met)
% dose curve of metric MET for lever I in context CN, with f = 1 (baseline) inserted
k = find(strcmp(names, cn));  t = T2(T2.ctx == k & T2.lever == i, :);
f0 = 1;  if t.leverName(1) == "MgATP", f0 = 8; end      % untreated = 8 mM
f = [f0; t.f];  y = [C(k).m0.(met); t.(met)];  [f, o] = sort(f);  y = y(o);  r = y/C(k).m0.(met);
end
