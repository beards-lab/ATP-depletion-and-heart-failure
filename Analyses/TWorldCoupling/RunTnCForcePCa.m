%% RunTnCForcePCa.m -- steady-state force-pCa at SL 1.9 and 2.2 um: emergent length-dependent activation
%
% human_twitch_t1_isoT, isometric, constant Ca (CaInput 'const'), CaModel 'twoState', for
% both thin-filament sets and four thin-filament variants:
%   twoState     the existing model (switch driven by free Ca; bound heads hold units on)
%   tnc_mu1_l10  + linked TnC state, detailed balance, lambda 10 (= the 'xbtnc' default)
%   tnc_mu1_l30  + linked TnC state, detailed balance, lambda 30
%   tnc_mu0_l10  + TnC state as Land's buffer (no back-action), switch driven by C
%   tnc_mu{1,0}_l10_ksw25  as tnc_mu{1,0}_l10 with k_sw = tf_k_on*25 uM instead of the
%                default 2*tf_k_on*ca50: the default caps the Marzban switch-on rate
%                at 155 /s (C saturates, free Ca no longer does) and Fmax collapses
% Active force = F(pCa) - F(pCa 9) at the same SL (passive removed); a Hill curve is fitted
% per SL; dpCa50 = pCa50(2.2) - pCa50(1.9) is the length-dependent activation (LDA).
% Each point is integrated TEND s from the resting state; steadiness is checked by the
% relative force change over the last 0.5 s.
% Results: results/tnc_force_pca.csv (points), results/tnc_lda.csv (fits), results/tnc_force_pca.png.

here = fileparts(mfilename('fullpath'));
root = fullfile(here, '..', '..');
res  = fullfile(here, 'results');
addpath(genpath(root));

TEND = 4;
SLs  = [1.9 2.2];
pCa  = [9, 7.8:-0.2:4.6];
TFs  = struct('human',   struct(), ...
              'marzban', struct('tf_k_on', 101.185, 'tf_k_off', 723.852, 'tf_K_coop', 9.6846));
% kswCa (uM): if set, k_sw = tf_k_on*kswCa, i.e. the Ca-bound switch-on rate equals the
% twoState on-rate at that free Ca (25 uM = pCa 4.6, the saturating end of the grid)
vars = struct('name', {'twoState', 'tnc_mu1_l10', 'tnc_mu1_l30', 'tnc_mu0_l10', 'tnc_mu1_l10_ksw25', 'tnc_mu0_l10_ksw25'}, ...
              'tnc', {struct(), struct('use', true, 'lambda', 10, 'mu', 1), ...
                      struct('use', true, 'lambda', 30, 'mu', 1), struct('use', true, 'lambda', 10, 'mu', 0), ...
                      struct('use', true, 'lambda', 10, 'mu', 1), struct('use', true, 'lambda', 10, 'mu', 0)}, ...
              'kswCa', {[], [], [], [], 25, 25});

base = loadParams('human_twitch_t1_isoT');
base.CaModel = 'twoState';  base.CaInput = 'const';
base.odeRelTol = 1e-3;  base.Velocity = 0;
base.odeOutputDt = [];      % solver steps: only the end state is read (a 0.5 ms grid runs out of memory in parfor)

tfNames = fieldnames(TFs);
[ia, ib, ic, id] = ndgrid(1:numel(tfNames), 1:numel(vars), 1:numel(SLs), 1:numel(pCa));
J = [ia(:), ib(:), ic(:), id(:)];
nJ = size(J, 1);
F = nan(nJ, 1);  dFrel = F;  A = F;  Cb = F;  bnd = F;
% cache per point, keyed 'tf|variant|SL|pCa', so adding a variant reruns only that variant
keys = arrayfun(@(j) sprintf('%s|%s|%.2f|%.2f', tfNames{J(j, 1)}, vars(J(j, 2)).name, SLs(J(j, 3)), pCa(J(j, 4))), (1:nJ)', 'UniformOutput', false);
f = fullfile(res, 'tnc_force_pca_cache.mat');
if exist(f, 'file')
    S = load(f, 'C');  Cc = S.C;
else
    Cc = containers.Map('KeyType', 'char', 'ValueType', 'any');
end
todo = find(~isKey(Cc, keys));
fprintf('%d of %d points cached, %d to run\n', nJ - numel(todo), nJ, numel(todo));
Rt = cell(numel(todo), 1);
if ~isempty(todo)
    parfor q = 1:numel(todo)
        j = todo(q);
        P = overlay(base, TFs.(tfNames{J(j, 1)}));
        P.CaTnC = vars(J(j, 2)).tnc;
        if ~isempty(vars(J(j, 2)).kswCa), P.CaTnC.k_sw = P.tf_k_on*vars(J(j, 2)).kswCa; end
        P.SL0 = SLs(J(j, 3));
        P.pCa = pCa(J(j, 4));
        P = getParams(P, [], true, false);  P.Vums = 0;  P.v = 0;
        [~, o] = evaluateModel(@dPUdT_CombinedTransitions, [0 TEND], P);
        k = find(o.t >= TEND - 0.5, 1);
        Cv = NaN;  if P.ca.nTF == 3, Cv = o.CaState(end, 2); end
        Rt{q} = [o.Force(end), abs(o.Force(end) - o.Force(k))/max(abs(o.Force(end)), 1e-3), ...
                 1 - o.CaState(end, 1), Cv, o.p1_0(end) + o.p2_0(end)];
    end
    for q = 1:numel(todo), Cc(keys{todo(q)}) = Rt{q}; end
    C = Cc;  save(f, 'C');
end
for j = 1:nJ
    v = Cc(keys{j});  F(j) = v(1);  dFrel(j) = v(2);  A(j) = v(3);  Cb(j) = v(4);  bnd(j) = v(5);
end

pts = table(tfNames(J(:, 1)), {vars(J(:, 2)).name}', SLs(J(:, 3))', pCa(J(:, 4))', F, dFrel, A, Cb, bnd, ...
    'VariableNames', {'thinFilament', 'variant', 'SL_um', 'pCa', 'F_kPa', 'dFrel_last05s', 'permissive', 'C_TnC', 'bound'});
writetable(pts, fullfile(res, 'tnc_force_pca.csv'));
fprintf('max relative force drift over the last 0.5 s: %.2g (worst point)\n', max(dFrel(pCa(J(:, 4)) < 9)));

%% Hill fits per (thin filament, variant, SL)
hill = @(p, x) p(1)./(1 + 10.^(p(3)*(x - p(2))));
rows = {};
fh = figure('Position', [50 50 1300 650], 'Color', 'w');
tl = tiledlayout(fh, numel(tfNames), numel(vars), 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, 'Steady-state force-pCa, SL 1.9 (blue) vs 2.2 um (red); active = F - F(pCa 9)');
for a = 1:numel(tfNames)
    for b = 1:numel(vars)
        fit = nan(numel(SLs), 3);
        ax = nexttile(tl);  hold(ax, 'on');
        for c = 1:numel(SLs)
            m = J(:, 1) == a & J(:, 2) == b & J(:, 3) == c;
            x = pCa(J(m, 4))';  y = F(m);
            y = y(x < 9) - y(x == 9);  x = x(x < 9);
            obj = @(p) sum((hill(p, x) - y).^2)/max(y)^2;
            [~, i50] = min(abs(y - 0.5*max(y)));
            p = fminsearch(obj, [max(y), x(i50), 3], optimset('TolX', 1e-8, 'TolFun', 1e-12, 'MaxFunEvals', 1e4));
            fit(c, :) = p;
            xx = linspace(4.6, 7.8, 200);
            plot(ax, x, y, 'o', 'Color', [c == 2, 0, c == 1]);
            plot(ax, xx, hill(p, xx), '-', 'Color', [c == 2, 0, c == 1]);
        end
        set(ax, 'XDir', 'reverse');  xlabel(ax, 'pCa');  ylabel(ax, 'active F (kPa)');
        title(ax, sprintf('%s / %s: \\DeltapCa_{50} %.3f', tfNames{a}, vars(b).name, fit(2, 2) - fit(1, 2)), 'Interpreter', 'tex');
        m9 = J(:, 1) == a & J(:, 2) == b & J(:, 3) == 1 & pCa(J(:, 4))' == 9;
        rows(end+1, :) = {tfNames{a}, vars(b).name, fit(1, 1), fit(2, 1), fit(1, 2), fit(2, 2), fit(2, 2) - fit(1, 2), ...
            fit(1, 3), fit(2, 3), A(m9)}; %#ok<SAGROW>
    end
end
exportgraphics(fh, fullfile(res, 'tnc_force_pca.png'), 'Resolution', 110);
Tl = cell2table(rows, 'VariableNames', {'thinFilament', 'variant', 'Fmax_19', 'Fmax_22', 'pCa50_19', 'pCa50_22', ...
    'dpCa50', 'nH_19', 'nH_22', 'permissive_pCa9_19'});
disp(Tl);
writetable(Tl, fullfile(res, 'tnc_lda.csv'));

function P = overlay(P, s)
fn = fieldnames(s);
for i = 1:numel(fn), P.(fn{i}) = s.(fn{i}); end
end
