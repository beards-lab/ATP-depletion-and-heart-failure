%% RunHostRescale  Re-scale the P21 host so the native static passive reproduces the
% host's passive pressure-volume relation (#83). Algebra only: no cross-bridge run.
%
% For each of the 19 saved host fits:
%   target A  the host's own passive law, no active stress, both ventricles filled
%             together from 0.6 to 1.15 of their end-diastolic volumes (hostP21PassivePV)
%   fit       the native static law (Organ/nativeStaticPassive) on a host whose sarcomere
%             lengths are all multiplied by lam (Organ/hostP21Rescale): 1 parameter,
%             fitted on the LV curve (mean squared log pressure ratio). The RV is then a
%             prediction. The host's RV/LV stiffness ratio (2 in the hypoxic fits) is
%             kept as an amplitude ratio of the native law.
%   check     2 parameters (lam and one amplitude on the native law): does the LV curve
%             need more than a length scale?
%   target B  the lam at which the native passive ALONE carries the host beat's
%             end-diastolic LV pressure (which in the host is mostly active).
% For Nx51 also the sensitivity to what the data leave open: the zero-stress length
% (1.3 and 1.8 um instead of 1.51) and the amplitude (softest and stiffest preparation).
%   matlab -batch "run('Analyses/26-12-09-NativePassiveHost/scripts/RunHostRescale.m')"   (~2 min)
% Writes results/host_rescale.mat, results/host_rescale.log, figures/host_rescale.csv,
% figures/host_rescale_pv.png, figures/host_rescale_sl.png

here = fileparts(mfilename('fullpath'));  an = fileparts(here);  root = fileparts(fileparts(an));
addpath(fullfile(root, 'Organ'));
if ~exist('HOSTROOT', 'var'), HOSTROOT = fullfile(fileparts(root), 'Multiscale-Hx-P21-Model'); end
if ~exist(HOSTROOT, 'dir'), HOSTROOT = 'C:\home\git\Multiscale-Hx-P21-Model'; end   % from a worktree
if ~exist(fullfile(an, 'results'), 'dir'), mkdir(fullfile(an, 'results')); end
lg = fullfile(an, 'results', 'host_rescale.log');  if exist(lg, 'file'), delete(lg); end
diary(lg);  diary on;
F = jsondecode(fileread(fullfile(an, 'results', 'native_fit.json')));
nat = nativeStaticPassive();
assert(abs(nat.k - F.law.k) < 1e-3*F.law.k && abs(nat.gamma - F.law.gamma) < 1e-3, 'Organ/nativeStaticPassive.m is out of step with results/native_fit.json');
f = (0.6:0.05:1.15)';  i1 = find(abs(f - 1) < 1e-9);
d = dir(fullfile(HOSTROOT, 'outputs', 'outputs_*.mat'));
ids = sort(arrayfun(@(x) string(x.name(9:end-4)), d));
T = table();  S = struct();
for n = 1:numel(ids)
    H = hostP21Load(char(ids(n)), HOSTROOT);
    A = hostP21PassivePV(H, struct('k', H.k_passive, 'Lsc0', H.Lsc0, 'gamma', H.gamma), f);
    [~, ied] = max(H.ref.V(:, 1));
    kr = H.k_passive/H.k_passive(1);                       % the host's wall-to-wall stiffness ratio
    natH = nativeStaticPassive(kr);
    r = fitRescale(H, natH, A, f);
    PedBeat = H.ref.P(ied, 1);
    lamB = fzero(@(l) pvAt(H, natH, l) - PedBeat, [r.lam 1.3]);
    row = table(ids(n), H.HR, kr(3), 1e3*A.V(i1, 1), A.P(i1, 1), A.P(i1, 2), PedBeat, H.ref.P(ied, 4), H.ref.sigma_pas(ied, 1)/H.ref.sigma(ied, 1), ...
        H.ref.Ls(ied, 1), min(H.ref.Ls(:, 1)), max(H.ref.Ls(:, 3)), min(H.ref.Ls(:, 3)), r.e0(1), ...
        r.lam, r.e1(1), r.e1(3), r.e1(2), r.R1.P(i1, 2) - A.P(i1, 2), r.lam2, r.amp2, r.e2(1), r.e2(3), ...
        r.R1.Ls(i1, 1), r.lam*H.ref.Ls(ied, 1), r.lam*min(H.ref.Ls(:, 1)), r.lam*max(H.ref.Ls(:, 3)), r.lam*min(H.ref.Ls(:, 3)), ...
        lamB, lamB*H.ref.Ls(ied, 1), lamB*min(H.ref.Ls(:, 1)), ...
        'VariableNames', {'fit', 'HR', 'kRatioRV', 'EDV_LV_uL', 'PpasLV_host', 'PpasRV_host', 'PedLV_beat', 'PedRV_beat', 'passiveShareED', ...
        'LsBeatED_host', 'LsBeatMinLV_host', 'LsBeatMaxRV_host', 'LsBeatMinRV_host', 'errED0', ...
        'lam', 'errED_LV', 'errMax_LV', 'errED_RV', 'dPED_RV_kPa', 'lam2', 'amp2', 'errED2', 'errMax2', ...
        'LsStaticED_LV', 'LsBeatED_LV', 'LsBeatMin_LV', 'LsBeatMax_RV', 'LsBeatMin_RV', 'lamB', 'LsBeatED_LV_B', 'LsBeatMin_LV_B'});
    T = [T; row]; %#ok<AGROW>
    S(n).id = ids(n);  S(n).f = f;  S(n).A = A;  S(n).fit = r;
end
disp(T(:, {'fit', 'kRatioRV', 'PpasLV_host', 'PedLV_beat', 'passiveShareED', 'errED0', 'lam', 'errED_LV', 'errMax_LV', 'lam2', 'amp2', 'errED2', 'errMax2'}));
disp(T(:, {'fit', 'PpasRV_host', 'PedRV_beat', 'errED_RV', 'dPED_RV_kPa', 'LsBeatMaxRV_host', 'LsBeatMax_RV', 'LsBeatMin_RV'}));
disp(T(:, {'fit', 'LsBeatED_host', 'LsBeatMinLV_host', 'LsStaticED_LV', 'LsBeatED_LV', 'LsBeatMin_LV', 'lamB', 'LsBeatED_LV_B', 'LsBeatMin_LV_B'}));
rg = @(x) sprintf('%.3f (%.3f-%.3f)', median(x), min(x), max(x));
dr = F.data_range_um;  nx = T.kRatioRV == 1;  N = height(T);
fprintf('\nover %d fits (%d normoxic, %d hypoxic), median (range):\n', N, sum(nx), sum(~nx));
fprintf('  passive share of the LV wall stress at end diastole in the host beat   %s\n', rg(T.passiveShareED));
fprintf('  host passive pressure at EDV / beat EDP (LV)                           %s\n', rg(T.PpasLV_host./T.PedLV_beat));
fprintf('  native law on the un-scaled host: passive LV pressure at EDV / host passive  %s\n', rg(1 + T.errED0));
fprintf('  1 parameter: lam %s; LV |error| at EDV %s, max over the LV curve %s\n', rg(T.lam), rg(abs(T.errED_LV)), rg(T.errMax_LV));
fprintf('     fits with LV |error at EDV| < 5 %%: %d of %d; < 5.6 %%: %d; worst: %s (%.1f %%)\n', sum(abs(T.errED_LV) < 0.05), N, sum(abs(T.errED_LV) < 0.056), T.fit(abs(T.errED_LV) == max(abs(T.errED_LV))), 100*max(abs(T.errED_LV)));
fprintf('     normoxic: lam %s, LV |error at EDV| %s;  hypoxic: lam %s, LV |error at EDV| %s\n', rg(T.lam(nx)), rg(abs(T.errED_LV(nx))), rg(T.lam(~nx)), rg(abs(T.errED_LV(~nx))));
fprintf('  2 parameters: lam %s, amplitude %s; LV |error| at EDV %s; max %s\n', rg(T.lam2), rg(T.amp2), rg(abs(T.errED2)), rg(T.errMax2));
fprintf('  RV (predicted, not fitted): normoxic relative error at EDV %s;\n', rg(T.errED_RV(nx)));
fprintf('     hypoxic: host passive RV pressure at EDV %s kPa against a beat EDP of %s kPa; native - host %s kPa\n', rg(T.PpasRV_host(~nx)), rg(T.PedRV_beat(~nx)), rg(T.dPED_RV_kPa(~nx)));
fprintf('     RV sarcomere length at its longest in the host beat: hypoxic %s um, normoxic %s um\n', rg(T.LsBeatMaxRV_host(~nx)), rg(T.LsBeatMaxRV_host(nx)));
fprintf('  LV end-diastolic SL in the beat (um): host %s -> re-scaled %s; static at EDV, re-scaled %s\n', rg(T.LsBeatED_host), rg(T.LsBeatED_LV), rg(T.LsStaticED_LV));
fprintf('  re-scaled beat minimum SL (um): LV %s, RV %s   (law fitted on %.2f-%.2f, data %.2f-%.2f)\n', rg(T.LsBeatMin_LV), rg(T.LsBeatMin_RV), F.fit_range_um, dr);
fprintf('  fits whose re-scaled LV beat stays inside the data range: %d of %d; whose LV end diastole is inside it: %d of %d; inside the in-vivo 1.75-1.90: %d\n', ...
    sum(T.LsBeatMin_LV >= dr(1) & T.LsBeatED_LV <= dr(2)), N, sum(T.LsBeatED_LV >= dr(1) & T.LsBeatED_LV <= dr(2)), N, sum(T.LsBeatED_LV >= 1.75 & T.LsBeatED_LV <= 1.90));
fprintf('  target B (native passive alone carries the beat EDP): lam %s; LV SL in the beat: end diastole %s, minimum %s\n', rg(T.lamB), rg(T.LsBeatED_LV_B), rg(T.LsBeatMin_LV_B));

% ---- sensitivity on Nx51: what the passive data leave open
k51 = find(ids == "Nx51");  H = hostP21Load('Nx51', HOSTROOT);  A = S(k51).A;
amps = cell2mat(struct2cell(F.shared.amplitude_rel_geomean));
vars = {'native (Lsc0 1.51)', nat};
for L0 = [1.3 1.8]
    l = F.Lsc0_ladder(abs([F.Lsc0_ladder.Lsc0] - L0) < 1e-9);
    vars(end+1, :) = {sprintf('Lsc0 %.1f', L0), struct('k', l.k, 'Lsc0', L0, 'gamma', l.gamma)}; %#ok<SAGROW>
end
vars(end+1, :) = {sprintf('softest preparation (x%.2f)', min(amps)), nativeStaticPassive(min(amps))};
vars(end+1, :) = {sprintf('stiffest preparation (x%.2f)', max(amps)), nativeStaticPassive(max(amps))};
fprintf('\nsensitivity on Nx51 (1 parameter):\n   %-32s %7s %9s %9s %10s %10s\n', 'law', 'lam', 'errED %', 'errMax %', 'LV ED SL', 'LV min SL');
Sens = table();
for v = 1:size(vars, 1)
    r = fitRescale(H, vars{v, 2}, A, f);
    fprintf('   %-32s %7.3f %9.1f %9.1f %10.3f %10.3f\n', vars{v, 1}, r.lam, 100*r.e1(1), 100*r.e1(3), r.lam*T.LsBeatED_host(k51), r.lam*T.LsBeatMinLV_host(k51));
    Sens = [Sens; table(string(vars{v, 1}), r.lam, r.e1(1), r.e1(3), r.lam*T.LsBeatED_host(k51), r.lam*T.LsBeatMinLV_host(k51), ...
        'VariableNames', {'law', 'lam', 'errED', 'errMax', 'LsBeatED_LV', 'LsBeatMin_LV'})]; %#ok<AGROW>
end
save(fullfile(an, 'results', 'host_rescale.mat'), 'T', 'S', 'Sens', 'F');
writetable(T, fullfile(an, 'figures', 'host_rescale.csv'));
writetable(Sens, fullfile(an, 'figures', 'host_rescale_sensitivity.csv'));

% ---- figures
r = S(k51).fit;  kH = find(ids == "Hx1");  rH = S(kH).fit;  AH = S(kH).A;
fg = figure('Visible', 'off', 'Position', [100 100 1150 430]);
pan = {A, r, 1, 'LV, normoxic fit Nx51 (fitted)'; A, r, 2, 'RV, normoxic fit Nx51 (predicted)'; AH, rH, 1, 'LV, hypoxic fit Hx1 (fitted)'};
for c = 1:3
    subplot(1, 3, c);  hold on;  Ac = pan{c, 1};  rc = pan{c, 2};  j = pan{c, 3};
    plot(1e3*Ac.V(:, j), Ac.P(:, j), 'k-', 'LineWidth', 2.5);
    plot(1e3*Ac.V(:, j), rc.R0.P(:, j), 'Color', [0.2 0.4 0.8], 'LineStyle', '--', 'LineWidth', 1.2);
    plot(1e3*Ac.V(:, j), rc.R1.P(:, j), 'r-', 'LineWidth', 1.3);
    set(gca, 'YScale', 'log');  xlabel('volume (\muL)');  ylabel('passive pressure (kPa)');  grid on;  title(pan{c, 4}, 'FontSize', 9);
    legend({'host passive law', 'native law, host as it is', sprintf('native law, lengths x%.3f', rc.lam)}, 'Location', 'southeast', 'FontSize', 7);
end
sgtitle('Sarcomere lengths x0.90 put the measured passive on the host''s passive pressure-volume relation', 'FontSize', 11);
exportgraphics(fg, fullfile(an, 'figures', 'host_rescale_pv.png'), 'Resolution', 120);  close(fg);

fg = figure('Visible', 'off', 'Position', [100 100 1150 430]);
subplot(1, 2, 1);  hold on;  x = 1:N;
patch([0 20 20 0], [dr(1) dr(1) dr(2) dr(2)], [1 0 0], 'FaceAlpha', 0.07, 'EdgeColor', 'none');
patch([0 20 20 0], [1.75 1.75 1.90 1.90], [0 0.5 0], 'FaceAlpha', 0.12, 'EdgeColor', 'none');
for n = x
    plot([n n] - 0.2, [T.LsBeatMinLV_host(n) T.LsBeatED_host(n)], 'k-', 'LineWidth', 3);
    plot([n n], [T.LsBeatMin_LV(n) T.LsBeatED_LV(n)], 'r-', 'LineWidth', 3);
    plot([n n] + 0.2, [T.LsBeatMin_LV_B(n) T.LsBeatED_LV_B(n)], '-', 'Color', [0.2 0.4 0.8], 'LineWidth', 3);
end
set(gca, 'XTick', x, 'XTickLabel', T.fit, 'XTickLabelRotation', 90);  ylim([1.3 2.5]);  xlim([0 20]);  ylabel('LV sarcomere length over the beat (\mum)');
title({'black: host; red: scaled to the host''s passive relation (A)', 'blue: native passive carries the whole diastolic pressure (B)'}, 'FontSize', 9);
text(0.3, 2.45, 'pink band: passive data; green band: rat end diastole in vivo', 'FontSize', 8);
subplot(1, 2, 2);  hold on;
bar(x, 100*T.PpasLV_host./T.PedLV_beat, 'FaceColor', [0.6 0.6 0.6]);
set(gca, 'XTick', x, 'XTickLabel', T.fit, 'XTickLabelRotation', 90);  xlim([0 20]);  ylabel('passive part of the host''s end-diastolic LV pressure (%)');
title('In the host, most of the end-diastolic pressure is active', 'FontSize', 9);
exportgraphics(fg, fullfile(an, 'figures', 'host_rescale_sl.png'), 'Resolution', 120);  close(fg);
diary off;

function P = pvAt(H, pas, lam)
R = hostP21PassivePV(hostP21Rescale(H, struct('lam', lam)), pas, 1);  P = R.P(1, 1);
end

function r = fitRescale(H, pas, A, f)
% lam alone, and lam with one amplitude, fitted on the LV curve.
% Errors, relative: [LV at EDV, RV at EDV, max |.| over the LV curve]
i1 = find(abs(f - 1) < 1e-9);
pv  = @(q) hostP21PassivePV(hostP21Rescale(H, struct('lam', q(1))), struct('k', pas.k*q(2), 'Lsc0', pas.Lsc0, 'gamma', pas.gamma), f);
err = @(R) [R.P(i1, 1)/A.P(i1, 1) - 1, R.P(i1, 2)/A.P(i1, 2) - 1, max(abs(R.P(:, 1)./A.P(:, 1) - 1))];
cq  = @(q) costPV(q, pv, A);
r.lam = fminbnd(@(l) cq([l 1]), 0.8, 1.2, optimset('TolX', 1e-7));
q2 = fminsearch(cq, [r.lam 1], optimset('TolX', 1e-6, 'TolFun', 1e-10, 'MaxFunEvals', 600, 'Display', 'off'));
r.lam2 = q2(1);  r.amp2 = q2(2);
r.R0 = pv([1 1]);  r.R1 = pv([r.lam 1]);  r.R2 = pv(q2);
r.e0 = err(r.R0);  r.e1 = err(r.R1);  r.e2 = err(r.R2);
end

function c = costPV(q, pv, A)
c = 1e3;
if q(1) < 0.8 || q(1) > 1.2 || q(2) < 0.1 || q(2) > 10, return; end
R = pv(q);
if all(isfinite(R.P(:, 1))) && all(R.P(:, 1) > 0) && all(R.res < 1e-8), c = mean(log(R.P(:, 1)./A.P(:, 1)).^2); end
end
