% MAKEFIGURES  Land-in-T-World reference vs the cross-bridge model: rodent incumbent, literature
% prior, uniform-slowing sweep and the group fits. Reads results/*_fit.mat and sweep_uniform.mat,
% writes results/humanize_land.png and results/summary.csv.
here = fileparts(mfilename('fullpath'));  res = fullfile(here, 'results');
names = {'base', 'prior', 'g4', 'g4_valid', 'g4_twonly'};
lbl   = {'rodent incumbent', 'literature prior', 'fit g4 (Land k_{tr}+FV)', 'fit g4\_valid (twitch+human k_{tr})', 'fit g4\_twonly (twitch)'};
F = {};  keep = false(size(names));
for i = 1:numel(names)
    f = fullfile(res, [names{i} '_fit.mat']);
    if exist(f, 'file'), S = load(f); F{end+1} = S.F; keep(i) = true; end %#ok<SAGROW>
end
lbl = lbl(keep);  L = F{1}.L;
col = lines(numel(F));
fig = figure('Color', 'w', 'Position', [60 60 1300 760], 'Visible', 'off');
tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile; hold on;            % twitch, fraction of Fmax
plot(1e3*L.tb, L.Ftw_n, 'k', 'LineWidth', 2.5);
for i = 1:numel(F), plot(1e3*F{i}.X.tb, F{i}.X.Ftw_n, 'Color', col(i, :), 'LineWidth', 1.3); end
xlabel('time after stimulus (ms)');  ylabel('F / F_{max}');  title('1 Hz twitch, T-World Ca');
legend(['Land (T-World)', lbl], 'Location', 'northeast', 'FontSize', 7);  xlim([0 700]);

nexttile; hold on;            % twitch normalised to peak
plot(1e3*L.tb, (L.Ftw - L.Ftw(1))/L.tw.amp, 'k', 'LineWidth', 2.5);
for i = 1:numel(F), X = F{i}.X; plot(1e3*X.tb, (X.Ftw - X.Ftw(1))/X.tw.amp, 'Color', col(i, :), 'LineWidth', 1.3); end
xlabel('time after stimulus (ms)');  ylabel('developed / peak');  title('twitch shape');  xlim([0 700]);

nexttile; hold on;            % force-pCa
plot(L.pCa, L.Fn_pCa, 'ko-', 'LineWidth', 2, 'MarkerFaceColor', 'k');
for i = 1:numel(F), plot(F{i}.X.pCa, F{i}.X.Fn_pCa, 's-', 'Color', col(i, :)); end
set(gca, 'XDir', 'reverse');  xlabel('pCa');  ylabel('F / F_{max}');  title('steady force-Ca (Land thin filament)');

nexttile; hold on;            % ktr traces
plot(1e3*L.ktr_t, L.ktr_F/L.ktr_F(end), 'k', 'LineWidth', 2.5);
for i = 1:numel(F), X = F{i}.X; plot(1e3*X.ktr_t, X.ktr_F/X.ktr_F(end), 'Color', col(i, :), 'LineWidth', 1.3); end
xline(1e3*log(2)/18, ':', 'human 37 C k_{tr} 18 s^{-1} t_{1/2}');
xlabel('time after reset (ms)');  ylabel('F / F_{ss}');  title('force redevelopment (max Ca)');  xlim([0 400]);

nexttile; hold on;            % FV
plot(L.FV_v, L.FV_fn, 'ko-', 'LineWidth', 2, 'MarkerFaceColor', 'k');
for i = 1:numel(F), plot(F{i}.X.FV_v, F{i}.X.FV_fn, 's-', 'Color', col(i, :)); end
xlabel('shortening velocity (ML/s)');  ylabel('F / F_0');  title('force-velocity (Land: extrapolation)');  ylim([-0.1 1.05]);

nexttile; hold on;            % uniform sweep: ktr vs twitch timing
U = load(fullfile(res, 'sweep_uniform.mat'));  T = U.T;
yyaxis left;  plot(T.factor, T.TTP, 'o-', T.factor, T.RT50, 's-');  ylabel('ms');
yline(L.tw.TTP, '--', 'Land TTP');  yline(L.tw.RT50, ':', 'Land RT50');
yyaxis right; plot(T.factor, T.ktr, 'd-');  ylabel('k_{tr} (s^{-1})');
yline(L.ktr, '--', 'Land k_{tr}');  yline(18, ':', 'human 37 C');
set(gca, 'XScale', 'log');  xlabel('uniform factor on all 8 cycle rates');  title('one speed cannot match both');
exportgraphics(fig, fullfile(res, 'humanize_land.png'), 'Resolution', 130);

% summary table
rows = [{'Land (T-World)'}, lbl];
Xs = [{L}, cellfun(@(f) f.X, F, 'UniformOutput', false)];
S = table();
S.set = rows(:);
S.factors = [{''}; cellfun(@(f) mat2str(f.factor', 3), F(:), 'UniformOutput', false)];
S.cost = [NaN; cellfun(@(f) f.cost, F(:))];
S.Fmax = cellfun(@(x) x.Fmax, Xs(:));  S.pCa50 = cellfun(@(x) x.pCa50, Xs(:));  S.nH = cellfun(@(x) x.nH, Xs(:));
S.ktr = cellfun(@(x) x.ktr, Xs(:));  S.TTP = cellfun(@(x) x.tw.TTP, Xs(:));
S.RT50 = cellfun(@(x) x.tw.RT50, Xs(:));  S.RT90 = cellfun(@(x) x.tw.RT90, Xs(:));
S.amp_Fmax = cellfun(@(x) x.tw.amp/x.Fmax, Xs(:));
S.FV1 = cellfun(@(x) x.FV_fn(x.FV_v == 1), Xs(:));
S.R2T = [NaN; cellfun(@(f) f.X.R2T, F(:))];  S.att = [NaN; cellfun(@(f) f.X.att, F(:))];
disp(S);  writetable(S, fullfile(res, 'summary.csv'));
