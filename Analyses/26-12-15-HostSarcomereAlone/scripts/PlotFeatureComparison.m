%% PlotFeatureComparison  The objective's features for the host sarcomere, the data and our model (#130).
% Asked by the PI in the review of 2026-12-17. Reads results/hostSarcomere.mat and
% results/ours.mat, runs nothing. The slack features come from extractSlackAttributes,
% the function the objective uses, on three traces of the 03/27 8 mM slack record:
% the data, our model (robust1_seed) and the host sarcomere, unchanged.
% The host's run is valid for the first three releases only (it stops at the fourth),
% so its features are extracted from a record cut before the fourth release.
% -> figures/feature_comparison.png, results/features.mat, a table in the command window
here = fileparts(mfilename('fullpath'));  ana = fileparts(here);  root = fileparts(fileparts(ana));
addpath(genpath(fullfile(root, 'Model')));  addpath(genpath(fullfile(root, 'Auxiliary')));
L = load(fullfile(ana, 'results', 'hostSarcomere.mat'));  res = L.res;
L = load(fullfile(ana, 'results', 'ours.mat'));  ours = L.ours;
figD = fullfile(ana, 'figures');
cD = [0 0 0];  cO = [0.16 0.44 0.70];  cH = [0.80 0.25 0.20];

A = res.S4.slack.asis;  vt = A.vt;  nHost = 3;
F = struct();
F.data = extractSlackAttributes(A.data(:, 1), A.data(:, 3), A.data(:, 2), vt, [], [], false, true);
[tu, iu] = unique(ours.slack.t);
F.ours = extractSlackAttributes(tu, ours.slack.F(iu), ours.slack.SL(iu), vt, [], [], false, false);
tEnd = vt(2 + 4*nHost, 1);  k = vt(:, 1) < tEnd;  vtH = [vt(k, :); tEnd 0 0 vt(find(k, 1, 'last'), 4)];
[tu, iu] = unique(A.t);  m = tu <= tEnd;
F.host = extractSlackAttributes(tu(m), A.sigma(iu(m)), A.Ls(iu(m)), vtH, [], [], false, false);
save(fullfile(ana, 'results', 'features.mat'), 'F');

% feature, label, divide by the trace's own steady force, factor
P = {'t0',        'slack time t0 (ms)',                          false, 1e3
     'ktr',       'redevelopment rate after the release (1/s)',  false, 1
     'A',         'redevelopment amplitude / steady force',      true,  1
     'peak1_y',   're-stretch: first peak / steady force',       true,  1
     'vall_y',    're-stretch: valley after the peak / steady',  true,  1
     'peak2',     're-stretch: second peak / steady force',      true,  1
     'rsK80',     'recovery rate after the re-stretch (1/s)',    false, 1
     'peak1_dSL', 'stretch travelled to the first peak (\mum)',  false, 1};
who = {'data', 'ours', 'host'};  col = {cD, cO, cH};  mk = {'o', 's', '^'};
f = figure('Color', 'w', 'Position', [60 60 1150 900]);  tiledlayout(3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
fprintf('%-10s %-5s %s\n', 'feature', 'trace', 'release 1..5 (as plotted)');
for j = 1:size(P, 1)
    nexttile;  hold on;  box on;
    for w = 1:3
        q = F.(who{w});  y = q.(P{j, 1})*P{j, 4};
        if P{j, 3}, y = y./q.steady(1:numel(y)); end
        plot(1:numel(y), y, ['-' mk{w}], 'Color', col{w}, 'MarkerFaceColor', col{w}, 'LineWidth', 1.6, 'MarkerSize', 6);
        fprintf('%-10s %-5s %s\n', P{j, 1}, who{w}, mat2str(round(y, 3)));
    end
    xlim([0.7 5.3]);  xticks(1:5);  title(P{j, 2}, 'FontWeight', 'normal');
    if j >= 7, xlabel('slack release (7, 9, 11, 13, 15 % of length)'); end
    if j == 1
        legend({'Baker data, 03/27, 8 mM ATP', 'our model (robust1\_seed)', 'host sarcomere, unchanged (3 releases)'}, 'Location', 'northwest', 'Box', 'off');
    end
end
% force-velocity, the ninth panel: force after 0.1 ML of shortening over isometric force
nexttile;  hold on;  box on;
q = res.S3.host_sat;
plot(ours.fvData.vML, ours.fvData.F/ours.fvData.F(1), 'o', 'Color', cD, 'MarkerFaceColor', cD, 'MarkerSize', 6);
plot(ours.fv.vML, ours.fv.F/ours.fv.F(1), '-s', 'Color', cO, 'MarkerFaceColor', cO, 'LineWidth', 1.6, 'MarkerSize', 6);
plot(q.vML, q.short.Fact/q.F0, '-', 'Color', cH, 'LineWidth', 1.6);
xlim([0 8.3]);  ylim([0 1.05]);  xlabel('shortening velocity (ML/s)');  title('force-velocity: force / isometric force', 'FontWeight', 'normal');
set(findall(f, 'Type', 'axes'), 'FontSize', 10);
exportgraphics(f, fullfile(figD, 'feature_comparison.png'), 'Resolution', 160);
fprintf('ktr protocol: data and host see the report; ours k80 %.1f /s\n', ours.ktr.feat.ktrP_k80);
fprintf('written %s\n', fullfile(figD, 'feature_comparison.png'));
