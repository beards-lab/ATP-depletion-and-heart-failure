%% PlotHostSarcomere  Figures of the report (#130) from results/hostSarcomere.mat and results/ours.mat.
here = fileparts(mfilename('fullpath'));  ana = fileparts(here);
L = load(fullfile(ana, 'results', 'hostSarcomere.mat'));  res = L.res;
L = load(fullfile(ana, 'results', 'ours.mat'));  ours = L.ours;
figD = fullfile(ana, 'figures');  if ~isfolder(figD), mkdir(figD); end
cD = [0 0 0];  cO = [0.16 0.44 0.70];  cH = [0.80 0.25 0.20];  cG = [0.90 0.60 0.10];  ML = res.ML;
walls = {'LV', 'SEP', 'RV'};  mk = {'o', 's', '^'};

%% Fig 1  force-velocity: the host sarcomere alone, the walls in the beat, our model, the data
f = figure('Color', 'w', 'Position', [80 80 820 520]);  hold on;  box on;
q = res.S3.host_sat;
plot(q.vML, q.short.Fact/q.F0, '-', 'Color', cH, 'LineWidth', 2);
plot(q.vML, q.long.Fact/q.F0, '--', 'Color', cH, 'LineWidth', 2);
plot(ours.fv.vML, ours.fv.F/ours.fv.F(1), '-', 'Color', cO, 'LineWidth', 2);
plot(ours.fvData.vML, ours.fvData.F/ours.fvData.F(1), 'o', 'Color', cD, 'MarkerFaceColor', cD, 'MarkerSize', 6);
for i = 1:3
    b = res.S1b.(walls{i});
    plot(b.vLscPeak/ML, b.retained, mk{i}, 'Color', cH, 'MarkerFaceColor', 'w', 'MarkerSize', 11, 'LineWidth', 2);
end
yline(0, ':', 'Color', [0.5 0.5 0.5]);
xlim([0 20]);  ylim([-0.4 1.1]);
xlabel('shortening velocity (muscle lengths per second; 1 ML = 2.0 \mum of sarcomere)');
ylabel('cross-bridge force / isometric force');
legend({'host sarcomere alone, after 0.1 ML of shortening', 'host sarcomere alone, after 0.2 ML of shortening', ...
        'our model (robust1\_seed), after 0.1 ML', 'Baker data, 8 mM ATP', ...
        'LV wall in the TriSeg beat, at its fastest', 'septum', 'RV wall'}, 'Location', 'southwest', 'Box', 'off');
title('The host sarcomere loses force with distance shortened, not with speed');
set(gca, 'FontSize', 11);
exportgraphics(f, fullfile(figD, 'force_velocity.png'), 'Resolution', 160);

%% Fig 2  the LV wall in the TriSeg beat
b = res.S1b.LV;  s = res.S1.LV;
f = figure('Color', 'w', 'Position', [80 80 820 760]);  tl = tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;  hold on;  box on;
plot(1e3*b.t, b.Ls, '-', 'Color', cD, 'LineWidth', 1.8);
ylabel('sarcomere length (\mum)');  xline(1e3*b.tPeak, ':');  title('LV wall of the host, fit Nx51, one beat (185 ms)');
nexttile;  hold on;  box on;
plot(1e3*b.t, -b.dLsc/ML, '-', 'Color', cH, 'LineWidth', 1.8);  yline(0, ':');  xline(1e3*b.tPeak, ':');
ylabel('shortening velocity (ML/s)');
text(1e3*b.tPeak + 3, 0.9*b.vLscPeak/ML, sprintf('%.1f ML/s', b.vLscPeak/ML), 'Color', cH, 'FontSize', 11);
nexttile;  hold on;  box on;
plot(1e3*b.isoT, b.isoSigmaAct, '--', 'Color', cO, 'LineWidth', 1.8);
plot(1e3*b.t, b.sigmaAct, '-', 'Color', cH, 'LineWidth', 1.8);
plot(1e3*s.t(1:4:end), s.sigmaXB(1:4:end), '.', 'Color', cD, 'MarkerSize', 9);
xline(1e3*b.tPeak, ':');  ylabel('cross-bridge stress (kPa)');  xlabel('time in the beat (ms)');
legend({sprintf('sarcomere alone, same Ca, length held at %.2f \\mum', b.LsHold), 'sarcomere alone on the wall''s length signal', 'stored TriSeg run of the host'}, 'Location', 'northeast', 'Box', 'off');
set(findall(f, 'Type', 'axes'), 'FontSize', 11, 'XLim', [0 185]);
exportgraphics(f, fullfile(figD, 'triseg_beat_LV.png'), 'Resolution', 160);

% the ejection burst: from 10 % of the peak velocity before the peak to 10 % after it
for i = 1:3
    b = res.S1b.(walls{i});  v = -b.dLsc;  ip = find(b.t >= b.tPeak, 1);
    i1 = find(v(1:ip) < 0.1*b.vLscPeak, 1, 'last');  i2 = ip + find(v(ip:end) < 0.1*b.vLscPeak, 1) - 1;
    fprintf('burst %-3s: %.1f..%.1f ms (%.1f ms), Lsc %.3f -> %.3f um (%.3f um = %.3f ML); XB stress at its end %.1f kPa = %.0f %% of the held-length twitch at that instant (%.1f kPa)\n', ...
        walls{i}, 1e3*b.t(i1), 1e3*b.t(i2), 1e3*(b.t(i2) - b.t(i1)), b.Lsc(i1), b.Lsc(i2), b.Lsc(i1) - b.Lsc(i2), (b.Lsc(i1) - b.Lsc(i2))/ML, ...
        b.sigmaAct(i2), 100*b.sigmaAct(i2)/interp1(b.isoT, b.isoSigmaAct, b.t(i2)), interp1(b.isoT, b.isoSigmaAct, b.t(i2)));
end

%% Fig 3  Baker's protocols
f = figure('Color', 'w', 'Position', [60 60 980 1120]);  tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
names = {'ktr', 'stairs', 'slack', 'slack'};   % the fourth panel zooms on the third slack release
ttl = {'ktr protocol (release, hold, re-stretch, redevelopment)', 'staircase (seven 1 % steps, then 3 %)', 'slack + re-stretch (five releases)', ...
       'zoom: the third slack release (11 % of length), redevelopment and re-stretch'};
for p = 1:4
    A = res.S4.(names{p}).asis;  Fz = res.S4.(names{p}).srxFrozen;  dt = A.data;  o = ours.(names{p});
    nexttile;  hold on;  box on;
    if p >= 3
        w = dt(:, 1) > A.tRef - 0.2 & dt(:, 1) < A.tRef - 0.01;  yd = dt(:, 3)/mean(dt(w, 3));
        [to, iu] = unique(o.t);  Fo = o.F(iu);  yo = Fo/interp1(to, Fo, A.tRef - 0.05);   % the solver has no point in the 0.2 s before the release, so interpolate
    else
        yd = dt(:, 3);  [to, iu] = unique(o.t);  yo = o.F(iu)/o.Fref;
    end
    plot(dt(:, 1) - A.tRef, yd, '-', 'Color', cD, 'LineWidth', 1);
    plot(to - A.tRef, yo, '-', 'Color', cO, 'LineWidth', 1.6);
    plot(Fz.t - A.tRef, Fz.sigma/Fz.Fref, '--', 'Color', cG, 'LineWidth', 1.2);
    plot(A.t - A.tRef, A.sigma/A.Fref, '-', 'Color', cH, 'LineWidth', 1.8);
    if A.failed, plot(A.tFail - A.tRef, A.sigma(end)/A.Fref, 'x', 'Color', cH, 'MarkerSize', 12, 'LineWidth', 2.5); end
    yline(0, ':', 'Color', [0.5 0.5 0.5]);
    switch p
        case 1, xlim([-0.002 0.076]);  ylim([-1 2.2]);
        case 2, xlim([-0.05 1.1]);     ylim([0.9 1.35]);
        case 3, xlim([-0.1 3.5]);      ylim([-0.7 1.5]);
        case 4, xlim([1.19 1.62]);     ylim([-0.7 1.5]);
    end
    ylabel('force / isometric force');  title(ttl{p});
    if p == 1
        legend({'Baker data, 03/27, 8 mM ATP', 'our model (robust1\_seed)', 'host sarcomere, force-dependent recruitment frozen (diagnostic)', ...
                'host sarcomere, unchanged', 'integration stops'}, 'Location', 'southeast', 'Box', 'off');
    end
end
xlabel('time from the first length change (s)');
set(findall(f, 'Type', 'axes'), 'FontSize', 11);
exportgraphics(f, fullfile(figD, 'baker_protocols.png'), 'Resolution', 160);
fprintf('figures written to %s\n', figD);
