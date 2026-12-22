%% PlotHostForceCalcium  Figures and derived numbers of the report (#133) from results/forceCalcium.mat.
here = fileparts(mfilename('fullpath'));  ana = fileparts(here);
hs = fullfile(fileparts(ana), '26-12-15-HostSarcomereAlone');
L = load(fullfile(ana, 'results', 'forceCalcium.mat'));  res = L.res;
L = load(fullfile(hs, 'results', 'ours.mat'));  ours = L.ours;
figD = fullfile(ana, 'figures');  if ~isfolder(figD), mkdir(figD); end
fid = fopen(fullfile(ana, 'results', 'forceCalcium_derived_log.txt'), 'w');
cD = [0 0 0];  cO = [0.16 0.44 0.70];  cH = [0.80 0.25 0.20];  cG = [0.90 0.60 0.10];  cN = [0.35 0.60 0.30];
walls = {'LV', 'SEP', 'RV'};  wname = {'LV wall', 'septum', 'RV wall'};
G = res.S1.host;  B = res.S1.bench;  GL = res.S1.lookup;   % GL: host metabolites, 1.6-2.3 um, for the beat's lookups

%% derived: the steady force that the instantaneous thin-filament activation N would support
% N is the host's state for the switched-off (non-permissive) share of the thin filament.
% (inverts the steady N(Ca) at the instant's length; no new simulation)
for i = 1:3
    q = res.S2.(walls{i});  FN = zeros(size(q.t));
    for k = 1:numel(q.t)
        ls = min(max(q.Ls(k), GL.Ls(1)), GL.Ls(end));
        Nrow = interp1(GL.Ls, GL.N, ls);  Frow = interp1(GL.Ls, GL.F, ls);
        [Nu, iu] = unique(Nrow);
        FN(k) = interp1(Nu, Frow(iu), min(max(q.N(k), Nu(1)), Nu(end)));
    end
    q.FN = FN;  q.normN = q.sigmaAct./FN;
    [~, iv] = max(q.vLs);  [~, ic] = max(q.Ca);  [~, in] = min(q.N);
    q.tNpeak = q.t(in);
    msg = sprintf(['derived %-3s: switched-off share of the thin filament N falls to %.2f at %.1f ms (Ca peak at %.1f ms; steady N at peak Ca would be %.2f). ', ...
        'At peak shortening (%.1f ms): Ca %.2f uM, N %.2f, steady force for that Ca %.1f kPa, for that N %.1f kPa, XB stress %.1f kPa ', ...
        '-> stress/N-available %.2f. Over ejection stress/N-available %.2f..%.2f\n'], walls{i}, q.N(in), 1e3*q.tNpeak, 1e3*q.t(ic), q.Nss(ic), ...
        1e3*q.t(iv), q.Ca(iv), q.N(iv), q.Fss(iv), FN(iv), q.sigmaAct(iv), q.normN(iv), min(q.normN(q.ej)), max(q.normN(q.ej)));
    fprintf('%s', msg);  fprintf(fid, '%s', msg);
    res.S2.(walls{i}) = q;
end
tw = res.S3;
%% derived: the same reference (c) applied to the length-held twitch (2.0 um, same calcium), against the LV beat
% Added after the review of 2026-12-22: a flat ratio over ejection is not "no effect of shortening"
% unless the ratio is also flat when the length is held.
i20 = abs(GL.Ls - 2.0) < 1e-9;  [Nu, iu] = unique(GL.N(i20, :));  Fu = GL.F(i20, iu);
tw.FN = interp1(Nu, Fu, min(max(tw.N, Nu(1)), Nu(end)));  tw.normN = tw.sigmaAct./tw.FN;
q = res.S2.LV;  ej = q.ej;  tms = 1e3*q.t;  [~, iv] = max(q.vLs);  ie = find(ej, 1, 'last');  i0 = find(ej, 1);
hp = q.sigmaAct > 0.5*max(q.sigmaAct);  at = @(x, t0) interp1(tms, x, t0);
r1N = q.sigmaAct./(q.Fsat.*(1 - q.N));                      % stress / (saturating force x switched-on share)
msg = sprintf(['derived: reference (c) on the length-held twitch (2.0 um) over the LV ejection window: %.2f..%.2f (LV beat %.2f..%.2f). ', ...
    'Start of ejection (%.1f ms): beat %.3f, held %.3f. Peak shortening (%.1f ms): beat %.3f, held %.3f (beat/held %.2f). ', ...
    'End of ejection (%.1f ms, LV Ls %.3f um): beat %.3f, held %.3f (beat/held %.2f)\n'], ...
    min(tw.normN(ej)), max(tw.normN(ej)), min(q.normN(ej)), max(q.normN(ej)), tms(i0), q.normN(i0), tw.normN(i0), ...
    tms(iv), q.normN(iv), tw.normN(iv), q.normN(iv)/tw.normN(iv), tms(ie), q.Ls(ie), q.normN(ie), tw.normN(ie), q.normN(ie)/tw.normN(ie));
fprintf('%s', msg);  fprintf(fid, '%s', msg);
msg = sprintf(['derived: LV reference (c) ratio outside ejection: %.2f at 5 ms, %.2f at 80 ms; %.2f..%.2f while the stress is above half its peak (%.1f..%.1f ms). ', ...
    'Stress/(saturating force x (1-N)) over reference (c) ratio in ejection: %.3f..%.3f\n'], at(q.normN, 5), at(q.normN, 80), ...
    min(q.normN(hp)), max(q.normN(hp)), min(tms(hp)), max(tms(hp)), min(r1N(ej)./q.normN(ej)), max(r1N(ej)./q.normN(ej)));
fprintf('%s', msg);  fprintf(fid, '%s', msg);
for i = 1:3
    q = res.S2.(walls{i});
    msg = sprintf('derived %-3s: Ls %.3f..%.3f um over the beat, %.3f..%.3f um in ejection; lookup grid %.1f..%.1f um\n', walls{i}, min(q.Ls), max(q.Ls), min(q.Ls(q.ej)), max(q.Ls(q.ej)), GL.Ls(1), GL.Ls(end));
    fprintf('%s', msg);  fprintf(fid, '%s', msg);
end
[~, i50u] = min(abs(tw.Ca(1:find(tw.Ca == max(tw.Ca), 1)) - (min(tw.Ca) + 0.5*(max(tw.Ca) - min(tw.Ca)))));
caAbove = tw.t(tw.Ca > min(tw.Ca) + 0.5*(max(tw.Ca) - min(tw.Ca)));
msg = sprintf('derived: Ca transient %.3f..%.2f uM, above half amplitude for %.1f ms of a %.0f ms beat; isometric twitch N minimum %.2f\n', ...
    min(tw.Ca), max(tw.Ca), 1e3*(caAbove(end) - caAbove(1)), 1e3*tw.t(end), min(tw.N));
fprintf('%s', msg);  fprintf(fid, '%s', msg);  fclose(fid);

%% Fig 1  steady force against pCa
f = figure('Color', 'w', 'Position', [80 80 1100 520]);
cm = [linspace(0.75, 0.45, 6)', linspace(0.80, 0.05, 6)', linspace(0.85, 0.10, 6)'];
subplot(1, 2, 1);  hold on;  box on;
for i = 1:numel(G.Ls), h(i) = plot(G.pCa, G.F(i, :), '-', 'Color', cm(i, :), 'LineWidth', 2); end %#ok<SAGROW>
hb = plot(B.pCa, B.F(abs(B.Ls - 2.2) < 1e-9, :), '--', 'Color', cO, 'LineWidth', 1.5);
xline(-log10(max(tw.Ca)*1e-6), ':', 'peak Ca of the beat', 'LabelVerticalAlignment', 'top', 'LabelHorizontalAlignment', 'left');
xline(-log10(min(tw.Ca)*1e-6), ':', 'diastolic Ca', 'LabelVerticalAlignment', 'top', 'LabelHorizontalAlignment', 'left');
set(gca, 'XDir', 'reverse', 'FontSize', 11);  xlim([4.5 7]);
xlabel('pCa');  ylabel('steady cross-bridge stress (kPa)');
legend([h(1) h(end) hb], {'1.8 \mum, in-vivo metabolites', '2.3 \mum (0.1 \mum steps between)', '2.2 \mum, bench metabolites (no ADP, no phosphate)'}, 'Location', 'southoutside', 'Box', 'off');
title('Steady force against calcium');
subplot(1, 2, 2);  hold on;  box on;
plot(G.Ls, [G.fit.pCa50], 'o-', 'Color', cH, 'MarkerFaceColor', cH, 'LineWidth', 2);
plot(B.Ls, [B.fit.pCa50], 's--', 'Color', cO, 'MarkerFaceColor', cO, 'LineWidth', 1.5);
xlabel('sarcomere length (\mum)');  ylabel('pCa at half-maximal force');
legend({'in-vivo metabolites', 'bench metabolites'}, 'Location', 'northwest', 'Box', 'off');
title(sprintf('Half-activation shifts %.2f pCa per \\mum', G.dpCa50dLs));  set(gca, 'FontSize', 11);
exportgraphics(f, fullfile(figD, 'force_pCa.png'), 'Resolution', 160);

%% Fig 2  the LV beat: what calcium would support, and what the wall carries
q = res.S2.LV;
f = figure('Color', 'w', 'Position', [80 80 1650 430]);
subplot(1, 3, 1);  hold on;  box on;
plot(1e3*q.t, q.Fss, '-', 'Color', cG, 'LineWidth', 2);
plot(1e3*q.t, q.FN, '-', 'Color', cN, 'LineWidth', 2);
plot(1e3*q.t, q.sigmaAct, '-', 'Color', cH, 'LineWidth', 2.5);
plot(1e3*tw.t, tw.sigmaAct, ':', 'Color', cH, 'LineWidth', 1.5);
te = 1e3*q.t(q.ej);  patch([te(1) te(end) te(end) te(1)], [0.6 0.6 400 400], [0.5 0.5 0.5], 'FaceAlpha', 0.12, 'EdgeColor', 'none');
set(gca, 'YScale', 'log', 'FontSize', 11);  xlim([0 100]);  ylim([0.6 400]);
xlabel('time in the beat (ms)');  ylabel('cross-bridge stress (kPa, log scale)');
legend({'steady force at the instant''s calcium and length', 'steady force at the instant''s thin-filament activation', ...
        'LV wall in the beat', 'same calcium, length held at 2.0 \mum', 'ejection'}, 'Location', 'northeast', 'Box', 'off');
title('LV wall: the force never catches up with the calcium');
subplot(1, 3, 2);  hold on;  box on;
plot(res.fv.vML, res.fv.F, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 2);
plot(ours.fvData.vML, ours.fvData.F/ours.fvData.F(1), 'o', 'Color', cD, 'MarkerFaceColor', cD, 'MarkerSize', 6);
k = q.ej;
plot(q.vLs(k), q.normSat(k), '-', 'Color', cH, 'LineWidth', 2);
plot(q.vLs(k), q.norm(k), '-', 'Color', cG, 'LineWidth', 2);
plot(q.vLs(k), q.normN(k), '-', 'Color', cN, 'LineWidth', 2);
xlim([0 15]);  ylim([0 1.7]);  set(gca, 'FontSize', 11);
xlabel('shortening velocity (muscle lengths per second; 1 ML = 2.0 \mum)');  ylabel('force / reference force');
legend({'host sarcomere alone, saturating calcium', 'Baker data, 8 mM ATP', 'LV ejection / saturating force', ...
        'LV ejection / steady force at the instant''s calcium', 'LV ejection / steady force at the instant''s activation'}, 'Location', 'northeast', 'Box', 'off');
title('LV ejection against three reference forces');
subplot(1, 3, 3);  hold on;  box on;
plot(1e3*q.t, q.normN, '-', 'Color', cN, 'LineWidth', 2);
plot(1e3*tw.t, tw.normN, ':', 'Color', cN, 'LineWidth', 2);
patch([te(1) te(end) te(end) te(1)], [0 0 2.4 2.4], [0.5 0.5 0.5], 'FaceAlpha', 0.12, 'EdgeColor', 'none');
xlim([0 100]);  ylim([0 2.4]);  set(gca, 'FontSize', 11);
xlabel('time in the beat (ms)');  ylabel('force / steady force at the instant''s activation');
legend({'LV wall in the beat', 'same calcium, length held at 2.0 \mum', 'ejection'}, 'Location', 'southeast', 'Box', 'off');
title('The activation reference: beat against length held');
exportgraphics(f, fullfile(figD, 'beat_normalised.png'), 'Resolution', 160);

%% Fig 3  force against calcium over the beat, three walls
f = figure('Color', 'w', 'Position', [80 80 820 500]);  hold on;  box on;
plot(G.Ca, G.F(abs(G.Ls - 2.0) < 1e-9, :), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 2);
plot(G.Ca, G.F(abs(G.Ls - 2.2) < 1e-9, :), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 2);
cw = {cH, cG, cO};
for i = 1:3, q = res.S2.(walls{i});  plot(q.Ca, q.sigmaAct, '-', 'Color', cw{i}, 'LineWidth', 2); end
set(gca, 'XScale', 'log', 'YScale', 'log', 'FontSize', 11);  xlim([0.1 10]);  ylim([0.1 300]);
xlabel('calcium (\muM)');  ylabel('cross-bridge stress (kPa)');
legend([{'steady, 2.0 \mum', 'steady, 2.2 \mum'}, wname], 'Location', 'southeast', 'Box', 'off');
title('Over the beat the walls loop around the steady force-calcium curve');
exportgraphics(f, fullfile(figD, 'force_calcium_loop.png'), 'Resolution', 160);
res.S3 = tw;
save(fullfile(ana, 'results', 'forceCalcium_derived.mat'), 'res');
