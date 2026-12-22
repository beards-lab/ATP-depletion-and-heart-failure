% POSTSEHT  The Plate 6 control EHT twitch with the measured post stiffness (Curi Bio "12x" posts,
% k_post = 1.92 N/m = 1.92 uN/um): how much do the tissue shorten, and how wrong is the isometric fit?
%
% Model: the isometric fit t1_isoT of Analyses/HumanTwitch (rms 0.77 % against the data), re-run with
% the posts as a series spring (params.c_post). Model force (kPa) maps to EHT force (uN) through
% sigma (uN per model kPa), so the post compliance in model units is
%     c_post = sigma*SL0/(k_post*L)            (um of SL per kPa; one deflecting post)
% and sigma is re-solved against the data after the compliance changes the model's force, so each
% run is iterated until sigma and c_post agree: the model's peak post deflection then equals what the
% measured force implies (F_peak/k_post). The tissue length L between the posts is not documented;
% 4, 6 and 8 mm bracket it.
% Output: results/posts_eht.mat / .csv / .png
here = fileparts(mfilename('fullpath'));  res = fullfile(here, 'results');
ht = fullfile(here, '..', 'HumanTwitch');
k_post = 1.92;                                   % uN/um
Ls = [4000 6000 8000];                           % um
cfg = tierConfigs('t1_isoT');
F1 = load(fullfile(ht, 'results', 't1_isoT_fit.mat'));  x = F1.R.x;
D = load(fullfile(here, '..', 'CalciumTwitch', 'results', 'eht_controls.mat'));  D = D.D;
sel = D.tb >= 0;  tb = D.tb(sel);  Fd = D.meanF(sel);
[base, th] = buildModel(cfg, x);
base.c_post = 0;  base.c_post_t0 = th.pre - 0.5;          % posts engage 0.5 s before the first beat
SL0 = base.SL0;

fiso = simHumanTwitch(base, th, tb);
sig0 = (fiso'*Fd)/(fiso'*fiso);
pool = gcp();  fut = parallel.FevalFuture.empty;
for i = 1:numel(Ls), fut(i) = parfeval(pool, @postCase, 1, base, th, tb, Fd, sig0, k_post, Ls(i), SL0); end
C = cell(1, numel(Ls));
for i = 1:numel(Ls), C{i} = fetchOutputs(fut(i)); end

mD = twitchShape(tb, Fd);  mI = twitchShape(tb, fiso);
row = @(nm, L, s, f, sh, it, sl) {nm, L/1e3, s, 100*sqrt(mean(((s*f - Fd)/max(Fd)).^2)), max(s*f), ...
    max(s*f)/k_post, 100*sh, it.TTP, it.RT50, it.RT90, sl};
T = cell2table([row('data', NaN, 1, Fd, 0, mD, NaN); row('isometric fit t1_isoT', NaN, sig0, fiso, 0, mI, 0)], ...
    'VariableNames', {'case', 'L_mm', 'sigma', 'rms_pct', 'Fpk_uN', 'deflection_um', 'shortening_pct', 'TTP', 'RT50', 'RT90', 'sigma_change_pct'});
for i = 1:numel(Ls)
    c = C{i};  m = twitchShape(tb, c.f);
    T = [T; cell2table(row(sprintf('posts 1.92 N/m, L %g mm', Ls(i)/1e3), Ls(i), c.sig, c.f, c.short, m, 100*(c.sig/sig0 - 1)), ...
        'VariableNames', T.Properties.VariableNames)]; %#ok<AGROW>
end
disp(T)
save(fullfile(res, 'posts_eht.mat'), 'T', 'C', 'tb', 'Fd', 'fiso', 'sig0', 'Ls', 'k_post');
writetable(T, fullfile(res, 'posts_eht.csv'));

fig = figure('Color', 'w', 'Position', [60 60 1250 420], 'Visible', 'off');
tiledlayout(1, 3, 'TileSpacing', 'compact');
col = lines(numel(Ls));
nexttile; hold on;
plot(1e3*tb, Fd, 'k', 'LineWidth', 2.5);  plot(1e3*tb, sig0*fiso, 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5);
for i = 1:numel(Ls), plot(1e3*tb, C{i}.sig*C{i}.f, 'Color', col(i, :), 'LineWidth', 1.3); end
xlabel('time after stimulus (ms)');  ylabel('force (\muN)');  title('Plate 6 control: isometric fit, posts added');
legend(['data', 'isometric fit t1\_isoT', arrayfun(@(L) sprintf('+ posts, L %g mm', L/1e3), Ls, 'UniformOutput', false)], 'FontSize', 7);
xlim([0 950]);
nexttile; hold on;
for i = 1:numel(Ls), plot(1e3*tb, 100*(sig0*fiso - C{i}.sig*C{i}.f)/max(Fd), 'Color', col(i, :), 'LineWidth', 1.3); end
yline(0, 'k:');  xlabel('time after stimulus (ms)');  ylabel('isometric fit - with posts (% of peak)');
title('discrepancy induced by the posts');  xlim([0 950]);
nexttile; hold on;
for i = 1:numel(Ls), plot(1e3*tb, 100*(C{i}.SL - C{i}.SL(1))/SL0, 'Color', col(i, :), 'LineWidth', 1.3); end
xlabel('time after stimulus (ms)');  ylabel('tissue length change (%)');  title('shortening against the posts');  xlim([0 950]);
exportgraphics(fig, fullfile(res, 'posts_eht.png'), 'Resolution', 130);

function c = postCase(base, th, tb, Fd, sig, k_post, L, SL0)
% fixed point: c_post from sigma, sigma re-solved on the data, until they agree (< 0.5 %)
for it = 1:8
    P = base;  P.c_post = sig*SL0/(k_post*L);
    [f, S] = simHumanTwitch(P, th, tb);
    sn = (f'*Fd)/(f'*f);
    done = abs(sn/sig - 1) < 5e-3;  sig = sn;
    if done, break; end
end
c = struct('f', f, 'sig', sig, 'c_post', P.c_post, 'SL', S.SL, 'short', (S.SL(1) - min(S.SL))/SL0, 'iter', it);
end
