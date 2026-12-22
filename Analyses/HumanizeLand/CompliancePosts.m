% COMPLIANCEPOSTS  How much does a compliant boundary (EHT posts, e.g. Curi Bio Mantarray) change
% the 1 Hz twitch, and what rate error does an isometric fit of that twitch make?
%
% Model: the humanized core of fit g4_valid (results/g4_valid_fit.mat), Land's thin filament with
% its length-dependent Ca50 (land_beta1), T-World's 1 Hz Ca. The posts are a linear spring in series
% (params.c_post, um of SL per kPa): the tissue shortens by c_post*F. The compliance is given as the
% nominal fractional shortening at the ISOMETRIC twitch peak, eps = c_post*F_pk,iso/SL0, i.e.
%     eps = F_peak / (k_post * L_tissue)          (one deflecting post, the other rigid)
% so a measured post stiffness k_post (uN/um), tissue rest length L (um) and peak twitch force
% F_peak (uN) give eps directly.
% Arms: eps 0..20 % with length-dependent activation (beta1 = -2.4, Land), eps 10 % without it
% (beta1 = 0: shortening acts on the cross-bridges only), and an isometric sweep of a uniform factor u
% on the eight cycle rates of the same core (the rate bias an isometric fit would absorb).
% Output: results/compliance_posts.mat / .csv / .png
here = fileparts(mfilename('fullpath'));  res = fullfile(here, 'results');
S0 = load(fullfile(res, 'g4_valid_fit.mat'));  Fv = S0.F;
P0 = loadParams('robust1_seed');  P0.mods = {};  P0.g = [];
for i = 1:numel(Fv.cfg.groups)
    for f = Fv.cfg.groups{i}, P0.(f{1}) = P0.(f{1})*Fv.factor(i); end
end
P0.SL0 = 2.2;  P0.Velocity = 0;  P0.CaInput = 'tworld';  P0.c_post = 0;  P0.c_post_t0 = 0.5;   % posts engage 0.5 s before the first beat (diastole settled)
PR = protocolSpec();  tb = PR.tb;
th = struct('CaModel', 'land', 'CaInput', 'tworld', 'CaTworld', struct('coupling', 'signal'), ...
    'pre', 1, 'nb', 2, 'T', 1);
opts = odeset('AbsTol', 1e-4, 'RelTol', 1e-3, 'MaxStep', 5e-3);
cyc = {'k2', 'k_2', 'kah', 'kamh', 'ka', 'kd', 'k1', 'k_1'};

% isometric reference first (gives F_pk for the eps -> c_post conversion)
[~, Siso] = simHumanTwitch(P0, th, tb, opts);
Fpk = max(Siso.F) - Siso.F(1);
fprintf('isometric developed peak %.2f kPa\n', Fpk);

eps_ = [0.01 0.02 0.05 0.10 0.15 0.20];
arm = {};  jobs = {};
for e = eps_
    P = P0;  P.c_post = e*P0.SL0/Fpk;
    arm{end+1} = sprintf('eps %g %%', 100*e);  jobs{end+1} = P; %#ok<SAGROW>
end
P = P0;  P.c_post = 0.10*P0.SL0/Fpk;  P.land_beta1 = 0;
arm{end+1} = 'eps 10 %, no length-dep. Ca50';  jobs{end+1} = P;
u = [0.5 0.7 0.85 1.2 1.5 2];
for k = u
    P = P0;
    for f = cyc, P.(f{1}) = P.(f{1})*k; end
    arm{end+1} = sprintf('isometric, rates x%g', k);  jobs{end+1} = P; %#ok<SAGROW>
end
pool = gcp();  fut = parallel.FevalFuture.empty;
for j = 1:numel(jobs), fut(j) = parfeval(pool, @runOne, 1, jobs{j}, th, tb, opts); end
Sx = cell(1, numel(jobs));
for j = 1:numel(jobs), Sx{j} = fetchOutputs(fut(j)); end
arm = ['isometric', arm];  Sx = [{reduceS(Siso)}, Sx];
c_post = [0, cellfun(@(p) p.c_post, jobs)];
save(fullfile(res, 'compliance_posts_raw.mat'), 'Sx', 'arm', 'tb', 'Fpk', 'c_post');

n = numel(Sx);
T = table(arm(:), c_post(:), 'VariableNames', {'arm', 'c_post'});
for j = 1:n
    s = Sx{j};  M = twitchMetrics(tb, s.F);
    T.eps_actual(j) = (s.SL(1) - min(s.SL))/P0.SL0;   % shortening from the diastolic length at the stimulus
    T.amp(j) = M.amp;  T.amp_rel(j) = M.amp/Fpk;
    T.TTP(j) = M.TTP;  T.RT50(j) = M.RT50;  T.RT90(j) = M.RT90;
    T.gate_pk(j) = max(s.gate);
end
disp(T)
% rate bias: the uniform factor u whose ISOMETRIC twitch has the same RT50 (and TTP) as each compliant arm
iu = startsWith(T.arm, 'isometric');
uu = [1; u(:)];  rt = T.RT50(iu);  tp = T.TTP(iu);
[~, o] = sort(uu);  uu = uu(o);  rt = rt(o);  tp = tp(o);
T.u_equiv_RT50 = interp1(rt, uu, T.RT50, 'pchip', NaN);
T.u_equiv_TTP  = nan(n, 1);
[tpu, it] = unique(tp);
if numel(tpu) > 1, T.u_equiv_TTP = interp1(tpu, uu(it), T.TTP, 'linear', NaN); end
disp(T(:, {'arm', 'eps_actual', 'amp_rel', 'TTP', 'RT50', 'RT90', 'u_equiv_RT50', 'u_equiv_TTP'}))
save(fullfile(res, 'compliance_posts.mat'), 'T', 'Sx', 'arm', 'tb', 'Fpk', 'c_post');
writetable(T, fullfile(res, 'compliance_posts.csv'));

fig = figure('Color', 'w', 'Position', [60 60 1250 420], 'Visible', 'off');
tiledlayout(1, 3, 'TileSpacing', 'compact');
ic = find(startsWith(T.arm, 'eps') | strcmp(T.arm, 'isometric'))';
col = parula(numel(ic) + 1);
nexttile; hold on;
for q = 1:numel(ic), s = Sx{ic(q)}; plot(1e3*tb, s.F - s.F(1), 'Color', col(q, :), 'LineWidth', 1.4); end
xlabel('time after stimulus (ms)');  ylabel('developed force (kPa)');  title('twitch on compliant posts');
legend(T.arm(ic), 'FontSize', 7);  xlim([0 700]);
nexttile; hold on;
for q = 1:numel(ic), s = Sx{ic(q)}; F = s.F - s.F(1); plot(1e3*tb, F/max(F), 'Color', col(q, :), 'LineWidth', 1.4); end
xlabel('time after stimulus (ms)');  ylabel('developed / peak');  title('shape');  xlim([0 700]);
nexttile; hold on;
for q = 1:numel(ic), s = Sx{ic(q)}; plot(1e3*tb, 100*(s.SL - s.SL(1))/P0.SL0, 'Color', col(q, :), 'LineWidth', 1.4); end
xlabel('time after stimulus (ms)');  ylabel('tissue length change from diastole (%)');  title('post deflection');  xlim([0 700]);
exportgraphics(fig, fullfile(res, 'compliance_posts.png'), 'Resolution', 130);

function s = runOne(P, th, tb, opts)
[~, S] = simHumanTwitch(P, th, tb, opts);
s = reduceS(S);
end
function s = reduceS(S)
s = struct('F', S.F, 'Fxb', S.Fxb, 'SL', S.SL, 'gate', S.gate, 'Ca', S.Ca);
end
