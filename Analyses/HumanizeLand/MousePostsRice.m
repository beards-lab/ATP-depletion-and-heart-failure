% MOUSEPOSTSRICE  Preliminary size of the post-compliance effect on the mouse-identified model.
% Baseline: params/ExampleHighATP.m (8 mM, the frozen mouse/trabecula fit), Ca layer 'twoState'
% driven by the default analytic Rice 2008 transient at 1 Hz, SL 2.0 um: the paced twitch of
% Analyses/CalciumTwitch/RunPaced1Hz.m. Its twitch is compared isometric versus against the Curi Bio
% "12x" posts (k_post = 1.92 uN/um), using the compliant boundary params.c_post.
%
% The model is in kPa and the posts in uN, so a force scale sigma (uN per kPa = the tissue
% cross-section in 1e-3 mm^2) is needed: c_post = sigma*SL0/(k_post*L)  (um SL per kPa). Both
% scalings are pinned to the Plate 6 control peak (429 uN, i.e. 223 um of post deflection):
%   A  'same tissue'   sigma from the ISOMETRIC twitch (the tissue would make 429 uN on rigid
%                      posts): what the posts do to a given tissue.
%   B  'as measured'   sigma iterated until the twitch WITH posts reads 429 uN, as the plate does.
% Tissue length between the posts L is not documented: 4, 6, 8 mm bracket it.
% Posts engage 0.5 s before the first beat (c_post_t0), after the diastolic settling.
%
% Two model changes, both inert in the isometric twitch:
%  - UseA2Reattaching = 0. Its hard 'vel > 0' switch was written for imposed length; with the
%    posts vel is a state and ode15s stalls where the tissue turns from shortening to
%    re-lengthening (1000 s, then failure). It acts only during lengthening.
%  - SmoothRectifierEps = 0.01 (as in every newer snapshot) for the titin Maxwell rectifier.
% Variant 'noRegAvail' switches off the registration-availability gate, which the posts turn into
% shortening-induced ACTIVATION (see postAblation.m runs in the report).
% Output: results/mouse_posts_rice.mat / .csv / .png
here = fileparts(mfilename('fullpath'));  res = fullfile(here, 'results');
root = fullfile(here, '..', '..');
k_post = 1.92;  F_eht = 429;                       % uN/um; Plate 6 control peak (uN)
Ls = [4000 6000 8000];                             % um
T = 1;  T_PRE = 2;  NB = 4;  SL0 = 2.0;
base = loadParams(fullfile(root, 'params', 'ExampleHighATP.m'));
nv = {'SL0', SL0, 'CaModel', 'twoState', 'CaInput', 'analytic', 'CaTransientKind', 'rice2008', ...
      'CaPeriod', T, 'CaFirstBeat', T_PRE, 'c_post', 0, 'c_post_t0', T_PRE - 0.5, ...
      'UseA2Reattaching', 0, 'SmoothRectifierEps', 0.01};
for i = 1:2:numel(nv), base.(nv{i}) = nv{i+1}; end
variants = {'baseline', {}; 'noRegAvail', {'UseRegistrationAvailability', 0}};

pool = gcp();  nL = numel(Ls);
T_ = table();  R = struct();
for v = 1:size(variants, 1)
    P = base;  for i = 1:2:numel(variants{v, 2}), P.(variants{v, 2}{i}) = variants{v, 2}{i+1}; end
    I = twitchRun(P, 0, T, T_PRE, NB);
    sigA = F_eht/I.m.Fdev;
    fut = parallel.FevalFuture.empty;
    for i = 1:nL
        fut(i) = parfeval(pool, @twitchRun, 1, P, sigA*SL0/(k_post*Ls(i)), T, T_PRE, NB);
        fut(nL + i) = parfeval(pool, @asMeasured, 1, P, T, T_PRE, NB, sigA, k_post, F_eht, Ls(i), SL0);
    end
    C = cell(1, 2*nL);
    for i = 1:numel(fut), C{i} = fetchOutputs(fut(i)); end
    for i = 1:nL, C{i}.sig = sigA; end
    T_ = [T_; caseRow(variants{v, 1}, 'isometric', NaN, sigA, I, I, k_post)]; %#ok<AGROW>
    for i = 1:2*nL
        L = Ls(mod(i-1, nL) + 1);  sc = 'A same tissue';  if i > nL, sc = 'B as measured'; end
        T_ = [T_; caseRow(variants{v, 1}, sc, L, C{i}.sig, C{i}, I, k_post)]; %#ok<AGROW>
    end
    R.(variants{v, 1}) = struct('I', I, 'C', {C}, 'sigA', sigA);
end
disp(T_)
save(fullfile(res, 'mouse_posts_rice.mat'), 'T_', 'R', 'Ls', 'k_post', 'F_eht');
writetable(T_, fullfile(res, 'mouse_posts_rice.csv'));

fig = figure('Color', 'w', 'Position', [60 60 1250 760], 'Visible', 'off');
tiledlayout(2, 3, 'TileSpacing', 'compact');
col = lines(nL);
for v = 1:size(variants, 1)
    S = R.(variants{v, 1});  I = S.I;  C = S.C;  tb = 1e3*I.tb;
    nexttile; hold on;
    plot(tb, S.sigA*I.Fb, 'k', 'LineWidth', 2);
    for i = 1:nL, plot(tb, C{i}.sig*C{i}.Fb, 'Color', col(i, :), 'LineWidth', 1.3); end
    for i = 1:nL, plot(tb, C{nL+i}.sig*C{nL+i}.Fb, '--', 'Color', col(i, :), 'LineWidth', 1.1); end
    xlabel('time after stimulus (ms)');  ylabel('force (\muN)');  xlim([0 700]);
    title(sprintf('%s: isometric vs posts', variants{v, 1}));
    legend(['isometric', arrayfun(@(L) sprintf('A, L %g mm', L/1e3), Ls, 'UniformOutput', false), ...
        arrayfun(@(L) sprintf('B, L %g mm', L/1e3), Ls, 'UniformOutput', false)], 'FontSize', 7);
    nexttile; hold on;
    plot(tb, (I.Fb - I.Fb(1))/I.m.Fdev, 'k', 'LineWidth', 2);
    for i = 1:nL, plot(tb, (C{i}.Fb - C{i}.Fb(1))/C{i}.m.Fdev, 'Color', col(i, :), 'LineWidth', 1.3); end
    xlabel('time after stimulus (ms)');  ylabel('F / F_{dev}');  title('shape (A, each normalised)');  xlim([0 700]);
    nexttile; hold on;
    for i = 1:nL, plot(tb, 100*(C{i}.SLb - C{i}.SLb(1))/SL0, 'Color', col(i, :), 'LineWidth', 1.3); end
    for i = 1:nL, plot(tb, 100*(C{nL+i}.SLb - C{nL+i}.SLb(1))/SL0, '--', 'Color', col(i, :), 'LineWidth', 1.1); end
    xlabel('time after stimulus (ms)');  ylabel('tissue length change (%)');  title('shortening against the posts');  xlim([0 700]);
end
exportgraphics(fig, fullfile(res, 'mouse_posts_rice.png'), 'Resolution', 130);

function row = caseRow(var, sc, L, sig, c, I, k_post)
d = (c.Fb - I.Fb)/I.m.Fdev;                                   % same-kPa difference, % of iso Fdev
s = (c.Fb - c.Fb(1))/c.m.Fdev - (I.Fb - I.Fb(1))/I.m.Fdev;    % shape only (each normalised)
row = table({var}, {sc}, L/1e3, sig, c.m.Fdev, sig*c.m.Fdev, sig*c.m.Fdev/k_post, 100*c.short, ...
    100*(c.m.Fdev/I.m.Fdev - 1), 1e3*c.m.TTP, 1e3*c.m.RT50, 1e3*c.m.RT90, 100*sqrt(mean(d.^2)), 100*sqrt(mean(s.^2)), ...
    'VariableNames', {'variant', 'case', 'L_mm', 'sigma_uN_per_kPa', 'Fdev_kPa', 'Fdev_uN', 'deflection_um', ...
    'shortening_pct', 'dFdev_pct', 'TTP_ms', 'RT50_ms', 'RT90_ms', 'rms_vs_iso_pct', 'rms_shape_pct'});
end

function r = twitchRun(P, cp, T, T_PRE, NB)
P.c_post = cp;
P = getParams(P, [], true, false);  P.Vums = 0;  P.v = 0;
opts = odeset('AbsTol', 1e-4, 'RelTol', 1e-3, 'MaxStep', 1e-3);
knots = unique([0, T_PRE - 0.5, T_PRE + (0:NB)*T, T_PRE + (0:NB-1)*T + 0.005]);
Y0 = P.PU0(:);  t = [];  Y = [];
for k = 1:numel(knots) - 1
    ts = unique([knots(k):5e-4:knots(k+1), knots(k+1)]);
    [tk, Yk] = ode15s(@dPUdT_CombinedTransitions, ts, Y0, opts, P);
    if tk(end) < knots(k+1) - 1e-9, error('MousePostsRice:solver', 'ode15s stopped at t = %.4f (c_post %.4g)', tk(end), cp); end
    if k > 1, tk = tk(2:end);  Yk = Yk(2:end, :); end
    t = [t; tk];  Y = [Y; Yk];  Y0 = Yk(end, :)'; %#ok<AGROW>
end
t0 = T_PRE + (NB-1)*T;  s = t >= t0 - 1e-12 & t <= t0 + T + 1e-12;
F = zeros(nnz(s), 1);  ts = t(s);  Ys = Y(s, :);
for i = 1:numel(ts), [~, o] = dPUdT_CombinedTransitions(ts(i), Ys(i, :)', P);  F(i) = o(1); end
iSL = P.NumberOfStates*P.ss + 3;
r = struct('tb', ts - t0, 'Fb', F, 'SLb', Ys(:, iSL), 'm', metrics(ts - t0, F), 'cp', cp, 'sig', NaN);
r.short = (r.SLb(1) - min(r.SLb))/P.SL0;
end

function c = asMeasured(P, T, T_PRE, NB, sig, k_post, F_eht, L, SL0)
% sigma such that the twitch WITH posts reads F_eht (fixed point, < 0.5 %)
for it = 1:10
    c = twitchRun(P, sig*SL0/(k_post*L), T, T_PRE, NB);
    sn = F_eht/c.m.Fdev;
    if abs(sn/sig - 1) < 5e-3, break; end
    sig = sn;
end
c.sig = sig;  c.iter = it;
end

function m = metrics(ts, Fs)
Fd = Fs(1);  [Fp, ip] = max(Fs);
m = struct('Fd', Fd, 'Fdev', Fp - Fd, 'TTP', ts(ip), 'RT50', relax(ts, Fs, ip, 0.5), 'RT90', relax(ts, Fs, ip, 0.9));
end

function r = relax(ts, Fs, ip, frac)
lvl = Fs(ip) - frac*(Fs(ip) - Fs(1));
j = find(Fs(ip:end) <= lvl, 1) + ip - 1;
if isempty(j) || j == 1, r = NaN; else, r = interp1(Fs([j-1 j]), ts([j-1 j]), lvl) - ts(ip); end
end
