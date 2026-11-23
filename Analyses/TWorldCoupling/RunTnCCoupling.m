%% RunTnCCoupling.m -- the §4 comparison with the linked TnC state (CaTworld.coupling 'xbtnc')
%
% Same protocol as RunTWorldCoupling.m (human_twitch_t1_isoT, SL 2.2 um isometric, 8 mM,
% 0.3 s rest, 3 beats at 1 Hz, T-World 'TW_endo') for the two thin-filament sets, with
%   land            open loop, Land's TnC buffers the Ca (reference)
%   xb              closed loop, the PERMISSIVE fraction buffers (the defect)
%   xbtnc_mu1       closed loop, the Ca-bound TnC fraction C buffers; C linked to the
%                   switch with detailed balance (lambda 10, mu 1)
%   xbtnc_mu0       as above but mu = 0: C is exactly Land's buffer (no back-action),
%                   and the switch is driven by C instead of free Ca
%   xbtnc_mu1_l3    mu 1, lambda 3 (weaker linkage)
% Results: results/tnc_coupling.csv, results/tnc_coupling_<tf>.png, cases cached in
% results/tnc_case_*.mat (gitignored; delete to rerun).

here = fileparts(mfilename('fullpath'));
root = fullfile(here, '..', '..');
res  = fullfile(here, 'results');  if ~exist(res, 'dir'), mkdir(res); end
addpath(genpath(root));

PRE = 0.3;  NB = 3;  T = 1;  tEnd = PRE + NB*T;
TFs = struct('human',   struct(), ...
             'marzban', struct('tf_k_on', 101.185, 'tf_k_off', 723.852, 'tf_K_coop', 9.6846));
cases = struct('name', {'land', 'xb', 'xbtnc_mu1', 'xbtnc_mu0', 'xbtnc_mu1_l3'}, ...
               'coupling', {'land', 'xb', 'xbtnc', 'xbtnc', 'xbtnc'}, ...
               'tnc', {struct(), struct(), struct('lambda', 10, 'mu', 1), ...
                       struct('lambda', 10, 'mu', 0), struct('lambda', 3, 'mu', 1)});

base = loadParams('human_twitch_t1_isoT');
base.CaModel = 'twoState';  base.CaInput = 'tworld';
base.CaPeriod = T;  base.CaFirstBeat = PRE;
base.odeRelTol = 1e-3;
base.Velocity = 0;

tfNames = fieldnames(TFs);
jobs = {};
for a = 1:numel(tfNames), for b = 1:numel(cases), jobs(end+1, :) = {tfNames{a}, b}; end, end %#ok<SAGROW>
nJ = size(jobs, 1);
out = cell(nJ, 1);
parfor j = 1:nJ
    tfn = jobs{j, 1};  c = cases(jobs{j, 2});  key = sprintf('%s_%s', tfn, c.name);
    f = fullfile(res, ['tnc_case_' key '.mat']);
    if exist(f, 'file'), S = load(f);  out{j} = S.r;  continue; end
    P = base;
    P = overlay(P, TFs.(tfn));
    P.CaTworld = struct('coupling', c.coupling);
    P.CaTnC = c.tnc;
    P = getParams(P, [], true, false);  P.Vums = 0;  P.v = 0;
    tic;  [~, o] = evaluateModel(@dPUdT_CombinedTransitions, [0 tEnd], P);  wall = toc;
    nTF = P.ca.nTF;
    Y = o.CaState(:, nTF+1:end);
    r = struct('key', key, 'tf', tfn, 'case', c.name, 'wall', wall, 't', o.t(:), 'F', o.Force(:), ...
        'Ca', o.Ca(:), 'gate', o.CaGate(:), 'A', 1 - o.CaState(:, 1), ...
        'TnC', 1e3*Y(:, 13), 'CaTRPN', Y(:, 71), 'C', NaN(size(o.t(:))));
    if nTF == 3, r.C = o.CaState(:, 2); end
    parsave(f, r);
    out{j} = r;
end

%% metrics on the last beat (and the peak Ca drift beat 2 -> 3)
rows = {};
for j = 1:nJ
    r = out{j};
    tb = PRE + (NB-1)*T;  m = r.t >= tb & r.t <= tb + T;  tt = r.t(m) - tb;
    [CaPk, i] = max(r.Ca(m));  CaTTP = tt(i);  Cadia = min(r.Ca(m));
    m2 = r.t >= tb - T & r.t <= tb;  CaPk2 = max(r.Ca(m2));
    Fd = r.F(m) - r.F(find(m, 1));  [FPk, k] = max(Fd);  FTTP = tt(k);
    q = find(Fd(k:end) <= 0.5*FPk, 1);  RT50 = NaN;  if ~isempty(q), RT50 = tt(k + q - 1) - FTTP; end
    TnC = r.TnC(m);
    rows(end+1, :) = {r.tf, r.case, r.wall, Cadia, CaPk, 1e3*CaTTP, CaPk/CaPk2 - 1, FPk, 1e3*FTTP, 1e3*RT50, ...
        max(r.gate(m)), max(r.A(m)), min(TnC), max(TnC), max(TnC) - min(TnC)}; %#ok<SAGROW>
end
Tb = cell2table(rows, 'VariableNames', {'thinFilament', 'case', 'wall_s', 'Ca_dia_uM', 'Ca_peak_uM', 'Ca_TTP_ms', ...
    'Ca_peak_drift_b2b3', 'Fdev_peak_kPa', 'F_TTP_ms', 'F_RT50_ms', 'gate_max', 'permissive_max', ...
    'TnCCa_dia_uM', 'TnCCa_peak_uM', 'TnCCa_swing_uM'});
disp(Tb);
writetable(Tb, fullfile(res, 'tnc_coupling.csv'));

%% figure per thin filament: last beat Ca, force, TnC-bound Ca, permissive fraction
col = lines(numel(cases));
for a = 1:numel(tfNames)
    fh = figure('Position', [50 50 1200 750], 'Color', 'w');
    tl = tiledlayout(fh, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('T-World + XB, thin filament ''%s'': TnC-state coupling (last of %d beats)', tfNames{a}, NB), 'Interpreter', 'none');
    lab = {'[Ca^{2+}]_i (\muM)', 'developed force (kPa)', 'Ca bound to TnC (\muM, T-World state 13)', 'permissive fraction 1 - N'};
    fld = {'Ca', 'F', 'TnC', 'A'};
    for p = 1:4
        ax = nexttile(p);  hold(ax, 'on');
        for b = 1:numel(cases)
            r = out{strcmp(jobs(:, 1), tfNames{a}) & [jobs{:, 2}]' == b};
            tb = PRE + (NB-1)*T;  m = r.t >= tb & r.t <= tb + T;  y = r.(fld{p})(m);
            if p == 2, y = y - y(1); end
            plot(ax, 1e3*(r.t(m) - tb), y, 'Color', col(b, :), 'LineWidth', 1.1);
        end
        xlabel(ax, 'ms after stimulus');  ylabel(ax, lab{p});  xlim(ax, [0 700]);
        if p == 1, legend(ax, {cases.name}, 'Interpreter', 'none', 'Location', 'northeast'); end
    end
    exportgraphics(fh, fullfile(res, sprintf('tnc_coupling_%s.png', tfNames{a})), 'Resolution', 110);
end

function parsave(f, r)
save(f, 'r');
end

function P = overlay(P, s)
fn = fieldnames(s);
for i = 1:numel(fn), P.(fn{i}) = s.(fn{i}); end
end
