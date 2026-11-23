%% RunTransfer.m -- simulations behind Analyses/EHTRelativeTransfer (see approach.md)
%   P1  contexts: 2^5 factorial (Ca shape, activation, thin-filament speed, core, kSE) + named contexts
%       (EHT ensemble, adult corners, activation scan, heterogeneity set) -> results/contexts.mat
%   P2  X1 local gains: every factorial context x (baseline + every lever at x0.85, x1/0.85) -> results/x1_local.mat
%   P3  X2 dose maps: named contexts x every lever over its full grid                        -> results/x2_dose.mat
%   P4  X5 numerics: 3 vs 10 beats and RelTol 1e-3 vs 1e-5 on a few slow/weak cases           -> results/x5_numerics.mat
% Resumable: each phase is skipped if its output exists. Set PHASES to run a subset.
if ~exist('PHASES', 'var'), PHASES = 1:4; end
here = fileparts(mfilename('fullpath'));  res = fullfile(here, 'results');
addpath(here);  addpath(fullfile(here, '..', 'HumanTwitch'));
tb = (0:0.002:0.998)';  L = leverSet();
if isempty(gcp('nocreate')), parpool('local', 5); end

%% P1 -- contexts
fc = fullfile(res, 'contexts.mat');
if any(PHASES == 1) && ~exist(fc, 'file')
    t0 = tic;
    cores = {'t1_isoT', 's3_free'};  actFit = zeros(1, 2);
    parfor c = 1:2, [~, ~, I] = ctxModel(struct('core', cores{c})); actFit(c) = I.act; end
    fprintf('fitted activation: t1_isoT %.3f, s3_free %.3f\n', actFit);
    bits = dec2bin(0:31) - '0';           % [caShape act speed core kSE], 0 = EHT level, 1 = adult level
    specs = cell(32, 1);
    for k = 1:32
        b = bits(k, :);  s = struct('core', cores{1 + b(4)});
        if b(1), s.caShape = "adult"; end
        s.act = b(2)*0.40 + (1 - b(2))*actFit(1 + b(4));
        s.tfSpeed = 1 + b(3);  s.kSE = 1 + b(5);
        specs{k} = s;
    end
    named = {
        'E_t1',       struct('core', 't1_isoT')
        'E_s3',       struct('core', 's3_free')
        'E_s3c',      struct('core', 's3_free_c')
        'E_caFast',   struct('core', 't1_caFast')
        'E_caSlow',   struct('core', 't1_caSlow')          % out of corridor: stress case only
        'H_kon-',     struct('core', 't1_isoT', 'kon', 0.9)
        'H_kon+',     struct('core', 't1_isoT', 'kon', 1.1)
        'H_dec-',     struct('core', 't1_isoT', 'CaDecay', 0.95)
        'H_dec+',     struct('core', 't1_isoT', 'CaDecay', 1.05)
        'A_t1',       struct('core', 't1_isoT', 'caShape', "adult", 'tfSpeed', 2, 'kSE', 2, 'act', 0.40)
        'A_s3',       struct('core', 's3_free', 'caShape', "adult", 'tfSpeed', 2, 'kSE', 2, 'act', 0.40)
        'A_t1_a25',   struct('core', 't1_isoT', 'caShape', "adult", 'tfSpeed', 2, 'kSE', 2, 'act', 0.25)
        'A_t1_a60',   struct('core', 't1_isoT', 'caShape', "adult", 'tfSpeed', 2, 'kSE', 2, 'act', 0.60)
        'A_t1_Ehat',  struct('core', 't1_isoT', 'caShape', "adult", 'tfSpeed', 2, 'kSE', 2, 'act', actFit(1))};  % adult at EHT activation
    allSpecs = [specs; named(:, 2)];  n = numel(allSpecs);
    C = cell(n, 1);
    parfor k = 1:n
        s = allSpecs{k};  dec = 1;
        if isfield(s, 'CaDecay'), dec = s.CaDecay;  s = rmfield(s, 'CaDecay'); end
        try
            [b, th, I] = ctxModel(s);  th.CaOpt.t50 = th.CaOpt.t50*dec;  th.nb = 3;
            r = simMetrics(b, th, tb);
        catch e
            warning('context %d failed: %s', k, e.message);
            [b, th] = ctxModel(struct('core', s.core));  I = struct('kon', NaN, 'capped', true, 'Fsat', NaN, 'act', NaN, 'spec', s);
            r = simMetrics(b, th, tb);  r.err = "context failed: " + string(e.message);
        end
        C{k} = struct('base', b, 'th', th, 'info', I, 'm0', r);
    end
    C = [C{:}];  names = [compose('F%02d', 0:31)'; named(:, 1)];
    save(fc, 'C', 'names', 'bits', 'actFit', 'tb');
    fprintf('P1 %d contexts in %.0f s\n', n, toc(t0));
    for k = 1:n
        m = C(k).m0;
        fprintf('  %-10s act %.3f%s kon x%.3f | Fpk %6.2f C10pk %5.1f RT50 %5.1f RT90 %5.1f lag %5.1f ATP %.2f %s\n', names{k}, ...
            C(k).info.act, repmat('*', 1, C(k).info.capped), C(k).info.kon, m.Fpk, m.C10pk, m.RT50, m.RT90, m.lag, m.ATPbeat, m.err);
    end
end
load(fc, 'C', 'names', 'bits');

%% P2 -- X1 local gains on the factorial
f2 = fullfile(res, 'x1_local.mat');
if any(PHASES == 2) && ~exist(f2, 'file')
    t0 = tic;  J = [];
    for k = 1:32, for i = 1:numel(L), for f = L(i).local, J = [J; k i f]; end, end, end %#ok<AGROW>
    R = cell(size(J, 1), 1);  Cs = C(1:32);
    parfor j = 1:size(J, 1)
        c = Cs(J(j, 1));  [b, th] = L(J(j, 2)).apply(c.base, c.th, J(j, 3));
        R{j} = simMetrics(b, th, tb);
    end
    R = [R{:}]';  T = [array2table(J, 'VariableNames', {'ctx', 'lever', 'f'}), struct2table(R)];
    T.leverName = string({L(T.lever).name})';
    save(f2, 'T');  fprintf('P2 %d runs in %.0f s, %d failed\n', height(T), toc(t0), nnz(T.err ~= ""));
end

%% P3 -- X2 dose maps on the named contexts
f3 = fullfile(res, 'x2_dose.mat');
if any(PHASES == 3) && ~exist(f3, 'file')
    t0 = tic;  J = [];
    for k = 33:numel(C), for i = 1:numel(L), for f = L(i).grid, J = [J; k i f]; end, end, end %#ok<AGROW>
    R = cell(size(J, 1), 1);
    parfor j = 1:size(J, 1)
        c = C(J(j, 1));  [b, th] = L(J(j, 2)).apply(c.base, c.th, J(j, 3));
        R{j} = simMetrics(b, th, tb);
    end
    R = [R{:}]';  T = [array2table(J, 'VariableNames', {'ctx', 'lever', 'f'}), struct2table(R)];
    T.leverName = string({L(T.lever).name})';  T.ctxName = string(names(T.ctx));
    save(f3, 'T');  fprintf('P3 %d runs in %.0f s, %d failed\n', height(T), toc(t0), nnz(T.err ~= ""));
end

%% P4 -- X5 numerics
f4 = fullfile(res, 'x5_numerics.mat');
if any(PHASES == 4) && ~exist(f4, 'file')
    cases = {'E_t1', 'SRXstab', 3; 'E_s3', 'SRXstab', 3; 'E_s3', 'MgATP', 1; 'A_t1', 'k1', 0.3; 'A_t1', 'CaDecay', 0.85; 'E_t1', 'k1', 0.3};
    tight = odeset('AbsTol', 1e-6, 'RelTol', 1e-5, 'MaxStep', 1e-3);
    N = cell(size(cases, 1), 1);
    parfor q = 1:size(cases, 1)
        c = C(strcmp(names, cases{q, 1}));  i = find(strcmp({L.name}, cases{q, 2}));
        [b, th] = L(i).apply(c.base, c.th, cases{q, 3});
        r3 = simMetrics(b, th, tb);  th10 = th;  th10.nb = 10;  r10 = simMetrics(b, th10, tb);
        [F, S] = simHumanTwitch(b, th, tb, tight);  rt = twitchMetricsI(tb, F, S.Ca);
        N{q} = struct('ctx', cases{q, 1}, 'lever', cases{q, 2}, 'f', cases{q, 3}, 'r3', r3, 'r10', r10, 'rTight', rt);
    end
    N = [N{:}];  save(f4, 'N');
    for q = 1:numel(N)
        fprintf('P4 %-6s %-8s %4g: Fpk %.4f/%.4f/%.4f  RT50 %.2f/%.2f/%.2f  C10pk %.2f/%.2f/%.2f  (3 beats / 10 beats / tight)\n', ...
            N(q).ctx, N(q).lever, N(q).f, N(q).r3.Fpk, N(q).r10.Fpk, N(q).rTight.Fpk, N(q).r3.RT50, N(q).r10.RT50, N(q).rTight.RT50, ...
            N(q).r3.C10pk, N(q).r10.C10pk, N(q).rTight.C10pk);
    end
end
