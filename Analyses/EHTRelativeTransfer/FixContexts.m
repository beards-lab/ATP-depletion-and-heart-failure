%% FixContexts.m -- re-calibrate the factorial contexts whose activation missed its target, and redo
% their X1 rows. P1 of the first run: F16-F19 (adult Ca shape with the slow EHT thin filament) landed at
% ~0.90 instead of 0.84/0.80: activation(k_on) is so steep (0.40 -> 0.78 -> 0.90 for k_on x0.79 -> 1 -> 1.26)
% that the coarse scan's maximum sat on the far side of the target (fixed in ctxModel).
here = fileparts(mfilename('fullpath'));  res = fullfile(here, 'results');
addpath(here);  addpath(fullfile(here, '..', 'HumanTwitch'));
fc = fullfile(res, 'contexts.mat');  load(fc);
bad = find(arrayfun(@(c) isfield(c.info.spec, 'act') && abs(c.info.act - c.info.spec.act) > 0.015, C));
fprintf('re-calibrating %s\n', strjoin(names(bad), ' '));
if isempty(bad), return; end
if isempty(gcp('nocreate')), parpool('local', 5); end
R = cell(numel(bad), 1);  Cb = C(bad);
parfor q = 1:numel(bad)
    s = Cb(q).info.spec;  [b, th, I] = ctxModel(s);  th.nb = 3;
    R{q} = struct('base', b, 'th', th, 'info', I, 'm0', simMetrics(b, th, tb));
end
for q = 1:numel(bad)
    C(bad(q)) = R{q};  m = R{q}.m0;
    fprintf('  %-6s act %.3f (target %.3f)%s kon x%.3f | Fpk %6.2f C10pk %5.1f RT50 %5.1f RT90 %5.1f lag %5.1f\n', names{bad(q)}, ...
        R{q}.info.act, R{q}.info.spec.act, repmat('*', 1, R{q}.info.capped), R{q}.info.kon, m.Fpk, m.C10pk, m.RT50, m.RT90, m.lag);
end
save(fc, 'C', 'names', 'bits', 'actFit', 'tb');
% redo the X1 rows of the re-calibrated factorial contexts
f2 = fullfile(res, 'x1_local.mat');
fac = bad(bad <= 32);
if exist(f2, 'file') && ~isempty(fac)
    load(f2, 'T');  L = leverSet();  J = [];
    for k = fac(:)', for i = 1:numel(L), for f = L(i).local, J = [J; k i f]; end, end, end %#ok<AGROW>
    Rj = cell(size(J, 1), 1);
    parfor j = 1:size(J, 1)
        c = C(J(j, 1));  [b, th] = L(J(j, 2)).apply(c.base, c.th, J(j, 3));
        Rj{j} = simMetrics(b, th, tb);
    end
    Rj = [Rj{:}]';  Tn = [array2table(J, 'VariableNames', {'ctx', 'lever', 'f'}), struct2table(Rj)];
    Tn.leverName = string({L(Tn.lever).name})';
    T = [T(~ismember(T.ctx, fac), :); Tn];  save(f2, 'T');
    fprintf('X1 rows redone for %d contexts (%d runs, %d failed)\n', numel(fac), height(Tn), nnz(Tn.err ~= ""));
end
