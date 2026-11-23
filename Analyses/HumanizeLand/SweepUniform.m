% SWEEPUNIFORM  Uniform factor on all eight cycle rates of robust1_seed (Land thin filament,
% T-World 1 Hz Ca): how k_tr and twitch timing move with cross-bridge speed.
% Output: results/sweep_uniform.mat / .csv
here = fileparts(mfilename('fullpath'));
PR = protocolSpec();  PR.pCa = [];
cyc = {'k2', 'k_2', 'kah', 'kamh', 'ka', 'kd', 'k1', 'k_1'};
fac = [0.03 0.1 0.2 0.35 0.6 1];
P0 = loadParams('robust1_seed');  P0.mods = {};  P0.g = [];
xo = struct('Tiso', 3, 'twPre', 1, 'twNb', 2, 'twMaxStep', 5e-3, 'parallel', false, 'what', {{'ktr', 'twitch'}});
pool = gcp();  fut = parallel.FevalFuture.empty;
for i = 1:numel(fac)
    P = P0;
    for f = cyc, P.(f{1}) = P.(f{1})*fac(i); end
    fut(i) = parfeval(pool, @xbProtocols, 1, P, PR, xo);
end
T = table(fac(:), nan(numel(fac), 1), nan(numel(fac), 1), nan(numel(fac), 1), nan(numel(fac), 1), nan(numel(fac), 1), ...
    'VariableNames', {'factor', 'ktr', 'TTP', 'RT50', 'RT90', 'amp_over_Fmax'});
X = cell(1, numel(fac));
for i = 1:numel(fac)
    X{i} = fetchOutputs(fut(i));
    T{i, 2:end} = [X{i}.ktr, X{i}.tw.TTP, X{i}.tw.RT50, X{i}.tw.RT90, X{i}.tw.amp/X{i}.Fmax];
end
disp(T)
save(fullfile(here, 'results', 'sweep_uniform.mat'), 'T', 'X', 'fac');
writetable(T, fullfile(here, 'results', 'sweep_uniform.csv'));
