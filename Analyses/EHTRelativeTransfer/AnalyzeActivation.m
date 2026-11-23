%% AnalyzeActivation.m -- is the adult ACTIVATION level what breaks transfer? (from the X2 dose curves)
% One representative dose per lever; the same mechanism read on the EHT fits and on the adult variants that
% differ only in activation (A_t1_a25 0.25, A_t1 0.40, A_t1_a60 0.60, A_t1_Ehat = the EHT fit's 0.84) and
% on the other core (A_s3). Force in % change, times in ms change. Also exports x2_dose.csv.
here = fileparts(mfilename('fullpath'));  res = fullfile(here, 'results');  addpath(here);
load(fullfile(res, 'contexts.mat'), 'C', 'names');
Y = load(fullfile(res, 'x2_dose.mat'));  T2 = Y.T;  writetable(removevars(T2, 'err'), fullfile(res, 'x2_dose.csv'));
L = leverSet();  lv = {L.name};
pick = struct('CaAmp', 0.8, 'CaDecay', 1.2, 'ka', 0.5, 'k1', 0.3, 'SRXstab', 2, 'k2', 0.7, 'MgATP', 2, ...
              'tf_koff', 1.2, 'tf_kon', 0.85, 'kstiff', 0.7);
ctx = {'E_t1', 'E_s3', 'E_s3c', 'E_caFast', 'A_t1_a25', 'A_t1', 'A_t1_a60', 'A_t1_Ehat', 'A_s3'};
mets = {'Fpk', 'C10pk', 'RT50', 'RT90'};
R = table();
for i = 1:numel(L)
    f = pick.(lv{i});
    for j = 1:numel(mets)
        row = table(string(lv{i}), f, string(mets{j}), 'VariableNames', {'lever', 'f', 'metric'});
        for q = 1:numel(ctx)
            k = find(strcmp(names, ctx{q}));  t = T2(T2.ctx == k & T2.lever == i & abs(T2.f - f) < 1e-9, :);
            y0 = C(k).m0.(mets{j});  y = t.(mets{j});
            if j == 1, v = 100*(y/y0 - 1); else, v = y - y0; end
            row.(strrep(ctx{q}, '-', '_')) = v;
        end
        R = [R; row]; %#ok<AGROW>
    end
end
writetable(R, fullfile(res, 'c_activation.csv'));
fprintf('\nC  same mechanism, same dose: effect by context (force %%, times ms)\n');
disp(R);
