%% RunOursOnProtocols  This repo's model (robust1_seed) on the same protocols (#130).
% Reference traces for the overlays: ktr, staircase, slack + re-stretch (03/27, 8 mM)
% and the isovelocity force-velocity points. Model and parameters unchanged; the
% runners are the ones the objective uses. Serial (no parpool).
% Results -> results/ours.mat   (~3 min)
here = fileparts(mfilename('fullpath'));  ana = fileparts(here);  root = fileparts(fileparts(ana));
cd(root);  addpath(genpath(fullfile(root, 'Model')));  addpath(genpath(fullfile(root, 'Auxiliary')));  addpath(fullfile(root, 'params'));
params0 = getParams(loadParams('robust1_seed'), [], true, false);
params0.UsePooledTarget = false;  params0.PlotEachSeparately = false;  params0.RunSlackSegments = 'All';
ours = struct();

[~, o] = runKtrExperiment(params0, []);
D = load(fullfile(root, 'data', params0.ktr_velocitytableonfile));  vt = D.velocitytable;
Fref = interp1(o.t, o.Force, vt(2, 1), 'linear', 'extrap');
ours.ktr = struct('t', o.t(:), 'SL', o.SL(:), 'F', o.Force(:), 'Fref', Fref, 'feat', extractKtrAttributes(o.t, o.Force/Fref, vt));
fprintf('ours ktr: k80 %.1f /s, k63 %.1f /s\n', ours.ktr.feat.ktrP_k80, ours.ktr.feat.ktrP_k63);

[~, o] = runStairsExperiment(params0);
D = load(fullfile(root, 'data', params0.stairs_velocitytableonfile));  vt = D.velocitytable;
Fref = interp1(o.t, o.Force, vt(find(vt(:, 2) ~= 0, 1), 1), 'linear', 'extrap');
ours.stairs = struct('t', o.t(:), 'SL', o.SL(:), 'F', o.Force(:), 'Fref', Fref);

[~, o] = runSlackExperiment(params0);
ours.slack = struct('t', o.t(:), 'SL', o.SL(:), 'F', o.Force(:));

LoadData;
params0.FV_velocities = [0 -0.5 -1 -2 -3 -4 -5 -6 -8];
[~, outs] = runFVExperiment(params0, 8, Data_ATP);
ours.fv = struct('vML', -params0.FV_velocities, 'F', arrayfun(@(q) q.Force(end), outs));
ours.fvData = struct('vML', Data_ATP(:, 1)', 'F', Data_ATP(:, 2)');
fprintf('ours FV: F/F0 at %s ML/s = %s\n', mat2str(ours.fv.vML), mat2str(round(ours.fv.F/ours.fv.F(1), 3)));
fprintf('data FV: F/F0 at %s ML/s = %s\n', mat2str(ours.fvData.vML), mat2str(round(ours.fvData.F/ours.fvData.F(1), 3)));
save(fullfile(ana, 'results', 'ours.mat'), 'ours');
