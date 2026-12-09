%% RunClosedLoopCheck  The native static passive in the beating harness (#83).
%
% Three arms on the P21 host fit Nx51, NBEATS beats each from the same start
% (Organ/setupTrisegXB defaults otherwise: robust1_seed, 60 bins, k_on x5.3):
%   host     the host's passive law, host as it is                 (the harness of #97)
%   nativeA  native static law, sarcomere lengths x LAM (0.904)    (target A of RunHostRescale)
%   nativeB  native static law, host as it is                      (target B)
% Read at the end-diastolic instant (largest LV volume) of each beat: volume, pressure,
% LV sarcomere length, LV passive and active stress. The harness has no steady beat
% (a 20-22 beat oscillation, Analyses/TriSegHarness), so arms are compared beat by beat.
%   matlab -batch "run('Analyses/26-12-09-NativePassiveHost/scripts/RunClosedLoopCheck.m')"   (~12 min)
% Writes results/closed_loop.mat, results/closed_loop.log, figures/closed_loop.csv, figures/closed_loop.png

here = fileparts(mfilename('fullpath'));  an = fileparts(here);  root = fileparts(fileparts(an));
cd(root);  addpath(genpath(fullfile(root, 'Model')));  addpath(genpath(fullfile(root, 'Auxiliary')));
addpath(fullfile(root, 'params'));  addpath(fullfile(root, 'Organ'));
if ~exist('HOSTROOT', 'var'), HOSTROOT = fullfile(fileparts(root), 'Multiscale-Hx-P21-Model'); end
if ~exist(HOSTROOT, 'dir'), HOSTROOT = 'C:\home\git\Multiscale-Hx-P21-Model'; end
if ~exist('NBEATS', 'var'), NBEATS = 10; end
if ~exist('LAM', 'var'),    LAM = 0.904; end
lg = fullfile(an, 'results', 'closed_loop.log');  if exist(lg, 'file'), delete(lg); end
diary(lg);  diary on;
H = hostP21Load('Nx51', HOSTROOT);
arms = {'host', struct(); 'nativeA', struct('nativeStatic', true, 'lam', LAM); 'nativeB', struct('nativeStatic', true)};
B = table();  Tr = struct();
for a = 1:size(arms, 1)
    t0 = tic;  C = setupTrisegXB(H, arms{a, 2});
    R = runTrisegXB(C, NBEATS, struct('verbose', false));
    c = R.col;  T = H.T;
    for b = 1:NBEATS
        k = find(R.t >= (b - 1)*T - 1e-12 & R.t < b*T - 1e-12);  [~, i] = max(R.V_LV(k));  i = k(i);
        B = [B; table(string(arms{a, 1}), b, 1e3*R.V_LV(i), R.out(i, c.P_LV), R.out(i, c.P_RV), R.out(i, c.Ls(1)), min(R.out(k, c.Ls(1))), ...
            R.out(i, c.Fpas(1)), R.out(i, c.Fact(1)), R.out(i, c.sigma(1)), max(R.out(k, c.P_LV)), 1e3*(max(R.V_LV(k)) - min(R.V_LV(k))), max(R.out(k, c.Fpas(1))), ...
            'VariableNames', {'arm', 'beat', 'EDV_LV_uL', 'EDP_LV', 'EDP_RV', 'LsED_LV', 'LsMin_LV', 'FpasED_LV', 'FactED_LV', 'sigmaED_LV', 'Pmax_LV', 'SV_LV_uL', 'FpasMax_LV'})]; %#ok<AGROW>
    end
    k = R.t >= (NBEATS - 1)*T - 1e-12;
    Tr.(arms{a, 1}) = struct('t', R.t(k) - (NBEATS - 1)*T, 'V', R.V_LV(k), 'P', R.out(k, c.P_LV), 'Ls', R.out(k, c.Ls(1)), 'Fpas', R.out(k, c.Fpas(1)), 'Fact', R.out(k, c.Fact(1)));
    fprintf('%-8s %d beats in %.0f s (setup residual %.1e); steps %d, failed %d\n', arms{a, 1}, NBEATS, toc(t0), C.resG0, R.nSteps, R.nFailed);
end
disp(B);
d = H.data;  [~, ied] = max(H.ref.V(:, 1));
fprintf('host fit Nx51: EDV %.1f uL, EDP %.2f kPa (data %.1f, %.2f); LV at end diastole: Ls %.3f um, passive %.2f, active %.2f kPa\n', ...
    1e3*H.ref.V(ied, 1), H.ref.P(ied, 1), 1e3*d.EDV_LV, d.EDP_LV, H.ref.Ls(ied, 1), H.ref.sigma_pas(ied, 1), H.ref.sigma_XB(ied, 1));
fprintf('\nmean of the last 5 beats:\n   %-8s %8s %8s %8s %8s %9s %9s %8s %8s\n', 'arm', 'EDV uL', 'EDP kPa', 'LsED um', 'LsMin', 'pasED kPa', 'actED kPa', 'Pmax kPa', 'SV uL');
for a = 1:size(arms, 1)
    q = B(B.arm == arms{a, 1} & B.beat > NBEATS - 5, :);
    fprintf('   %-8s %8.1f %8.3f %8.3f %8.3f %9.3f %9.3f %8.2f %8.1f\n', arms{a, 1}, mean(q.EDV_LV_uL), mean(q.EDP_LV), mean(q.LsED_LV), mean(q.LsMin_LV), mean(q.FpasED_LV), mean(q.FactED_LV), mean(q.Pmax_LV), mean(q.SV_LV_uL));
end
save(fullfile(an, 'results', 'closed_loop.mat'), 'B', 'Tr', 'H', 'LAM', 'NBEATS');
writetable(B, fullfile(an, 'figures', 'closed_loop.csv'));

fg = figure('Visible', 'off', 'Position', [100 100 1150 400]);  col = {'k', 'r', [0.2 0.4 0.8]};  nm = arms(:, 1);
subplot(1, 3, 1);  hold on;
for a = 1:3, plot(1e3*Tr.(nm{a}).V, Tr.(nm{a}).P, '-', 'Color', col{a}, 'LineWidth', 1.3); end
xlabel('LV volume (\muL)');  ylabel('LV pressure (kPa)');  title(sprintf('beat %d', NBEATS));  grid on;
legend({'host passive', sprintf('native, lengths x%.3f (A)', LAM), 'native, host as it is (B)'}, 'Location', 'northwest', 'FontSize', 7);
subplot(1, 3, 2);  hold on;
for a = 1:3, plot(1e3*Tr.(nm{a}).t, Tr.(nm{a}).Fpas, '-', 'Color', col{a}, 'LineWidth', 1.3); end
xlabel('time in the beat (ms)');  ylabel('LV passive stress (kPa)');  grid on;  title('passive stress');
subplot(1, 3, 3);  hold on;
for a = 1:3, q = B(B.arm == nm{a}, :);  plot(q.beat, q.EDP_LV, 'o-', 'Color', col{a}, 'LineWidth', 1.2); end
yline(d.EDP_LV, 'k:');  xlabel('beat');  ylabel('LV end-diastolic pressure (kPa)');  grid on;  title('dotted: the animal''s measured value');
exportgraphics(fg, fullfile(an, 'figures', 'closed_loop.png'), 'Resolution', 120);  close(fg);
diary off;
