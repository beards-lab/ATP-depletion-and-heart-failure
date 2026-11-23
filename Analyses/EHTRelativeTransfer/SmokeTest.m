%% SmokeTest.m -- timing, activation of the EHT fits, one adult calibration, beat convergence
here = fileparts(mfilename('fullpath'));
addpath(here);  addpath(fullfile(here, '..', 'HumanTwitch'));
tb = (0:0.002:0.998)';
for core = ["t1_isoT" "s3_free" "s3_free_c"]
    t0 = tic;  [b, th, I] = ctxModel(struct('core', core));  th.nb = 3;
    [F, S] = simHumanTwitch(b, th, tb);  m = twitchMetricsI(tb, F, S.Ca);
    fprintf('%-10s act %.3f Fsat %.1f | Fpk %.2f tpk %.1f C10pk %.1f RT50 %.1f RT90 %.1f lag %.1f | drift %.2g | %.0f s\n', ...
        core, I.act, I.Fsat, m.Fpk, m.tpk, m.C10pk, m.RT50, m.RT90, m.lag, S.drift, toc(t0));
end
t0 = tic;  [b, th, I] = ctxModel(struct('core', 't1_isoT', 'caShape', "adult", 'tfSpeed', 2, 'act', 0.4));  th.nb = 3;
[F, S] = simHumanTwitch(b, th, tb);  m = twitchMetricsI(tb, F, S.Ca);
fprintf('adult(t1, speed2, act .4): kon x%.3f act %.3f | Fpk %.2f tpk %.1f C10pk %.1f RT50 %.1f RT90 %.1f lag %.1f | %.0f s\n', ...
    I.kon, I.act, m.Fpk, m.tpk, m.C10pk, m.RT50, m.RT90, m.lag, toc(t0));
% beat convergence for a slow lever (SRX stabilisation x5) on s3_free: 3 vs 10 beats
[b, th] = ctxModel(struct('core', 's3_free'));  b.ksr0 = 5*b.ksr0;  b.ksrd = 5*b.ksrd;  b.kmsrd = b.kmsrd/5;
for nb = [3 10]
    th.nb = nb;  t0 = tic;  [F, S] = simHumanTwitch(b, th, tb);  m = twitchMetricsI(tb, F);
    fprintf('SRXstab x5 s3, nb %2d: Fpk %.4f RT50 %.2f drift %.2g | %.0f s\n', nb, m.Fpk, m.RT50, S.drift, toc(t0));
end
