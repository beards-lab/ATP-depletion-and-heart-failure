%% DebugF16.m -- activation vs k_on for the adult-Ca-shape / slow-filament corner (F16)
here = fileparts(mfilename('fullpath'));  addpath(here);  addpath(fullfile(here, '..', 'HumanTwitch'));
[b, th, I] = ctxModel(struct('core', 't1_isoT', 'caShape', "adult"));
tb = (0:0.002:0.998)';  k0 = th.tf_k_on;
for lk = [-1 -0.5 -0.25 -0.1 0 0.1 0.25 0.5 1]
    t = th;  t.tf_k_on = k0*10^lk;
    try, [F, S] = simHumanTwitch(b, t, tb);  m = twitchMetricsI(tb, F);
        fprintf('kon x%6.3f: act %.3f  Fdia %.2f  gate dia %.3f pk %.3f  RT50 %.0f\n', 10^lk, max(F)/I.Fsat, S.Fdia, S.gate(1), max(S.gate), m.RT50);
    catch e, fprintf('kon x%6.3f: FAILED %s\n', 10^lk, e.message); end
end
