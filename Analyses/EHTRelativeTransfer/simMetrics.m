function r = simMetrics(base, th, tb)
%SIMMETRICS  One twitch -> metrics struct (twitchMetricsI + ATP/head/beat, diastolic force, drift).
%   Never throws: a failed integration returns NaNs with r.err set.
try
    [F, S] = simHumanTwitch(base, th, tb);
    r = twitchMetricsI(tb, F, S.Ca);
    r.ATPbeat = trapz(tb, S.R2T);  r.Fdia = S.Fdia;  r.drift = S.drift;  r.SRXdia = S.SRX(1);
    r.gatePk = max(S.gate);  r.err = "";
catch e
    r = struct('Fpk', NaN, 'tpk', NaN, 'C10pk', NaN, 'RT50', NaN, 'RT90', NaN, 'W50', NaN, 'CaTTP', NaN, ...
        'lag', NaN, 'ATPbeat', NaN, 'Fdia', NaN, 'drift', NaN, 'SRXdia', NaN, 'gatePk', NaN, 'err', string(e.message));
end
end
