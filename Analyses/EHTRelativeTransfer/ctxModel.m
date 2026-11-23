function [base, th, info] = ctxModel(spec)
%CTXMODEL  Twitch model for one CONTEXT (EHT fit or adult stand-in), as [BASE, TH] for simHumanTwitch.
%
%   SPEC fields (all optional except core):
%     core      HumanTwitch tier optimum the model starts from ('t1_isoT', 's3_free', 't1_caFast', ...)
%     caShape   'fit' (the tier's own hiPSC transient, default) | 'adult' (literature adult human LV
%               shape: tau_r 18 ms, t50 210 ms, hdec 2.8; Ca LEVELS kept, so only the shape changes)
%     koff      multiplier on tf_k_off alone (also lowers Ca sensitivity), default 1
%     tfSpeed   multiplier on BOTH tf_k_on and tf_k_off: thin-filament speed at unchanged steady
%               Ca sensitivity (cTnI vs ssTnI kinetics), default 1
%     kSE       multiplier on the series stiffness kSE, default 1
%     SL        sarcomere length (um), default: the fit's (2.0)
%     act       target activation (developed twitch peak / developed force at saturating Ca);
%               NaN (default) keeps the fitted k_on, otherwise k_on is solved for it LAST
%     kon       explicit multiplier on tf_k_on (applied before the act calibration; default 1)
%   INFO: act (achieved), Fsat (developed, kPa), kon multiplier used, Fpk.
%   Activation is measured against a pCa 4.5 steady run of the same context, so it is the
%   twitch's fraction of what the same muscle develops at saturating Ca.
if ~isfield(spec, 'core'), spec.core = 't1_isoT'; end
[base, th] = drugBase(char(spec.core));
th = rmfield(th, 'sigma');
if getf(spec, 'caShape', "fit") == "adult"
    th.CaOpt.tau_r = 0.018;  th.CaOpt.t50 = 0.210;  th.CaOpt.hdec = 2.8;
end
th.tf_k_off = th.tf_k_off*getf(spec, 'koff', 1)*getf(spec, 'tfSpeed', 1);
th.tf_k_on  = th.tf_k_on*getf(spec, 'kon', 1)*getf(spec, 'tfSpeed', 1);
base.kSE    = base.kSE*getf(spec, 'kSE', 1);
if isfield(spec, 'SL') && ~isnan(spec.SL)
    base.SL0 = spec.SL;  base = getParams(base, [], true, false);
end
tb = (0:0.002:0.998)';
Fsat = satForce(base, th);
act = @(t) safeAct(base, t, tb, Fsat);
info.kon = getf(spec, 'kon', 1);  info.capped = false;
a = getf(spec, 'act', NaN);
if ~isnan(a)
    k0 = th.tf_k_on;
    g = @(lk) act(setfield(th, 'tf_k_on', k0*10^lk)) - a; %#ok<SFLD>
    % activation(k_on) is NOT monotone: very high k_on activates diastole and the developed twitch
    % shrinks again. Scan, then solve on the rising branch; if the target is above the maximum,
    % take the maximum and flag it (info.capped).
    grid = -1:0.5:1.5;  gv = arrayfun(g, grid);
    [~, jm] = max(gv);                                   % rising branch = up to the maximum
    jl = find(gv(1:jm) < 0, 1, 'last');
    info.capped = gv(jm) < 0 || isempty(jl);
    if ~info.capped
        ju = jl + 1;  if ~(gv(ju) >= 0), ju = jm; end      % skip a NaN (failed) grid point
        lk = fzero(g, grid([jl ju]), optimset('TolX', 2e-3));
    else
        lk = fminbnd(@(x) -g(x), grid(max(jm-1, 1)), grid(min(jm+1, numel(grid))), optimset('TolX', 5e-3));
        % the peak can lie between grid points: if the refined maximum clears the target, solve on the
        % rising side between the last sub-target grid point at or below it and the maximum
        jl = find(gv < 0 & grid <= lk, 1, 'last');
        if g(lk) > 0 && ~isempty(jl)
            lk = fzero(g, [grid(jl) lk], optimset('TolX', 2e-3));  info.capped = false;
        end
    end
    th.tf_k_on = k0*10^lk;  info.kon = info.kon*10^lk;
end
info.Fsat = Fsat;  info.act = act(th);  info.spec = spec;
end

function Fs = satForce(base, th)
% Developed force at saturating Ca (pCa 4.5, steady): absolute force minus the diastolic force of the twitch.
t = th;  t.CaOpt.Cadia = 10^(6 - 4.5);  t.CaOpt.Camax = t.CaOpt.Cadia;   % constant pCa 4.5 through the same Ca path
[~, S] = simHumanTwitch(base, t, [0; 0.5; 0.99]);
[~, Sd] = simHumanTwitch(base, th, [0; 0.5]);
Fs = S.F(end) - Sd.Fdia;            % S.F and S.Fdia are absolute forces
end

function a = safeAct(base, th, tb, Fsat)
% activation of one twitch; NaN if the integration fails (extreme k_on)
try
    a = max(simHumanTwitch(base, th, tb))/Fsat;
catch
    a = NaN;
end
end

function v = getf(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end
