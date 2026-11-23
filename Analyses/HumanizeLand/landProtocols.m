function R = landProtocols(L, tw, PR)
%LANDPROTOCOLS  The reference battery read from the Land model (landModel/landParams).
%
%   R = LANDPROTOCOLS(L, TW, PR)
%     L   landParams(...) constants
%     TW  T-World 1 Hz beat: struct with t (s), Ca (uM), Ta (kPa) of one standalone beat
%         (tworldCaLayer's ca.tw.ref); its Ca drives the twitch, its Ta checks the port
%     PR  protocol struct (protocolSpec)
%   Returns
%     pCa, F_pCa (kPa), Fmax (kPa at pCa PR.pCaMax), Fn_pCa = F/Fmax, pCa50, nH
%     ktr (1/s, 8-92 % log fit after an XB reset at max Ca, same rule as humanProbe), ktr_t50 (ms)
%     tb (s), Ftw (kPa) the twitch on the beat grid, Ftw_n = Ftw/Fmax, TTP, RT50, RT90 (ms),
%     port_err = max |Ta - T-World's own Ta| (kPa) over the beat
%     FV_v (ML/s), FV_f (kPa) after PR.fvDist ML of shortening at max Ca from isometric,
%     FV_fn = FV_f/F0 (length dependence switched off, see landModel)
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, 'MaxStep', 1e-3);
iso = @(t) [1 0];
caMax = 10^(6 - PR.pCaMax);

% steady state at constant Ca, lambda = 1
    function [y, F] = steady(Ca, Lx)
        y0 = [0 0 0 1 0 0]';
        [~, Y] = ode15s(@(t, y) landModel(t, y, @(t) Ca, iso, Lx), [0 20], y0, opts);
        y = Y(end, :)';  [~, F] = landModel(0, y, @(t) Ca, iso, Lx);
    end

% ---- force-pCa ----
R.pCa = PR.pCa;  R.F_pCa = zeros(size(PR.pCa));
for i = 1:numel(PR.pCa), [~, R.F_pCa(i)] = steady(10^(6 - PR.pCa(i)), L); end
[yMax, R.Fmax] = steady(caMax, L);
R.Fn_pCa = R.F_pCa/R.Fmax;
[R.pCa50, R.nH] = hillFit(R.pCa, R.Fn_pCa);

% ---- ktr: attached heads reset to zero at max Ca, thin filament left as it is ----
y0 = yMax;  y0([1 2 5 6]) = 0;
tk = linspace(0, PR.Tktr, 4001)';
[tk, Y] = ode15s(@(t, y) landModel(t, y, @(t) caMax, iso, L), tk, y0, opts);
Fk = arrayfun(@(i) taOf(Y(i, :)', caMax, L), (1:numel(tk))');
[R.ktr, R.ktr_t50] = ktrFit(tk, Fk);
R.ktr_t = tk;  R.ktr_F = Fk;

% ---- twitch with T-World's 1 Hz Ca (periodic), lambda = 1 ----
[tu, iu] = unique(tw.t(:));  Cu = tw.Ca(iu);  T = PR.T;
caF = @(t) interp1(tu, Cu, mod(t, T), 'pchip');
yd = steady(Cu(1), L);                 % start from diastole at the beat's first Ca
tb = PR.tb(:);  tl = (PR.nbLand - 1)*T;
[~, Y] = ode15s(@(t, y) landModel(t, y, caF, iso, L), [0; tl + tb], yd, odeset(opts, 'MaxStep', 2e-4));
Yb = Y(2:end, :)';
Fb = arrayfun(@(i) taOf(Yb(:, i), caF(tb(i)), L), (1:numel(tb))');
R.tb = tb;  R.Ftw = Fb;  R.Ftw_n = Fb/R.Fmax;
R.tw = twitchMetrics(tb, Fb);
Tw = interp1(tu, tw.Ta(iu), tb, 'pchip');
R.port_err = max(abs(Tw - Fb));

% ---- force-velocity at max Ca, length dependence off ----
Lv = L;  Lv.noLength = true;
[y0, F0] = steady(caMax, Lv);
R.FV_v = [0 PR.vels];  R.FV_f = [F0, zeros(1, numel(PR.vels))];
for j = 1:numel(PR.vels)
    v = PR.vels(j);
    lf = @(t) [1 - v*t, -v];                         % lambda = L/L0: v ML/s -> dlambda/dt = -v (1/s)
    [~, Y] = ode15s(@(t, y) landModel(t, y, @(t) caMax, lf, Lv), [0 PR.fvDist/v], y0, opts);
    [~, R.FV_f(j+1)] = landModel(0, Y(end, :)', @(t) caMax, lf, Lv);
end
R.FV_fn = R.FV_f/F0;
end

function F = taOf(y, Ca, L)
[~, F] = landModel(0, y, @(t) Ca, @(t) [1 0], L);
end
