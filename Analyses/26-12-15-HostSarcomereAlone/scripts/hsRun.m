function R = hsRun(P, met, LsFun, CaFun, tBreaks, tOut, x0, load)
%HSRUN  Integrate the host sarcomere piecewise between the kinks of the length signal.
% tBreaks: times where LsFun or CaFun has a kink (integration restarts there).
% tOut:    extra output times (the solver is asked for these and the breaks).
% load:    [] for length control, or a constant load in kPa for force control.
if nargin < 8, load = []; end
opts = odeset('RelTol', 1e-7, 'AbsTol', 1e-10);
tBreaks = unique(tBreaks(:)');  tOut = unique([tOut(:)', tBreaks]);
t = [];  X = [];  x = x0(:);  failed = false;  tFail = NaN;
ws = warning('off', 'MATLAB:ode15s:IntegrationTolNotMet');  cl = onCleanup(@() warning(ws));
for i = 1:numel(tBreaks) - 1
    a = tBreaks(i);  b = tBreaks(i + 1);
    ts = tOut(tOut >= a & tOut <= b);
    if numel(ts) < 3, ts = linspace(a, b, 3); end
    [tt, xx] = ode15s(@(t, x) hsRhs(t, x, P, met, LsFun, CaFun, load), ts, x, opts);
    bad = tt(end) < b - 1e-12*max(1, abs(b)) || any(~isfinite(xx(end, :)));
    if i > 1, tt = tt(2:end);  xx = xx(2:end, :); end
    t = [t; tt];  X = [X; xx]; %#ok<AGROW>
    if bad, failed = true;  tFail = t(end);  break; end       % the solution left the model's domain (see report)
    x = xx(end, :)';
end
o = zeros(numel(t), 5);
for k = 1:numel(t), [~, o(k, :)] = hsRhs(t(k), X(k, :)', P, met, LsFun, CaFun, load); end
R = struct('t', t, 'x', X, 'Lsc', X(:, 1), 'N', X(:, 11), 'UNR', X(:, 12), ...
           'sigmaAct', o(:, 1), 'sigma', o(:, 2), 'sigmaPas', o(:, 3), 'Ls', o(:, 4), 'dLsc', o(:, 5), ...
           'attached', sum(X(:, [2 5 8]), 2), 'failed', failed, 'tFail', tFail, ...
           'minOcc', min(min(X(:, [2 5 8 12]))));     % < 0: a probability went negative
end
