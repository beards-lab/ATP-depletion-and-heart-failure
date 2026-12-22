function m = twitchMetricsI(tb, F, Ca)
%TWITCHMETRICSI  Offset-free twitch metrics with interpolated peak and crossings.
%   M = TWITCHMETRICSI(TB, F) for developed force F on grid TB (s from the stimulus):
%     Fpk     peak (parabolic interpolation around the sample maximum)
%     tpk     time of the peak (model-only: stimulus-referenced, NOT usable on the EHT data)
%     C10pk   10 % -> peak (offset-free)          RT50, RT90  peak -> 50 / 90 % relaxation
%     W50     width at 50 %                        all times in ms, NaN if a crossing is missing
%   With CA (same grid): CaTTP and the Ca-peak -> force-peak lag (model-only), ms.
tb = tb(:);  F = F(:);
[~, i] = max(F);
if i > 1 && i < numel(F)
    y = F(i-1:i+1);  d = y(1) - 2*y(2) + y(3);  h = tb(2) - tb(1);
    if d < 0, dx = 0.5*(y(1) - y(3))/d; else, dx = 0; end
    m.Fpk = y(2) - 0.25*(y(1) - y(3))*dx;  m.tpk = tb(i) + dx*h;
else
    m.Fpk = F(i);  m.tpk = tb(i);
end
up = 1:i;  dn = i:numel(F);
t10 = cross(tb(up), F(up), 0.1*m.Fpk);  t50u = cross(tb(up), F(up), 0.5*m.Fpk);
t50d = cross(tb(dn), F(dn), 0.5*m.Fpk);  t90d = cross(tb(dn), F(dn), 0.1*m.Fpk);
m.C10pk = 1e3*(m.tpk - t10);  m.RT50 = 1e3*(t50d - m.tpk);  m.RT90 = 1e3*(t90d - m.tpk);
m.W50 = 1e3*(t50d - t50u);  m.tpk = 1e3*m.tpk;
if nargin > 2
    c = Ca(:);  [~, j] = max(c);
    if j > 1 && j < numel(c)
        y = c(j-1:j+1);  d = y(1) - 2*y(2) + y(3);  dx = 0;  if d < 0, dx = 0.5*(y(1) - y(3))/d; end
        m.CaTTP = 1e3*(tb(j) + dx*(tb(2) - tb(1)));
    else
        m.CaTTP = 1e3*tb(j);
    end
    m.lag = m.tpk - m.CaTTP;
end
end

function t = cross(tt, ff, lvl)
% first crossing of LVL, linear interpolation between the bracketing samples
s = sign(ff - lvl);  k = find(s(2:end) ~= s(1:end-1), 1);
if isempty(k), t = NaN; return; end
t = tt(k) + (lvl - ff(k))*(tt(k+1) - tt(k))/(ff(k+1) - ff(k));
end
