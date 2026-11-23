function M = twitchMetrics(t, F)
%TWITCHMETRICS  TTP, RT50, RT90 (ms after the peak) and developed amplitude of one beat sampled on t (s).
t = t(:);  F = F(:) - F(1);
[Fp, ip] = max(F);  M.amp = Fp;  M.TTP = 1e3*t(ip);
M.RT50 = 1e3*(cross(t(ip:end), F(ip:end), 0.5*Fp) - t(ip));
M.RT90 = 1e3*(cross(t(ip:end), F(ip:end), 0.1*Fp) - t(ip));
end
function tc = cross(t, F, lvl)
j = find(F <= lvl, 1);
if isempty(j), tc = NaN; elseif j == 1, tc = t(1); else, tc = interp1(F([j-1 j]), t([j-1 j]), lvl); end
end
