function [ktr, t50] = ktrFit(t, F)
%KTRFIT  Redevelopment rate from a force rise: log-linear fit of 1 - F/Fss on the 8-92 % band
%   (the humanProbe rule), Fss = F(end); t50 = time to 50 % (ms).
t = t(:);  F = F(:);  Fss = F(end);
w = t > 0.001 & F < 0.92*Fss & F > 0.08*Fss;
if nnz(w) >= 3, pf = polyfit(t(w), log(1 - F(w)/Fss), 1); ktr = -pf(1); else, ktr = NaN; end
i50 = find(F >= 0.5*Fss, 1);  t50 = 1e3*t(max(i50, 1));
end
