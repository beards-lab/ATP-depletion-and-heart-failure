function [pCa50, nH] = hillFit(pCa, Fn)
%HILLFIT  pCa50 and Hill coefficient of a normalised force-pCa curve, Fn = 1/(1 + 10^(nH*(pCa - pCa50))).
f = @(q) 1./(1 + 10.^(q(2)*(pCa(:) - q(1))));
q = fminsearch(@(q) sum((f(q) - Fn(:)).^2), [6 2], optimset('Display', 'off', 'TolX', 1e-8, 'TolFun', 1e-12));
pCa50 = q(1);  nH = q(2);
end
