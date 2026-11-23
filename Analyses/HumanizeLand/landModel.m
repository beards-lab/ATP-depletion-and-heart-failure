function [dy, Ta] = landModel(t, y, caFun, lamFun, L)
%LANDMODEL  Land 2017 contraction model as in T-World (getContractionLand), standalone,
%   with prescribed [Ca2+](t) and stretch ratio lambda(t). Time in s, Ca in uM.
%
%   y = [XS, XW, Ca_TRPN, B, ZETAS, ZETAW]
%   caFun(t)  -> Ca (uM);  lamFun(t) -> [lambda, dlambda/dt (1/s)]
%   L = landParams(mode) (constants; rates in 1/s).
%   T-World hard-codes lambda = 1; with lamFun = @(t) [1 0] this is its contraction block.
%   L.noLength = true removes the length dependence (Lfac = 1, ca50 fixed) so a velocity
%   protocol reads the XB velocity dependence only.

XS = y(1);  XW = y(2);  cT = max(0, y(3));  B = y(4);  ZS = y(5);  ZW = y(6);
Ca = caFun(t);  lr = lamFun(t);  lam = lr(1);  dlam = lr(2);
if L.noLength
    Lfac = 1;  ca50 = L.ca50;
else
    lam0 = min(L.lambda_max, lam);
    Lfac = max(0, 1 + L.beta_0*(lam0 + min(L.lambda_min, lam0) - (1 + L.lambda_min)));
    ca50 = L.ca50 + L.beta_1*min(0.2, lam - 1);
end
XU = (1 - B) - XW - XS;
g_s = L.gamma*max((ZS > 0)*ZS, (ZS < -1)*(-ZS - 1));
g_w = L.gamma_wu*abs(ZW);
dXS = L.k_ws*XW - L.k_su*XS - g_s*XS;
dXW = L.k_uw*XU - L.k_wu*XW - L.k_ws*XW - g_w*XW;
dcT = L.koff*((Ca/ca50)^L.TRPN_n*(1 - cT) - cT);
dB  = L.kb*min(100, cT^(-L.nperm/2))*XU - L.ku*cT^(L.nperm/2)*B;
dZS = L.A*dlam - L.cds*ZS;
dZW = L.A*dlam - L.cdw*ZW;
dy = [dXS; dXW; dcT; dB; dZS; dZW];
Ta = Lfac*(L.Tref/L.dr)*((ZS + 1)*XS + ZW*XW);
end
