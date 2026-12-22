function L = landParams(mode)
%LANDPARAMS  Constants of the Land 2017 model exactly as T-World's getContractionLand
%   (ThirdParty/TWorld/model_TWorld.m), no PKA (fTnI_PKA = fMyBPC_PKA = 0 baseline),
%   converted to 1/s. mode 'intact' (T-World default, 37 C human) or 'skinned'.
if nargin < 1, mode = 'intact'; end
L.mode = mode;  L.noLength = false;
L.perm50 = 0.35;  L.TRPN_n = 1.65;  L.koff = 0.07854e3;  L.dr = 0.25;  L.wfrac = 0.5;
L.TOT_A = 25;  L.ku = 0.02626e3;  L.beta_1 = -2.4;  L.beta_0 = 2.3;
L.gamma = 0.0085;  L.gamma_wu = 0.615;  L.phi = 2.23;
L.lambda_min = 0.87;  L.lambda_max = 1.2;
fracTnIpo = 0.0031;  fPKA_TnI = 1.45 - 0.45*(1 - 0)/(1 - fracTnIpo);   % = 1.0 at baseline (T-World passes fTnI_PKA)
switch mode
    case 'skinned'
        L.nperm = 2.2;  L.ca50 = 2.5;  L.Tref = 40.5;  nu = 1;  mu = 1;
    otherwise
        L.nperm = 2.036;  L.ca50 = fPKA_TnI*0.76450;  L.Tref = 80;  nu = 10.15996;  mu = 3.94046;
end
L.k_ws = 0.004e3*mu;  L.k_uw = 0.026e3*nu;
L.cdw = L.phi*L.k_uw*(1 - L.dr)*(1 - L.wfrac)/((1 - L.dr)*L.wfrac);
L.cds = L.phi*L.k_ws*(1 - L.dr)*L.wfrac/L.dr;
L.k_wu = L.k_uw*(1/L.wfrac - 1) - L.k_ws;
L.k_su = L.k_ws*(1/L.dr - 1)*L.wfrac;
L.A = (0.25*L.TOT_A)/((1 - L.dr)*L.wfrac + L.dr)*(L.dr/0.25);
XSSS = L.dr*0.5;  XWSS = (1 - L.dr)*L.wfrac*0.5;
L.kb = L.ku*(L.perm50^L.nperm)*0.5/(0.5 - XSSS - XWSS);
% the gamma/ZETA terms are in 1/ms per unit distortion in T-World; dlambda/dt there is 1/ms.
% Here t is in s: A*dlam (dlam in 1/s) and cds, cdw in 1/s keep ZETA dimensionless;
% the gamma rates (1/ms per unit ZETA) become 1/s:
L.gamma = L.gamma*1e3;  L.gamma_wu = L.gamma_wu*1e3;
end
