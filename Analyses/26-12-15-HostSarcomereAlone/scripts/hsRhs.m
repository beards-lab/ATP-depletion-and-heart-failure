function [dx, o] = hsRhs(t, x, P, met, LsFun, CaFun, load)
%HSRHS  One sarcomere of the host: calls the host's own XB_model/model_xb.m.
% x = [Lsc; P1_0 P1_1 P1_2 P2_0 P2_1 P2_2 P3_0 P3_1 P3_2; N; U_NR]  (12 states).
% Length control: Ls = LsFun(t). Force control (load given, kPa): the series element
% carries exactly the load, so Ls = Lsc + load/Kse (model_xb.m: sigma = -Kse*(Lsc - Ls)).
% o = [sigma_act, sigma (series element = what a force transducer reads), sigma_pas, Ls, dLsc].
if nargin >= 7 && ~isempty(load), Ls = x(1) + load/P.Kse; else, Ls = LsFun(t); end
d = struct('MgATP_cyto', met.MgATP, 'MgADP_cyto', met.MgADP, 'Pi_cyto', met.Pi, ...
           'T', P.T, 'Ca_i', CaFun(t), 'Ls', Ls);
X = [x(1); x(1); x(1); x(2:12); x(2:12); x(2:12)];      % the host file carries three walls
[dX, out] = model_xb(t, X, P.pars, d);
dx = dX([1, 4:14]);
o  = [out(1), out(4), out(7), Ls, dx(1)];
end
