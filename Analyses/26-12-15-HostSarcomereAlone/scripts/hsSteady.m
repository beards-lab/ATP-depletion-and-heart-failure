function [x, R] = hsSteady(P, met, Ls, Ca, tEnd)
%HSSTEADY  Isometric steady state at sarcomere length Ls (um) and constant Ca (uM).
if nargin < 5, tEnd = 5; end
x0 = P.x0rest;  x0(1) = Ls;
R = hsRun(P, met, @(t) Ls, @(t) Ca, [0 tEnd], linspace(0, tEnd, 501), x0);
x = R.x(end, :)';
end
