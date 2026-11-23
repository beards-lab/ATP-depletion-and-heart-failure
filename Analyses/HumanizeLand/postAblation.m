function r = postAblation(B, nv, cp, tEnd)
% One paced beat (first beat at B.CaFirstBeat) with the posts at compliance cp, after setting the
% name/value pairs nv: returns where the integration got to, the force peak and the SL minimum.
for i = 1:2:numel(nv), B.(nv{i}) = nv{i+1}; end
B.c_post = cp;
Q = getParams(B, [], true, false);  Q.Vums = 0;  Q.v = 0;
o = odeset('AbsTol', 1e-4, 'RelTol', 1e-3, 'MaxStep', 1e-3);
t1 = B.CaFirstBeat;  knots = [0 t1 t1 + 0.005 tEnd];  Y0 = Q.PU0(:);  t = [];  Y = [];
lastwarn('');  tic;
for k = 1:3
    [tk, Yk] = ode15s(@dPUdT_CombinedTransitions, unique([knots(k):5e-4:knots(k+1), knots(k+1)]), Y0, o, Q);
    t = [t; tk];  Y = [Y; Yk];  Y0 = Yk(end, :)'; %#ok<AGROW>
    if tk(end) < knots(k+1) - 1e-9, break; end
end
F = zeros(numel(t), 1);
for i = 1:numel(t), [~, oo] = dPUdT_CombinedTransitions(t(i), Y(i, :)', Q);  F(i) = oo(1); end
iSL = Q.NumberOfStates*Q.ss + 3;
r = struct('tEnd', t(end), 'wall', toc, 'Fpk', max(F(t >= t1)), 'SLmin', min(Y(:, iSL)), 't', t, 'F', F, 'SL', Y(:, iSL));
end
