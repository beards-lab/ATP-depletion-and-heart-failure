function R = hostP21PassivePV(H, pas, f)
%HOSTP21PASSIVEPV  Passive pressure-volume relation of the TriSeg heart: no active
% stress, both ventricles filled together.
%
% PROVENANCE: [GLUE] on the HOST blocks (#83). The wall stress is the passive law
% alone, sigma = k*max(Ls - Lsc0, 0)^gamma, evaluated at the sarcomere length (the
% series element is 0.01 um at peak force and is neglected). The geometry is solved
% from the host's four algebraic equations (hostP21Balance) at each volume pair.
%
%   R = hostP21PassivePV(H, pas, f)
%   pas  struct k (scalar or 1x3 for LV SEP RV), Lsc0, gamma
%   f    volume factors: V_LV = f*EDV_LV, V_RV = f*EDV_RV, with the end-diastolic
%        volumes of the host's stored beat (the instant of largest V_LV)
%   R.V (n x 2, cm^3), R.P (n x 2, kPa; LV RV), R.Ls (n x 3, um), R.sigma (n x 3, kPa), R.res
%   R.res is the residual norm of the balance. It stays large where a wall is slack (the
%   law gives zero stress below Lsc0): the geometry is then not determined.
%   R.res is the residual norm of the balance; it is large where a wall is slack (the
%   law gives zero stress below Lsc0) and the geometry is then not determined.

[~, ied] = max(H.ref.V(:, 1));
Ved = H.ref.V(ied, 1:2);  g = H.ref.g(ied, :)';
k = pas.k(:)';  if isscalar(k), k = [k k k]; end
f = f(:);  n = numel(f);
[~, i1] = min(abs(f - 1));  order = [i1:n, i1-1:-1:1];     % continuation outward from f = 1
R.V = f*Ved;  R.P = nan(n, 2);  R.Ls = nan(n, 3);  R.sigma = nan(n, 3);  R.res = nan(n, 1);  R.g = nan(n, 4);
gStart = g;
for i = order
    if i == i1 - 1, g = gStart; end
    V = [R.V(i, :)'; H.ref.V(ied, 3:6)'];
    for it = 1:60
        r = resid(g);
        if norm(r) < 1e-12, break; end
        J = zeros(4);
        for j = 1:4, h = 1e-7*max(1, abs(g(j))); gj = g; gj(j) = gj(j) + h; J(:, j) = (resid(gj) - r)/h; end
        if any(~isfinite(J(:))) || rcond(J) < 1e-14, break; end     % a slack wall: no unique geometry
        dg = -J\r;  lam = 1;
        while lam > 1e-6 && norm(resid(g + lam*dg)) > norm(r), lam = lam/2; end
        g = g + lam*dg;
    end
    if i == i1, gStart = g; end
    [r, G, sg, o] = resid(g);
    R.P(i, :) = o([1 4]);  R.Ls(i, :) = G.Ls;  R.sigma(i, :) = sg;  R.res(i) = norm(r);  R.g(i, :) = g';
end

    function [r, G, sg, o] = resid(gg)
        G  = hostP21Geometry(gg, H);
        sg = k.*max(G.Ls - pas.Lsc0, 0).^pas.gamma;
        [r, ~, o] = hostP21Balance(gg, G, V, sg, H);
        r = r./[Ved(1); 1; Ved(2); 1];          % rows 1 and 3 are volumes, 2 and 4 tensions
    end
end
