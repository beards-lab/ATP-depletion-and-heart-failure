function H = hostP21Rescale(H, q)
%HOSTP21RESCALE  Re-scale the host's assumed sarcomere-length scale and wall volumes.
%
% PROVENANCE: [GLUE] (#83). The host fixes its length scale by assumption (Lsref =
% 2.0 um at the reference areas Amref), so only stress against volume is constrained
% by its data. A different passive law therefore needs a different scale.
%
%   H = hostP21Rescale(H, q)
%   q.lam    multiplies every sarcomere length (Lsref -> lam*Lsref). A uniform change of
%            Amref by 1/lam^2 is the same thing, so only one of the two is a parameter.
%   q.lamRV  extra multiplier on the RV wall's length (Amref_RV -> Amref_RV/lamRV^2), default 1
%   q.vw     multiplies the three wall volumes, default 1. This moves the geometry, so
%            the stored starting geometry H.g0 is only a starting guess afterwards
%            (setupTrisegXB re-solves it).
% The reference traces H.ref are left as stored (they are the un-scaled host's).

if ~isfield(q, 'lamRV'), q.lamRV = 1; end
if ~isfield(q, 'vw'),    q.vw = 1; end
H.Lsref = H.Lsref*q.lam;
H.Amref(3) = H.Amref(3)/q.lamRV^2;
H.Vw = H.Vw*q.vw;
G = hostP21Geometry(H.g0, H);
H.Ls0 = G.Ls;
H.rescale = q;
end
