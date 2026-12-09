function pas = nativeStaticPassive(amp)
%NATIVESTATICPASSIVE  The measured relaxed static passive in the model's own passive slot.
%
% PROVENANCE: DATA FIT (#83). sigma = k*max(L - Lsc0, 0)^gamma fitted to the mean
% quasi-static curve of seven skinned mouse trabeculae (relaxed, PNB + Mava, 100 s
% ramps, data/PassiveCaSrc2) by Analyses/26-12-09-NativePassiveHost/scripts/
% fitNativePassive.py. Fitted on SL 1.97-2.23 um (data 1.91-2.31 um); rms 0.063 kPa.
% Lsc0 is NOT identified by the data and is pinned at 1.51 um, so below 1.97 um the
% law is an extrapolation. It is the static part only: no viscosity, no Ca dependence
% (the static passive does not depend on Ca; the viscous part does and is #85).
%
%   pas = nativeStaticPassive()       struct k (kPa), Lsc0 (um), gamma, for setupXbWall
%   pas = nativeStaticPassive(amp)    amplitude multiplier, scalar or 1x3 (LV SEP RV);
%                                     preparations span 0.29-1.59

if nargin < 1, amp = 1; end
pas = struct('k', 21.586*amp, 'Lsc0', 1.51, 'gamma', 5.1319);
end
