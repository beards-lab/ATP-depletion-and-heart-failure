function P = hsPars(fitId, hostRoot)
%HSPARS  Parameter vector of the host's stand-alone sarcomere (XB_model/model_xb.m)
% filled with the values of one TriSeg fit of the same host (LV wall).
%
% PROVENANCE: HOST DATA. beards-lab/Multiscale-Hx-P21-Model @ 80f86d3. The values come
% from outputs/outputs_<fitId>.mat (data.fixpars, index map of model/model.m l.75-116);
% the ORDER is the one model_xb.m unpacks (l.63-125). The three collagen entries and
% L_rest_pas are read by model_xb.m but used only in commented-out lines.
% model_xb.m hard-codes gamma = 7 and Lsc0 = 1.51; the fit must agree (checked).
S  = load(fullfile(hostRoot, 'outputs', ['outputs_' fitId '.mat']));
fx = S.data.fixpars(:)';
assert(fx(14) == 1.51 && fx(20) == 7, 'hsPars: fit passive differs from model_xb.m literals');
P.pars = [2.25; 0.01; 70; ...            1-3  collagen (unused)
          fx(26); 0.9; ...               4-5  eta, L_rest_pas (unused)
          fx(21); fx(23); fx(18); ...    6-8  kstiff1, kstiff2, k_passive (LV)
          fx(15); fx(16); fx(17); fx(25); ... 9-12 L_thick L_hbare L_thin deltaR
          fx(66); fx(69); fx(73); ...    13-15 alpha1 alpha2 alpha3
          fx(74); ...                    16 s3
          fx(65); fx(68); ...            17-18 km1 km2
          fx(64); fx(67); fx(72); ...    19-21 k1 k2 k3
          fx(61); fx(62); ...            22-23 ka kd
          fx(79); fx(81); fx(80); ...    24-26 ksr kforce kmsr
          fx(75); ...                    27 k_on
          fx(78); fx(27); ...            28-29 K_coop Kse
          fx(63); fx(71); fx(70); ...    30-32 K_Pi K_T K_D   (mM, as model.m)
          fx(76)];                     % 33 k_off (LV)
P.Kse = fx(27);  P.eta = fx(26);  P.kpas = fx(18);  P.Lsc0 = fx(14);  P.gamma = fx(20);
P.metHost  = struct('MgATP', S.data.MgATP_cytoplasm, 'MgADP', S.data.MgADP_cytoplasm, 'Pi', S.data.Pi_cyto);
P.metBench = struct('MgATP', 8, 'MgADP', 0, 'Pi', 0);     % as params/robust1_seed.m
P.T = 60/S.data.HR;  P.fitId = fitId;
P.x0rest = [2.0; zeros(9, 1); 1; 0];     % [Lsc; P1_0..P3_2; N; U_NR], parameters_xb.m l.129-143
end
