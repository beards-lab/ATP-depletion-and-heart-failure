function params = getParams(params, g, updateInit, updateModifiers)
% GETPARAMS  Build or update the model parameter struct.
%
%   PARAMS = GETPARAMS(PARAMS, G, UPDATEINIT, UPDATEMODIFIERS) is the single
%   source of truth for all model parameters. It performs four steps:
%     1. Fill any missing fields from hard-coded defaults.
%     2. Apply multiplicative modifiers G to the fields listed in PARAMS.MODS.
%     3. Resolve linked fields whose value is a string starting with '=' by
%        evaluating it as a MATLAB expression (see resolveParams).
%        Example: params.kamh = '=0.1*kah'  => kamh = 0.1 * kah
%     4. Reconstruct array fields from fieldname__index notation, compute
%        the strain grid PARAMS.S, and initialize the state vector PARAMS.PU0.
%
%   Inputs:
%     PARAMS         - Existing params struct to update, or [] / omitted to
%                      start from defaults.
%     G              - Modifier vector (optional). When non-empty, G(i)
%                      multiplies the field named PARAMS.MODS{i}. May be
%                      empty [] to apply no modifiers.
%     UPDATEINIT     - If true (default), recompute PU0 and strain grid.
%                      Pass false to skip reinitialisation (e.g. when only
%                      rate constants need refreshing).
%     UPDATEMODIFIERS- If true, re-apply G to the current field values.
%                      Default false (applied once at construction time).
%
%   Outputs:
%     PARAMS  - Complete parameter struct ready to pass to evaluateModel.
%
%   Important: always call GETPARAMS again after changing SL0 — it affects
%   the strain grid and the initial state vector PU0.
%
%   Reference: Beard et al. 2022, Biophysical Journal 121.17
%   https://www.sciencedirect.com/science/article/pii/S0006349522006026
%   Adapted from: https://github.com/beards-lab/Cardiac-Crossbridge-Explicit-Space-Discretization
%
%   See also: evaluateModel, resolveParams, dPUdT_CombinedTransitions
if nargin == 0 || isempty(params)
    params = struct();
end

if nargin < 2
    g = ones(1, 30); % better longer than sorry    
end

if nargin < 3
    updateInit = true;
end

if nargin < 4
    updateModifiers = false;
end

%% Input validation
% g may be empty (no modifiers applied); only validate size when non-empty
if ~isempty(g) && isfield(params, 'mods') && ~isempty(params.mods) && numel(g) ~= numel(params.mods)
    warning('getParams: g has %d elements but params.mods has %d entries — must match when non-empty', ...
        numel(g), numel(params.mods));
end

%% Build default params0
    ML = 2.0; % reference muscle length

    SL0 = 2.0*1.0;
    
    params0 = struct(...
        'N', 30, ... % number of bins. Could be overwritten when UseCalculatedN = 1
        'Slim', 0.2, ... % left and right distance. Overridden by Slim_l/r when UseCalculatedN = 1
        'LXBpivot', SL0, ... % reference starting point for the probability distribution dicretization (um)
        'dS', 50e-3, ... % default distance between strain bins (um)
        'Slim_l', 1.6, ... % minimal XB length (left bound)
        'Slim_r', 2.2, ... % maximal XB length (right bound)
        'SL0', SL0, ... % initial SL length
        'rsl0', 1, ... % default extra stretch given by serial spring element
        'LSE0', 0, ... % initial length of the spring    
        'SLmax', Inf, ...
        'OutputAtSL', Inf, ...    
        'ML', ML, ... % muscle length (um)(for calculating velocity)
        'Pi', 0,  ...
        'MgATP', 8, ...
        'MgADP', 0, ...
        'Ca', 1000,...
        'Velocity', 0,...
        'UseCalculatedN', true, ... % Use dS and Slim_m / Slim_p
        'CaModel', 'none', ...     % Ca-activation (thin-filament) model: 'none' = saturating Ca, no state, no call (the calibrated model, byte-identical); 'clamp' = prescribed attachment availability (rectangular pulse per beat, no state); 'twoState' = Tewari/Campbell/Marzban cooperative N state with bound-head feedback (+1 state); 'myosim' = the same kinetics in the MyoSim form (sites switchable only inside the overlap, gate = free ON sites; +1 state N_on). See calciumActivation.m
        'CaInput', 'const', ...    % Ca source for CaModel 'twoState' / 'myosim': 'const' (pCa), 'analytic' (caTransient kind fired every CaPeriod), 'signal' (measured trace from LoadCaMat), 'tworld' (the T-World myocyte, ThirdParty/TWorld; options in CaTworld, see tworldCaLayer.m)
        'CaTworld', struct(), ...  % options of CaInput 'tworld' (a struct, so never written into snapshots): coupling 'signal' | 'land' | 'xb' | 'xbtnc', prebeats, X0, state, param, absTol — see tworldCaLayer.m
        'CaTnC', struct(), ...     % options of the linked TnC-Ca state of CaModel 'twoState' (a struct, so never written into snapshots): use (false; forced on by CaTworld.coupling 'xbtnc'), lambda, mu, ca50, n, koff, k_sw — see calciumActivation.m and Analyses/TWorldCoupling/tnc_state_proposal.md
        'pCa', 4.51, ...           % constant pCa for CaInput 'const' (4.51 = the Beard 2022 activating solution)
        'CaTransientKind', 'rice2008', ... % caTransient kind for CaInput 'analytic'
        'CaPeriod', 1, ...         % beat period (s) of the analytic transient / clamp pulse; one fixed frequency
        'CaFirstBeat', 0, ...      % onset of beat 1 (s); before it Ca sits at the transient's diastolic (end-of-cycle) value, or the clamp gate at 0
        'CaClampDuration', 0.010, ... % clamp pulse length (s) per beat for CaModel 'clamp'; >= CaPeriod holds activation on
        'LoadCaMat', '', ...       % measured Ca(t) (uM) driving-signal .mat under data\ for CaInput 'signal' (sig struct from preprocessDrivingSignal.m)
        'UseOverlap', false, ...
        'UseOverlapFactor', false, ...
        'UsePassive', false, ... % parallel passive stiffness
        'PlotProbsOnFig', 0, ... % 0 - false, any number: figure to plot on
        'ValuesInTime', true, ... % export values in time. Outputs just last value otherwise.
        'MatchTimeSegments', true, ... % interpolate for exactly given last time point
        'ReduceSpace', false, ... % use only half- to no- of the discretized space
        'UseSerialStiffness', true, ... % serial stiffness used with dashpot viscosity
        'UseViscoelasticSE', false, ... % Kelvin-Voigt dashpot in parallel with kSE spring (one-sided: only active during restretch vel>0)
        'UseDynamicPassive', false, ... % velocity-proportional titin viscoelastic force during restretch
        'UseCatchBond', false, ...      % reduce R1D+R2 detachment during rapid stretch (catch bond / force enhancement)
        'UseCatchBondR1DOnly', false, ... % catch bond on R1D only (not R2) — preserves valley timing; test of p1-burst hypothesis
        'CatchBondStrainMax', inf, ...    % upper strain limit for R2 catch bond — bridges above this detach normally (slip region)
        'UseStretchActivation', false, ... % boost ka during rapid restretch (stretch-activated attachment)
        'UseSlack', true, ... % Enable XB slacking
        'UseKtrProtocol', true, ... % reproduce the protocol for acquiring Ktr
        'PlotEachSeparately', true , ... % show each plot on separate figure
        'PlotFullscreen', false, ... % Each plot is in fullscreen instead on common figure
        'UseSLInput', false, ... % Use SL as a driving instead of velocities, provide input in datatable
        'RescaleOutputDt', 0,... % downsamples unnecessary complex output vector. False or value (e.g. 1e-5)
        'UseP31Shift', false, ... % Shifts the s by dr in p3_1
        'F_act_UseP31', false, ... Use kstiff2*p3_1 instead of p3_0*dr
        'UseAtpOnUNR', false, ... Enables ATP effect via g4 from SR to NR
        'UseTORNegShift', false, ... XB TOR uses s - s3 instead of s + s3
        'UseMutualPairingAttachment', false, ... % Pu to P1 state transient relative to Pu^2
        'UseSpaceDiscretization', false, ...
        'UseSpaceInterpolation', true, ...
        'UseKstiff3', false, ... % uses additional parameter kstiff3 for overstroke stifness (=kstiff2 otherwise)
        'EvalAtp', [1],... % which ATPs should be evaluated from the range [8 4 2] mM - so [1 3] evals 8mM and 2mM and [1] evals 8mM only 
        'SaveBest', true, ... % save g on each iter, if better than previous
        'ghostSave', '', 'ghostLoad', '', ...
        'UseTitinModel', false, ...
        'RunForceVelocity', true, ...
        'RunForceVelocityTime', false, ...
        'RunKtr', true, ...
        'RunStairs', true, ...
        'RunSlack', true, ...
        'RunSlackPassive', true, ...
        'WindowsOverflowStepCount', 1, ... % number of dS extensions of the array in case we hit the boundary with the moving window
        'UseSuperRelaxed', false, ...
        'UseSpaceExtension', false,...
        'MaxRunTime', Inf, ... % maximal model runtime in seconds before is killed. Used to unstuck the optimization
        'NumberOfStates', 2, ... % number of strain-dependent states
        'UseTitinInterpolation', false, ... % interpolating titin pre-simulated force at each model eval
        'MaxSlackNegativeForce', 0, ... 
        'justPlotStateTransitionsFlag', false, ...
        'ShowStatePlots', false, ...
        'ShowResidualPlots', false, ...
        'UseDirectSRXTransition', false, ...
        'UsePassiveForSR', false, ...   
        'UseTitinIdentifiedPassive', false, ...
        'UseNegativeKstiff', false, ...
        'UseWDetachment', false, ...
        'useHalfActiveForSR', false, ...
        'UseA2Reattaching', false, ...
        'UseA2Popping', false, ...
        'UseA2AttachmentShift', false, ... % p2 heads at high strain hop to adjacent actin site (A2 hopping)
        'UseA2MechanicalRecocking', false, ... % p2 heads at high strain ratchet back to p1
        'UseForceOnsetShift', false, ...
        'L_thick', 1.67, ... % Length of thick filament, um
        'L_hbare', 0.10,... % Length of bare region of thick filament, um
        'L_thin', 1.20, ... % Length of thin filament, um
        'UseGlobalOccupancySaturation', false, ... % Global (mean-field) occupancy attenuation of attachment: RD1 *= (1 - P_bound/P_bound_max). Only faithful occupancy form here (strain axis is not a site axis). See Analysis/BindingSiteOccupancy/OccupancySaturation_Report.md
        'P_bound_max', 0.30, ...             % Max total bound fraction P_bound=p1_0+p2_0+p3_0 [-]; rat-cardiac max-Ca isometric ~0.12-0.20, relaxed default (uncertain) up to ~0.3-0.4
        'OccupancyForm', 'linear', ...       % 'linear' => 1-P_bound/P_bound_max ; 'langmuir' => 1/(1+P_bound/P_bound_max)
        'UseTargetZoneSaturation', false, ... % [DEPRECATED as occupancy: per-strain-bin, treats strain as a site axis] phenomenological strain-modifier only
        'max_attached_per_bin', 0.01, ...    % [DEPRECATED, dS-dependent] superseded by rho_attach_max
        'rho_attach_max', 16.0, ...          % Max attached-head density [1/um strain] for dS-invariant per-bin form (Stewart/Baker 2021 K_M ~16-26 heads/um)
        'UseVernierVelocity', false, ...     % Velocity-dependent vernier test (alternative to UseTargetZoneSaturation)
        'alpha_vernier', 0.3, ...            % Max fractional increase in ka at high velocity [-]
        'v_ref_vernier', 1.0, ...            % Half-saturation velocity [um/s]
        'UseVelGaussAttachment', false, ...  % 1-Gaussian dip in ka: congestion at isometric, recovery at shortening
        'v_att_sigma', 2.0, ...             % Gaussian width [um/s]; width of isometric congestion dip
        'v_att_amplitude', 0.4, ...         % Depth of dip at v=0 [0-1]; 0.4 = 40% reduction at isometric
        'v_att_center', 0.0, ...            % Center of Gaussian [um/s]; 0 = dip at isometric, >0 = shifted peak
        'UseLatticeSpacing', false, ... % Lattice spacing correction on attachment rate
        'd10_ref', 37e-3, ...          % Reference (1,0) lattice spacing [um] (37 nm, Irving 2017)
        'SL_ref_lattice', 2.0, ...     % SL at which d10_ref was measured [um]
        'R_thick', 8e-3, ...           % Thick filament radius [um] (8 nm)
        'R_thin', 4e-3, ...            % Thin filament radius [um] (4 nm)
        'd_optimal', 25e-3, ...        % Optimal surface-to-surface distance [um] (= d10_ref - R_thick - R_thin)
        'sigma_lattice', 3e-3, ...     % Gaussian width for lattice factor [um] (3 nm, ~thermal fluctuation amplitude)
        'Lsc0', 1.51, .... % minimal sarcomere length for passive
        'gamma', 1, ... % passive exponent
        'FudgeVmax', false, ...
        'e2L', 2, ...
        'e2R', 2,...
        'estiff', 1, ...
        'drawForceOnset', false, ...
        'UseLimitedSRDTransition', false, ...
        'UseSuperRelaxedADP', false, ...        
        'RunSlackSegments', 'All', ...
        'UseUniformTransitionFunc', false, ...
        'EvalFitSlackOnset', false, ...
        'RunForceLengthEstim', false, ...
        'BreakOnODEUnstable' , true, ...
        'DryRun', false, ... % only constant output from dxdt to save computational time and check the infrastructure
        'SimTitle', 'Baseline sim', ...
        'A1AttachmentWidth', 0,... % probability distribution of attachment around 0
        'velocitytableonfile', 'bakers_slack8mM_all.mat', ...
        'ktr_velocitytableonfile', 'protocol_03_27_2026_velocitytable_ktr.mat', ...
        'stairs_velocitytableonfile', 'protocol_03_27_2026_velocitytable_stairs.mat', ...
        'modelFcn', '@dPUdT_CombinedTransitions', ...
        'UseNegativeForceRip', false, ...
        'UseStrictDetachmentAt', 0, ...
        'StrainExp', 2,...
        'MaxStrainArraySize', 0, ...
        'UseSafeSRReset', false, ...
        'ShowArrayShiftWarnings', true, ...
        'LegacyStrainFlipping', false, ...
        'UsePieceWiseStrainDep', false, ...
        'PieceWiseStrainDepParams', [1 1], ...
        'PieceWiseStrainDepX', [-0.1 0.1],...
        'UseA1AttachmentKernel', false,...
        'OptimizeFVInit', true, ...
        'EvalFeatures', false, ...
        'UsePooledTarget', false, ... % score the slack block against the 3-preparation POOLED target (Model/pooledTarget8mM, regenerated by Analyses/DataPooling/WritePooledTarget) instead of the single curated preparation. false | true/'all' | 'shape' (pooled pattern on the incoming force level) | 'level' (force block only). See pooledTargetFeatures.
        'SkipParametersInBounds', true, ... % when true, only out-of-bounds params are auto-added to fn (default: true)
        'EvalPeaks', false, ...
        'recalculateDataFeats', false, ...
        'MaxSpaceExtensionCount', Inf, ...
        'UseRegistrationAvailability', false, ... % target-zone registration availability (FV "shoulder"); appends +1 scalar ODE state A_reg that gates attachment (ka_eff)
        'A0', 0.7, ...             % isometric registration availability floor, A_reg in [A0,1]; A0=1 => mechanism neutral. Used when UseRegistrationAvailability
        'v_ref_reg', 0.8, ...      % sliding speed (um/s, same units as Vums; ~0.4 ML/s) at which availability is half-recovered. Used when UseRegistrationAvailability
        'tau_reg', 0.02, ...       % registration relaxation time (s, ~1/ktr) so ktr stays single-order. Used when UseRegistrationAvailability
        'RegAvailLengtheningGain', 0, ... % with RegAvailShorteningOnly: lengthening speed counts at this fraction (second-head recruitment under stretch). 0 => shortening-only exactly
        'RegAvailShorteningOnly', false, ... % if true, availability tracks SHORTENING speed only (max(0,-vel)); restretch/lengthening does not boost attachment -> preserves post-restretch undershoot while keeping the FV shoulder
        'UseD0State', false, ...   % nucleotide-free detached state D0. A head torn off under strain (XB_Ripped) never bound ATP, so it cannot re-prime until it does: it lands in D0 and leaves only via ATP binding. Appends +1 scalar ODE state at the tail (after A_reg). false => nothing appended, byte-identical to the legacy state vector
        'UseYieldGate', false, ... % stretched-side-only forced detachment: logistic gate in s, p1 -> PD at k_yield1, p2 -> PT (or D0 when UseD0State) at k_yield2. Analyses/OverstretchedHeads
        's_yield', 0.012, ...      % strain (um) at which the yield gate is half engaged; used when UseYieldGate
        'w_yield', 0.0015, ...     % logistic width of the yield gate (um); used when UseYieldGate
        'k_yield1', 0, ...         % fully engaged extra p1 detachment rate (s^-1); used when UseYieldGate
        'k_yield2', 0, ...         % fully engaged extra p2 rupture rate (s^-1); used when UseYieldGate
        'YieldHop1', 0, ...        % share of the p1 yield flux that rebinds at once (weak binding in rapid equilibrium) instead of detaching to PD; used when UseYieldGate
        'YieldHopShift', 0, ...    % where the rebinding p1 heads land: 0 = zero strain; >0 = slip back by this much (um) to the neighbouring actin site (d_actin 0.0055 = one monomer); used when UseYieldGate and YieldHop1 > 0
        'k_D0T', 500, ...          % [ATP]-saturated ceiling on D0 -> PT (s^-1); used when UseD0State
        'K_D0T', 0.15, ...         % MgATP half-saturation of the D0 -> PT step (mM); used when UseD0State
        'D0FromR2', 0, ...         % fraction of the normal R2 (p2 -> PT) flux routed via D0 instead of straight to PT. 0 = only torn bridges transit D0. Used when UseD0State
        'UseR2Ceiling', false, ... % series ATP-binding ceiling on strong-bridge detachment: 1/R2_eff = 1/R2_strain(s) + 1/R2max. Caps the unbounded strain acceleration of R2 so stretched bridges cannot vanish in <1 ms
        'k2max', 1500, ...         % [ATP]-saturated ceiling on the p2 detachment rate (s^-1); used when UseR2Ceiling
        'K_T2c', 0.15, ...         % MgATP half-saturation of that ceiling (mM); used when UseR2Ceiling
        'SRXFromR2', 0, ...        % fraction of the WHOLE strong-bridge detachment flux (R2 in 2-state, R3 in 3-state) that lands in the SRX pool instead of the DRX pool PT. 1 => detachment is obligatorily via SRX (SRX becomes an in-series step of every cycle). Strain-independent
        'SRXFromR2HighStrain', 0, ...% same, but only for the HIGH-STRAIN (mechanical-rupture) part of that flux: fraction ramps 0->this over s in [sSRXrip, sSRXrip+dSRXrip]. The low-strain chemical path is untouched, so the effect exists only while the fibre is stretched
        'sSRXrip', 0.015, ...      % half-sarcomere strain (um) where the rupture branch starts recoiling into SRX; used when SRXFromR2HighStrain > 0
        'dSRXrip', 0.005, ...      % width (um) of that ramp; used when SRXFromR2HighStrain > 0
        'SRXRecoilToD', false, ... % destination of the routed flux: false => P_SR (SRX with ATP, i.e. the head completed the chemical cycle); true => P_SRD (SRX with ADP, the correct destination for a MECHANICALLY ruptured bridge, which never released its ADP)
        'SRXRecoilToD0', false, ...% send the routed flux to the D0 pool instead (takes precedence over SRXRecoilToD; requires UseD0State). Control experiment: D0 differs from the SRX states ONLY in that its exit k_D0T is force-INDEPENDENT, so this isolates the SRX exit force gate as the cause of the routing's sign
        'UseLoadRealign', false, ...% COMPLIANT REALIGNMENT: bound bridges set the register of neighbouring actin sites through filament compliance, so stripping bound mass WHILE THE FILAMENT STAYS LOADED leaves the register disturbed and re-equilibration takes time. Appends +1 scalar state A_def (a deficit) at the tail, gating ka_eff by (1-A_def). Driven by net LOSS of bound mass weighted by force, so it is exactly zero at any steady state -> inert at the operating point, and it separates the recovery windows by construction (post-restretch strips p2 at 0.84 F_iso; post-slack strips it at F=0)
        'k_cr', 3, ...             % gain: A_def gained per unit of bound mass lost under full load [-]. Used when UseLoadRealign
        'tau_cr', 0.020, ...       % re-equilibration time of the register (s). Used when UseLoadRealign
        'F_cr', 25, ...            % force (kPa) at which the load weighting F/(F+F_cr) is half-maximal; F_cr -> 0 makes the deficit load-independent. Used when UseLoadRealign
        'Adef_max', 0.9, ...       % ceiling on the deficit, so the attachment gate (1-A_def) cannot reach 0. Used when UseLoadRealign
        'SRDOutflowK', 0, ...      % FIXED-DWELL outflow from P_SRD: RSRD2PD *= P_SRD/(P_SRD+SRDOutflowK). For P_SRD >> SRDOutflowK the outflow is a CONSTANT FLUX (zeroth order), so the pool drains linearly and a bigger slug takes proportionally longer to clear -- a dwell time rather than a rate. 0 => the legacy first-order form exactly
        'D0OutflowK', 0, ...       % same fixed-dwell saturation on the D0 -> PT outflow (RD0T). 0 => legacy first-order. Used when UseD0State
        'UseMaxwellDashpot', false, ...
        'mu_neg', '=mu', ...
        'mu2', 0, ...
        'c_post', 0, ...           % um of SL per kPa: linear compliant boundary in series (EHT posts); the tissue length follows SL_cmd - c_post*Force. 0 = imposed length (default, byte-identical)
        'c_post_t0', 0, ...        % s: the compliant boundary engages from this time (set it after the diastolic settling so the post deflection is referenced to the diastolic force)
        'ksrd2sr', 0, ...          % SRD→SR rate (s⁻¹); used when UseSuperRelaxed && UseSuperRelaxedADP
        'slope', 11000, ...        % A2 hopping rate per unit excess strain; used when UseA2AttachmentShift
        's_threshold_R', 0.0046, ... % positive strain threshold for A2 hopping (um)
        's_threshold_L', 5.5, ...  % negative strain threshold for A2 hopping (large = disabled by default)
        'd_actin', 0.0055, ...     % actin site repeat distance (um)
        'kSE_M', 500, ...          % Maxwell dashpot spring stiffness; used when UseMaxwellDashpot
        'eta_M', 1.0, ...          % Maxwell dashpot viscosity; used when UseMaxwellDashpot
        'UseMaxwellTensionOnly', false, ... % titin pulls but cannot push: shortening slackens the filament and releases the stored unfolding stress at once (tau_M_slack), instead of the default rectifier which only ever charges. Used when UseMaxwellDashpot
        'x_M_slack', 0.01, ...     % slack length constant (um): stored stress decays as exp(-shortening/x_M_slack); used when UseMaxwellTensionOnly
        'FudgeA', 0, ...           % quadratic SL coeff for slack velocity; used when FudgeVmax
        'FudgeB', 0, ...           % linear SL coeff for slack velocity
        'FudgeC', 0, ...           % constant SL coeff for slack velocity
        'kstiff2_n', '=kstiff2', ... % P2 stiffness for negative strain; used when UseNegativeKstiff
        'kstiff1_n', '=kstiff1', ... % P1 stiffness for negative strain
        'k2d', 0, ...              % A2 mechanical recocking rate (s⁻¹); used when UseA2MechanicalRecocking
        'drmr', 0, ...             % strain threshold for mechanical recocking (um)
        'pop_s', -Inf, ...         % A2 popping strain threshold (um; -Inf = never triggers); used when UseA2Popping
        'Srd_max', 0, ...          % max SRD→PD transition rate; used when UseLimitedSRDTransition
        'Srd_n', 1, ...
        'UseJPattern', false, ...  % precompute Jacobian sparsity pattern for ode15s (default off)
        'UseFastPPval', true, ... % replace ppval with precomputed table lookup (default)
        'SmoothRectifierEps', 0, ... % um/s; >0 replaces the max(0, dSLc) rectifiers of the tension-only titin Maxwell element with SiLU of this width: their corner sits exactly at isometric steady state and stalls ode15s at tight tolerance. 0 = legacy hard max
        'ClampStrainDepExtrapolation', false, ... % true: hold each piecewise strain-dependent rate at its edge-knot value beyond the knots, instead of extrapolating the end cubic (which can go negative, i.e. create mass)
        'UseCompiledMex', false, ...  % use compiled C MEX for ODE RHS (requires compileMex.m; config-specific)
        'PieceWiseStrainDepR21X_logOffset', 1, ...
        'PieceWiseStrainDepR1DX_logOffset', 1, ...
        'PieceWiseStrainDep2X_logOffset', 1, ...
        'PieceWiseStrainDepX_logOffset', 1, ...
        'LoadPassiveMat', '', ...  % path to preprocessed driving signal .mat; if non-empty, loads sig into params.driveSig
        'xrate', 1, ...
        'PlotFeatureFitting', false, ...
        'FV_dataset', 'Baker2022' ... % or 'IsovelocityForFilip2021'
        );    

% , false, ...
% , false, ...
% , false, ...
 
    params0.mods = {}; % names of the modifiers in the cell array. First is modified by g(1), second g(2) etc    

%% SARCOMERE PARAMETERS
    params0.g = g;
    % transition from NP to P, only when UseCa = true
    % g0 params from cross bridge model identrification
    g0 = [ 1.5*0.3977    2.0478    1.4903    0.3765    0.5219    0.2726    1.25  1.0471    0.2382    0.9342];
    params0.K_coop = 5.7;
    params0.k_on   = g0(1)*100;
    params0.k_off  = g0(2)*1.5*100;
    % The three above are the LEGACY dPUdTCa.m constants, and every snapshot
    % carries them, so they cannot be re-defaulted. CaModel = 'twoState' uses
    % its own tf_* set (Marzban 2020 rat, Rat-Cardiac-Energetic
    % dXdT_cardiovascular_mechanics.m:75-77; k_off "manually tuned" there).
    % Not portable between cores: on this one they give pCa50 5.33, nH 3.33
    % (Analyses/CalciumTwitch/conclusions.md §2.2).
    params0.tf_K_coop = 9.6846;   % cooperativity (-)
    params0.tf_k_on   = 101.185;  % N -> permissive, per unit Ca (1/(uM s))
    params0.tf_k_off  = 723.852;  % permissive -> N (1/s)
    % CaModel = 'land': the Land 2017 human thin filament (TnC Ca binding +
    % cooperative tropomyosin block), constants as in T-World's
    % getContractionLand, 'intact' mode (ThirdParty/TWorld/model_TWorld.m).
    params0.land_ca50     = 0.7645;   % TnC Ca50 (uM); skinned mode 2.5
    params0.land_TRPN_n   = 1.65;     % TnC Hill coefficient (-)
    params0.land_koff     = 78.54;    % TnC Ca off rate (1/s)
    params0.land_ku       = 26.26;    % tropomyosin unblocking rate (1/s)
    params0.land_nperm    = 2.036;    % tropomyosin cooperativity (-); skinned mode 2.2
    params0.land_perm50   = 0.35;     % Ca_TRPN at half-permissive (-)
    params0.land_beta1    = -2.4;     % length dependence of ca50 (uM per unit stretch): ca50 + beta1*min(0.2, SL/land_SLref - 1)
    params0.land_SLref    = 2.2;      % SL (um, the tissue-length state) at Land's lambda = 1
    params0.datatable = [];
    
    
    
    params0.vmax = 10;
    
    % rate constants
    params0.kah = 80; % rate of ATP hydrolysis state change
    params0.kamh = '=0.1*kah'; % rate of reverse ATP hydrolysis (M·ADP·Pi → M·ATP)
    params0.kadh = 20; % % rate of ATP de-hydrolysis state change
    params0.ka  = 373.23;
    params0.kd  = 102.94; 
    params0.k1  = 40.116;%
    params0.k_1 = 17.103;%
    params0.k2  = 419.39;
    params0.k_2 = 2.7901;
    params0.kA2re = 0;   % A2 re-attachment rate: direct PT->p2 flux during restretch (UseA2Reattaching). 0 = off/inert.
    params0.dA2re = 0;   % landing strain (um) for A2-re-attached heads; 0 = attach at zero strain, carried +ve by the ongoing stretch.
    params0.kA2hop = 0;  % A2 strained-head HOP rate [1/(um.s)]: high-strain p2 heads detach and re-land at dA2re during restretch (peak relief). 0 = off.
    params0.sA2hop = 0.005; % strain threshold (um) above which p2 heads hop (only used when kA2hop>0).
    params0.k3  = 44.255;%;
    params0.k3m = 0;
    params0.drp3 = 0.01;

    % transitions between super relaxed state and non relaxed state
    params0.ksr0   = 9.0853; % 
    params0.sigma1 = 33.125;
	params0.sigma2 = 1e6;
    params0.kmsr   = 250; % 
	
	% SRD state
	params0.kmsrd = 0;
    params0.ksrd = 0;
    params0.ksr2srd = 0;
    params0.sigma_srd1 = 33.125;
	params0.sigma_srd2 = 1e6;

    % Initial SRX fractions — probability "parked" in off-state heads.
    % Default 0 preserves prior behaviour. Set non-zero so that turning SRX
    % on/off only gates transitions, not probability mass (no cycling transient).
    params0.SRXT_0 = 0;   % initial P_SR fraction (super-relaxed, ATP-bound)
    params0.SRXD_0 = 0;   % initial P_SRD fraction (super-relaxed, ADP-bound)

    % dissociation constants
    params0.K_Pi = 4.007;
    params0.K_T1 = 0.5; % (mM) ATP binding for detachment
%     K_T2 = 0.05; % (mM) ATP binding to P state


    % moments and force
    params0.dr = 0.01; % Power-stroke Size; Units: um
    params0.kstiff1 = 1393.2; 
    params0.kstiff2 = 13275;
    params0.kstiff3 = params0.kstiff2;

    params0.K_T3 = 4; % (mM)
    params0.K_D = 0.194; % MgADP dissociation constant from Yamashita etal (Circ Res. 1994; 74:1027-33).

    % Low-ATP levers (ported from lowatp-2state). Both scale a rate by a Michaelis
    % factor in [MgATP] that is NORMALISED to 1 at MgATP_ref, so switching them on
    % leaves the MgATP = MgATP_ref (8 mM) baseline bit-for-bit unchanged for any Km.
    params0.MgATP_ref = 8;          % [ATP] (mM) at which both gates equal 1
    params0.UseAtpDetachR2 = false; % R2 (P2 detachment) x gATP_R2 -> force amplitude lever
    params0.K_T2 = 2.5;             % Km(ATP) (mM) of R2's ATP-binding detachment step
    params0.UseAtpKmsrd = false;    % kmsrd (SRX-ADP return) x gATP -> ktr lever (force flat in it)
    params0.K_srx = 9.3;            % Km(ATP) (mM) of the SRX-ADP return
    params0.UseAdpCompR2 = false;   % MgADP competes with ATP in the R2 gate: Km(ATP) x (1 + MgADP/K_D); needs UseAtpDetachR2
    params0.MgADP_ref = 0;          % [MgADP] (mM) at which that gate equals 1 (with MgATP_ref)

    % Strain-dependent ATP gating of R2 detachment (ported from lowatp-2state).
    % Positive strain inhibits ADP release, putting the ATP-binding step in
    % series behind a strain-slowed step, so the APPARENT Km(ATP) for
    % detachment rises with strain:
    %     Km_eff(s) = K_T2 * (1 + kAtpStrain * max(0, s - sAtpStrain0))
    % Still MgATP_ref-normalised => 8 mM bit-identical for ANY setting. This is
    % what lets low ATP suppress the post-stretch recovery (rsK) more than the
    % isometric one (ktr) -- a separation a strain-uniform gate cannot express.
    %
    % REQUIRES UseAtpDetachR2 = true: this shapes THAT gate's Km, it is not a
    % gate of its own. And note it is a SEPARATE path from the pAtp_* power
    % gates -- pAtp_k2 scales the rate constant k2 in evaluateModel, while this
    % scales the assembled flux R2 inside the ODE. Turning both on multiplies
    % them, which is double-gating unless you mean it.
    params0.UseStrainDepAtpGate = false;
    params0.kAtpStrain  = 0;        % 1/strain; 0 => strain-uniform (legacy)
    params0.sAtpStrain0 = 0;        % strain (um) above which the ATP step bites

    % --- Joint (dual-condition) ATP fit -----------------------------------
    % When UseAtpJointFit is true the objective becomes an ABSOLUTE two-condition
    % cost:  Et = w8*E(high ATP, as configured) + w2*E(low ATP, overrides below).
    % Implemented in evaluateBakersExp by a guarded recursive call, so every
    % existing path (featCost decomposition, optimizeFeatures, iter gallery) is
    % reused unchanged. Inert -- and byte-identical -- when false.
    % All fields are scalars/strings/cell-of-strings so snapshots serialise.
    params0.UseAtpJointFit  = false;
    params0.AtpJoint_w8     = 1;    % weight on the high-ATP condition
    params0.AtpJoint_w2     = 1;    % weight on the low-ATP condition
    params0.AtpJoint_MgATP2 = 2;    % [ATP] (mM) of the low-ATP condition
    params0.AtpJoint_Pi2    = 0.8;  % [Pi] (mM) of the low-ATP condition (inert unless a Pi mechanism is on)
    params0.AtpJoint_vt2    = 'protocol_03_27_2026_2mM_slack.mat'; % low-ATP slack protocol+data
    params0.AtpJoint_fn2    = {};   % feature list for the low-ATP leg; {} => inherit params0.fn
    params0.AtpJoint_RunFV2 = false;% no 2 mM force-velocity data -> keep FV out of the low-ATP leg
    params0.AtpJoint_RunPS2 = false;% no 2 mM passive protocol   -> keep PS_* out of the low-ATP leg

    % --- General 8 mM-inert ATP power gates (applied in evaluateModel) ------
    % PORTED from lowatp-2state so the low-ATP hypothesis ladder can be refitted
    % on THIS core. rate_eff = rate * (MgATP/MgATP_ref)^p, which is exactly 1 at
    % MgATP_ref for ANY p -- so the 8 mM fit is bit-identical whatever these
    % become, and the gates only ever move the low-ATP condition. That asymmetry
    % is the whole point: many low-ATP degrees of freedom at zero high-ATP cost.
    % All zero => inert. Verified bit-identical at 8 mM after the port.
    params0.UseAtpPowerGates = false;
    params0.pAtp_k2      = 0;   % strong-bridge detachment (ADP release + ATP binding)
    params0.pAtp_kmsrd   = 0;   % SRX-ADP return
    params0.pAtp_kah     = 0;   % hydrolysis / re-priming (PT -> PD)
    params0.pAtp_kamh    = 0;   % reverse priming (PD -> PT)
    params0.pAtp_ka      = 0;   % attachment
    params0.pAtp_kd      = 0;   % pre-stroke detachment
    params0.pAtp_k1      = 0;   % power stroke (Pi release)
    params0.pAtp_k_1     = 0;   % reverse stroke (Pi rebinding)
    params0.pAtp_ksr0    = 0;   % SRX entry from the ATP-bound state
    params0.pAtp_ksr2srd = 0;   % SRX -> SRX-ADP
    params0.pAtp_ksrd2sr = 0;   % SRX-ADP -> SRX (nucleotide exchange)
    params0.pAtp_tau_reg = 0;   % registration-availability recovery time
    params0.pAtp_A0      = 0;   % registration-availability floor
    params0.pAtp_eta_M   = 0;   % Maxwell dashpot viscosity
    % Tier B -- shape/stiffness levers, weaker physiological claim.
    params0.pAtp_kstiff2     = 0;
    params0.pAtp_kSE         = 0;
    params0.pAtp_kSE_M       = 0;
    params0.pAtp_mu_neg      = 0;
    params0.pAtp_dr          = 0;
    params0.pAtp_dr2         = 0;
    params0.pAtp_P_bound_max = 0;

    % Saturable (Hill) variant of the same gates. KAtp = Inf reproduces the power
    % law EXACTLY (its unsaturated limit), so every snapshot stays byte-identical
    % under either form. With data at only two [ATP] the pair (p, K) is not
    % jointly identifiable -- one must be fixed (Analyses/AtpGateHillForm).
    params0.AtpGateForm = 'power';
    atpGated = {'k2','kmsrd','kah','kamh','ka','kd','k1','k_1', ...
                'ksr0','ksr2srd','ksrd2sr','tau_reg','A0','eta_M', ...
                'kstiff2','kSE','kSE_M','mu_neg','dr','dr2','P_bound_max'};
    for i_atpg = 1:numel(atpGated)
        params0.(['KAtp_' atpGated{i_atpg}]) = Inf;   % Inf => power law (inert)
    end
    
    % strain-associated parameters
    params0.alpha0 = 0;
    params0.alpha0_L = 0;
    params0.alpha0_R = 0;    
    params0.alpha1 = 15.14;
    params0.alpha_1 = 0;
    params0.alpha2 = 10.06;
    params0.alpha2_L = 0;
    params0.alpha2_R = 0;
    params0.alpha3 = 276.67;
    params0.s3     = 0.0099383;
    params0.alphaRip = 0;
    params0.k2rip = 0;

    % offsets
    params0.dr0 = 0;
    params0.dr1 = 0;
    params0.dr_1 = 0;
    params0.dr2 = 0;
    params0.dr3 = 0;

    % % linear ripping stuff
    % params0.TK0 = 0;
    % params0.TK = 0;
    % 
    % 

    params0.Amax = 1;
    
    params0.mu = 1e-3; % viscosity
    params0.kSE = 500;
    params0.ekSE = 1;
    params0.c_SE_visc = 0;    % Kelvin-Voigt SE dashpot coefficient (0 = pure spring)
    params0.c_titin_visc = 0; % titin viscoelastic force coefficient: F += c_titin_visc * max(0,vel)
    params0.k_catch_bond = 0; % catch bond: detachment suppression factor during stretch
    params0.k_SA = 0;         % stretch activation: ka multiplier per unit velocity

    % passive force coeff
    params0.k_pas = 200; % From Kim Salla et al.

    % other
    params0.k2_L = 0;
    params0.k2_R  = 419.39;
    params0.dr2_L = 0;
    params0.dr2_R = 0.01;
            
    %% Step 1: Fill missing fields from defaults

    % UseCa is retired: CaModel = 'none' is the off state. Old snapshots all
    % carry UseCa = 0, which is dropped silently; UseCa = 1 has no meaning any more.
    if isfield(params, 'UseCa')
        if params.UseCa
            error('getParams:UseCa', ['UseCa is retired. Set params.CaModel instead ' ...
                '(''none'' | ''clamp'' | ''twoState'' | ''myosim''); see calciumActivation.m.']);
        end
        params = rmfield(params, 'UseCa');
    end

    params = fillInDefaults(params, params0);

    %% Step 3: Apply multiplicative modifiers G for optimization
    if updateModifiers
        %     mods = {'kstiff1', 'kstiff2'};
        for i = 1:length(params.mods)
            try
                % initialize array mods
                if ~isfield(params, params.mods{i}) && contains(params.mods{i}, '__')
                    arr = split(params.mods{i}, '__');
                    if isfield(params, arr(1)) ...
                        && length(params.(arr{1})) > 1 ... % the array exists
                        && ~isempty(str2num(arr{2})) % the index is numeric
                        % ok, this is valid
                        params.(params.mods{i}) = params.(arr{1})(str2num(arr{2}));
                    end
                end

                params.(params.mods{i}) = params.(params.mods{i})*g(i);
            catch e
                    switch e.identifier
                        case 'MATLAB:nonExistentField'
                            error('Mod "%s" unknown. Initialize it first.', params.mods{i});
                        otherwise
                            error('Failed to update "%s": check g(%d). %s', params.mods{i}, i, e.message);
                    end
            end
        end

        % ensure we delete the modifiers right after
        params.mods = {};
        params.g = [];
        
        %% Step 4: Resolve linked parameters (fields starting with '=')
        params = resolveParams(params);
        
        %% Step 3a: Scale rates (if params.xrate is set, multiplies all turnover rates)
        params = updateRates(params);
    else
        %% Step 4: Resolve linked parameters (fields starting with '=')
        params = resolveParams(params);

    end


    

    %% Step 5: Reconstruct arrays: fields like params.arr__2 = 3 -> params.arr(2) = 3
    paramsfn = fieldnames(params);
    for i = 1:length(paramsfn)
        if ~contains(paramsfn{i}, '__')
            continue;
        end
        arr = split(paramsfn{i}, '__');
        if isfield(params, arr(1)) ...
            && length(params.(arr{1})) > 1 ... % the array exists
            && ~isempty(str2num(arr{2})) % the index is numeric
                % apply value to an array
                params.(arr{1})(str2num(arr{2})) = params.(paramsfn{i});
                % remove the field from the struct - it is already applied
                params = rmfield(params, paramsfn{i});
        end
    end

    %% Step 6: Build piecewise strain-dependent rate interpolants
    pwsdX = params.PieceWiseStrainDepX;
    pwsdP = params.PieceWiseStrainDepParams;

    % params.PieceWiseStrainDepFun = @(x)pchip(pwsdX, pwsdP, x);
    % R12 knots shift by log(offset)/10 like R2/R1D/R21. Until 2026-09-26 this
    % offset was declared but never applied (every snapshot's value was inert);
    % all snapshots were reset to 1 when it was wired in, so no fit moved.
    params.PieceWiseStrainDep = pchip(pwsdX + log(params.PieceWiseStrainDepX_logOffset)/10, pwsdP);

    % R2: own piecewise if provided, otherwise fall back to PieceWiseStrainDep shape
    if isfield(params, 'PieceWiseStrainDep2X') && isfield(params, 'PieceWiseStrainDep2Params') ...
            && ~isempty(params.PieceWiseStrainDep2X) && ~isempty(params.PieceWiseStrainDep2Params)
        params.PieceWiseStrainDep2 = pchip(params.PieceWiseStrainDep2X + log(params.PieceWiseStrainDep2X_logOffset)/10, params.PieceWiseStrainDep2Params);
    else
        params.PieceWiseStrainDep2 = params.PieceWiseStrainDep;
    end

    % R1D: Gaussian decay, own piecewise, or flat 1 (no strain dependence)
    if isfield(params, 'UseStrainDep4R1D') && params.UseStrainDep4R1D
        params.PieceWiseStrainDepR1D = pchip(pwsdX, exp(-(pwsdX.^2) / (2*params.kd_sigma^2)));
    elseif isfield(params, 'PieceWiseStrainDepR1DX') && isfield(params, 'PieceWiseStrainDepR1DParams') ...
            && ~isempty(params.PieceWiseStrainDepR1DX) && ~isempty(params.PieceWiseStrainDepR1DParams)
        params.PieceWiseStrainDepR1D = pchip(params.PieceWiseStrainDepR1DX + log(params.PieceWiseStrainDepR1DX_logOffset)/10, params.PieceWiseStrainDepR1DParams);
    else
        params.PieceWiseStrainDepR1D = pchip(pwsdX, ones(size(pwsdX)));
    end

    % R21: own piecewise if provided, otherwise zero (no reverse P2→P1 transition)
    if isfield(params, 'PieceWiseStrainDepR21X') && isfield(params, 'PieceWiseStrainDepR21Params') ...
            && ~isempty(params.PieceWiseStrainDepR21X) && ~isempty(params.PieceWiseStrainDepR21Params)
        params.PieceWiseStrainDepR21 = pchip(params.PieceWiseStrainDepR21X + log(params.PieceWiseStrainDepR21X_logOffset)/10, params.PieceWiseStrainDepR21Params);
    else
        params.PieceWiseStrainDepR21 = pchip(pwsdX, zeros(size(pwsdX)));
    end

    %% Step 6b (optional): Pre-unpack pchip structs for inline polynomial evaluation
    % Enabled by params.UseFastPPval = true. Requires UsePieceWiseStrainDep = true.
    % Stores raw breaks + coefficients from unmkpp so the ODE RHS can evaluate
    % the piecewise polynomial directly (no ppval/unmkpp call overhead per step).
    if params.UseFastPPval && isfield(params, 'UsePieceWiseStrainDep') && params.UsePieceWiseStrainDep
        % Store breaks as COLUMN vectors — this is critical for shape-safe indexing:
        % b(si) where b is column and si is (ss×1) always returns (ss×1).
        [brk, cof] = unmkpp(params.PieceWiseStrainDep);
        params.cached.pwsd_brk   = brk(:);   params.cached.pwsd_cof   = cof;

        if ~isempty(params.PieceWiseStrainDep2)
            [brk, cof] = unmkpp(params.PieceWiseStrainDep2);
            params.cached.pwsd2_brk  = brk(:);   params.cached.pwsd2_cof  = cof;
        else
            params.cached.pwsd2_brk = [];  params.cached.pwsd2_cof = [];
        end

        if ~isempty(params.PieceWiseStrainDepR1D)
            [brk, cof] = unmkpp(params.PieceWiseStrainDepR1D);
            params.cached.pwsdR1D_brk = brk(:);  params.cached.pwsdR1D_cof = cof;
        else
            params.cached.pwsdR1D_brk = [];  params.cached.pwsdR1D_cof = [];
        end

        if ~isempty(params.PieceWiseStrainDepR21)
            [brk, cof] = unmkpp(params.PieceWiseStrainDepR21);
            params.cached.pwsdR21_brk = brk(:);  params.cached.pwsdR21_cof = cof;
        else
            params.cached.pwsdR21_brk = [];  params.cached.pwsdR21_cof = [];
        end
    end

    %% Step 6c: Pack flat MEX parameter array (UseCompiledMex)
    % Must run AFTER step 6b (pchip unpacking) and AFTER step 7 (strain grid).
    % Deferred — called at end of this function after params.s is set.

    %% Step 7: Compute strain grid (params.s) from Slim_l, Slim_r, dS, SL0
    % Warn if SL0 is outside the physiological sarcomere length range
    if isfield(params, 'SL0') && (params.SL0 < 1.4 || params.SL0 > 3.0)
        warning('getParams: SL0=%.2f um is outside physiological range [1.4, 3.0]', params.SL0);
    end
    if params.UseCalculatedN
        % params.N = ceil((params.Slim_r - params.Slim_l)/params.dS/2);
        % params.LXBpivot = params.SL0;
        % params.LXBpivot = params.Slim_l + (params.Slim_r - params.Slim_l)/2;
        
        % this causes triubles for reinitializations
        % params.LXBpivot = params.SL0; 
        LXBpivot = params.SL0;

        % we have 2 half-sarcomeres, so the step is double
        SL_strain = (params.Slim_l:2*params.dS:params.Slim_r) - LXBpivot;
        if params.MaxStrainArraySize > 0 && params.MaxStrainArraySize < length(SL_strain)
            % SL_strain = -LXBpivot/2:params.dS:params.MaxStrainArraySize/2;
            SL_strain = ((-(params.MaxStrainArraySize-1)/2 : (params.MaxStrainArraySize-1)/2)) * params.dS*2;


            % % half-sarcomere strain limit - ready for contraction
            % if abs(params.Slim_r - LXBpivot) > abs(params.Slim_l - LXBpivot)
            %     % its closer to slim_r - lets cut off the Slim_l
            %     SL_strain = SL_strain (1:params.MaxStrainArraySize);                    
            % else
            %     % pivot closer to slim_l - lets cut off the slim_r
            %     SL_strain = SL_strain(end-params.MaxStrainArraySize+1:end);            
            % end
        end
        
        if params.LegacyStrainFlipping
            % we have two half-sarcomeres, so divide by 2
            params.s = SL_strain/2;
        else
            % the xontraction direction is positive
            params.s = flipud(-SL_strain')/2;
        end
        params.ss = length(params.s);


        % LSE = 0;
        % s = params.s' + (-(params.SL0 - LSE) + params.LXBpivot)/2;
        % s = flipud(-s);
    else
    
        % refresh these
        params.dS = params.Slim/(params.N+1);
    %     if params.ReduceSpace && all(params.Velocity == 0)
    %         params.s = [-params.N 0 params.N]*params.dS; % strain space
    %         params.s_i0 = 1; % index of the origin zero strain    
        if params.ReduceSpace && all(params.Velocity > 0)
            params.s = (0:params.N)*params.dS; % strain space
            params.s_i0 = 1; % index of the origin zero strain    
        elseif params.ReduceSpace && all(params.Velocity <= 0)
            params.s = (-params.N:0)*params.dS; % strain space
            params.s_i0 = length(params.s); % index of the origin zero strain    
        else
            params.s = (-params.N:params.N).*params.dS; % strain space
            params.s_i0 = params.N + 1; % index of the origin zero strain    
        end
        params.ss = length(params.s); % strain step (number of Ns in one set)
    end
    
    
    %% Step 7b: Ca-activation layer (calciumActivation.m)
    % Everything the RHS needs is resolved here into the struct params.ca, so the
    % hot path does no string compares or pchip calls. A struct is deliberately
    % skipped by writeParamsToMFile, so none of this leaks into snapshots.
    params.ca = buildCaLayer(params);

    %% Step 8: Initialize state vector PU0
    expected_PU0 = params.NumberOfStates * params.ss + 7 + params.UseRegistrationAvailability + params.UseD0State + params.UseLoadRealign ...
                 + params.ca.nStates;
    PU0_size_mismatch = isfield(params, 'PU0') && ~isempty(params.PU0) && numel(params.PU0) ~= expected_PU0;
    if ~isfield(params, 'PU0') || isempty(params.PU0) || updateInit || PU0_size_mismatch
        % only during init - otherwise keep it

        p0 = zeros(1, params.ss);
        U_SR  = params.SRXT_0;
        U_SRD = params.SRXD_0;
        NP = 0;
        PuATP = 0;
        SL0 = params.SL0*params.rsl0;
        params.LXBpivot = SL0;
        x_dash = 0; % X_visc: initial viscous stress deviation is zero
        LSE = params.LSE0;
        % State variable vector concatenates p1, p2, p2, and U_NR
        % Registration-availability: append a single scalar state A_reg at the tail
        % (index Ns*ss+8), initialized to the isometric floor A0. [] when the feature
        % is off => nothing appended => byte-identical to the legacy state vector.
        if params.UseRegistrationAvailability
            A_reg0 = params.A0;
        else
            A_reg0 = [];
        end
        % Nucleotide-free detached pool: empty at rest (nothing has been torn
        % off yet). Appended AFTER A_reg, so its index is Ns*ss+8+UseRegistrationAvailability.
        if params.UseD0State
            D0_0 = 0;
        else
            D0_0 = [];
        end
        % Compliant-realignment deficit: zero at rest (the register is
        % equilibrated). Appended LAST, index Ns*ss+8+UseRegistrationAvailability+UseD0State.
        if params.UseLoadRealign
            A_def0 = 0;
        else
            A_def0 = [];
        end
        % Ca-activation states: appended LAST, at params.ca.idx. [] for 'none'
        % and 'clamp' => nothing appended => byte-identical state vector.
        Ca0 = params.ca.x0;
        if params.NumberOfStates == 2
            params.PU0 = [p0, p0, U_SR,NP,SL0,LSE, PuATP, U_SRD, x_dash, A_reg0, D0_0, A_def0, Ca0];
        elseif params.NumberOfStates == 3
            params.PU0 = [p0, p0, p0,U_SR,NP,SL0,LSE, PuATP, U_SRD, x_dash, A_reg0, D0_0, A_def0, Ca0];
		end
		
		if params.UseSuperRelaxedADP
			params.PU0 = [params.PU0];
        end
    end
    
%% Step 6b-guard: parameters a live switch divides by
    % dPUdT_CombinedTransitions.m:322 divides the slack-release term by
    % x_M_slack, so a snapshot that zeroes it while leaving the switch on
    % silently yields Inf forces rather than an error. That combination is
    % reachable: BuildLeanSeed sets x_M_slack = 0 when it DELETES the
    % mechanism, so re-enabling the flag alone (an obvious thing to try) hits
    % it. Fail here, where the message can name the fix.
    if params.UseMaxwellDashpot && params.UseMaxwellTensionOnly && ...
            (~isfinite(params.x_M_slack) || params.x_M_slack <= 0)
        error('getParams:xMSlack', ...
              ['UseMaxwellTensionOnly is on but x_M_slack = %g. The slack-release ' ...
               'term divides by it (dPUdT_CombinedTransitions.m:322), so this gives ' ...
               'Inf. Set a positive slack length (default 0.01 um) or turn the ' ...
               'switch off.'], params.x_M_slack);
    end

%% Step 6c (deferred): Pack flat MEX parameter array
    % Requires: UseFastPPval=true (pchip cache), strain grid (params.s), and
    % all numerical params to be resolved. Called here so params.s is available.
    if params.UseCompiledMex && params.ca.model
        error('getParams:CaMex', ['CaModel = ''%s'' is not implemented in the C MEX ' ...
            '(dPUdT_core_mex.c). Use the MATLAB RHS (UseCompiledMex = false).'], params.CaModel);
    end
    if params.UseCompiledMex && params.UseFastPPval && isfield(params,'s')
        params.mex_vals = packMexVals(params);
    end

%% Step 6d: Load preprocessed driving signal for passive force lookup
    % If params.LoadPassiveMat is a non-empty path, load the sig struct and
    % store it as params.driveSig. The file is produced by preprocessDrivingSignal.m.
    % Used by dPUdT_CombinedTransitions when params.LoadPassiveMat is set.
    if isfield(params, 'LoadPassiveMat') && ~isempty(params.LoadPassiveMat)
        tmp = load(['data\' params.LoadPassiveMat], 'sig');
        params.driveSig = tmp.sig;
    end

%% Step 9: Precompute attachment kernel (Gaussian/triangular, for UseA1AttachmentKernel)
    % Precompute kernel parameters
    if params.UseA1AttachmentKernel && params.A1AttachmentWidth > 0
        halfSpan = ceil(params.A1AttachmentWidth/params.dS);
        jj = -halfSpan:halfSpan;       % integer offsets
        sigma = params.A1AttachmentWidth/3;                  % Gaussian width
        
        params.A1AttachmentKernel = makeKernel(params.dS, params.A1AttachmentWidth, 'tri');
        % Precompute *centered* Gaussian kernel (unnormalized)
        K0 = exp(-( (jj*params.dS).^2 ) / (2*sigma^2));
        % K0 = max(0, 1 - abs(jj)*params.dS/params.A1AttachmentWidth);
        
        % Normalize so sum(K)*dS = 1
        K0 = K0' / (sum(K0) * params.dS);
        
        % Save constants
        params.cached.halfSpan = halfSpan;
        params.cached.jj       = jj;
        params.cached.K0       = K0;
    end

end

%%
function ca = buildCaLayer(params)
% Resolve the Ca-activation switches into the numeric struct read by
% dPUdT_CombinedTransitions / calciumActivation. Ids: model 0 none, 1 clamp,
% 2 twoState, 3 myosim, 4 land; input 1 const, 2 analytic, 3 signal, 4 tworld.
    models = {'none', 'clamp', 'twoState', 'myosim', 'land'};
    inputs = {'const', 'analytic', 'signal', 'tworld'};
    model = find(strcmp(params.CaModel, models)) - 1;
    input = find(strcmp(params.CaInput, inputs));
    if isempty(model)
        error('getParams:CaModel', 'Unknown CaModel ''%s''. Use one of: %s.', ...
            params.CaModel, strjoin(models, ', '));
    end
    if isempty(input)
        error('getParams:CaInput', 'Unknown CaInput ''%s''. Use one of: %s.', ...
            params.CaInput, strjoin(inputs, ', '));
    end
    if ~(params.CaPeriod > 0)
        error('getParams:CaPeriod', 'CaPeriod must be positive (got %g).', params.CaPeriod);
    end

    ca = struct('model', model, 'input', input, 'nStates', 0, 'idx', [], 'x0', [], ...
        'T', params.CaPeriod, 't1', params.CaFirstBeat, 'beatKnots', [], ...
        'Ca_const', 10^(6 - params.pCa), 'kind', params.CaTransientKind, 'opt', struct(), ...
        'Cadia', NaN, 'sig', [], 'clampD', params.CaClampDuration, ...
        'k_on', params.tf_k_on, 'k_off', params.tf_k_off, 'K_coop', params.tf_K_coop, ...
        'useOverlapFactor', logical(params.UseOverlapFactor), ...
        'tw', [], 'absTol', [], 'absTolIdx', [], ...  % T-World block (CaInput 'tworld'); per-state AbsTol for evaluateModel
        'tnc', struct('use', false), 'nTF', 0);       % linked TnC-Ca state (CaTnC); number of thin-filament states before the T-World block

    % thin-filament states, appended after every other optional tail state
    base = params.NumberOfStates*params.ss + 7 + params.UseRegistrationAvailability ...
         + params.UseD0State + params.UseLoadRealign;
    switch model
        case 1  % clamp: gate = 1 for clampD after every beat onset, else 0
            ca.beatKnots = [0, min(ca.clampD, ca.T)];
        case 2  % twoState: N = non-permissive fraction, starts fully off
            ca.nStates = 1;
            ca.x0 = 1;
            ca.tnc = buildTnC(params);
            if ca.tnc.use   % + [C (Ca-bound TnC), Q (Ca-bound AND permissive)], start Ca-free
                ca.nStates = 3;
                ca.x0 = [1, 0, 0];
                checkTnCRegulation(ca);
            end
        case 3  % myosim: N_on = permissive fraction of all sites, starts fully off
            ca.nStates = 1;
            ca.x0 = 0;
        case 4  % land: [Ca_TRPN, B (blocked fraction)], starts Ca-free and fully blocked
            ca.nStates = 2;
            ca.x0 = [0, 1];
            ca.land = struct('ca50', params.land_ca50, 'n', params.land_TRPN_n, ...
                'koff', params.land_koff, 'ku', params.land_ku, 'nperm', params.land_nperm, ...
                'perm50', params.land_perm50, 'beta1', params.land_beta1, 'SLref', params.land_SLref);
            % Land's blocking rate, normalised with its own steady-state XB constants
            % (dr = 0.25, wfrac = 0.5: XSSS = 0.125, XWSS = 0.1875)
            ca.land.kb = params.land_ku*params.land_perm50^params.land_nperm*0.5/(0.5 - 0.125 - 0.1875);
    end
    if model >= 1 && model ~= 2 && isTnCRequested(params)
        error('getParams:CaTnC', 'The linked TnC state (CaTnC.use / CaTworld.coupling ''xbtnc'') needs CaModel = ''twoState''.');
    end
    ca.nTF = ca.nStates;
    ca.idx = base + (1:ca.nStates);

    % Ca source (only a model with Ca-driven kinetics reads it)
    if model >= 2
        switch input
            case 2  % analytic: precompute the kind's coefficients and kinks once
                opt = struct();
                if isfield(params, 'CaTransientOpt') && isstruct(params.CaTransientOpt)
                    opt = params.CaTransientOpt;
                end
                opt.T = ca.T;
                [~, opt] = caTransient(ca.kind, 0, opt);
                ca.opt = opt;
                ca.beatKnots = unique([0, opt.kinks]);
                ca.Cadia = caTransient(ca.kind, ca.T - 1e-4, opt);  % end-of-cycle level
            case 3  % signal: measured trace, Hermite-interpolated (C1) by sigLookup
                if isempty(params.LoadCaMat)
                    error('getParams:LoadCaMat', 'CaInput = ''signal'' needs LoadCaMat.');
                end
                tmp = load(['data\' params.LoadCaMat], 'sig');
                ca.sig = tmp.sig;
                if ~isfield(ca.sig, 'm')   % Catmull-Rom slopes, units/s
                    ca.sig.m = gradient(ca.sig.y(:))*ca.sig.Fs;
                end
                ca.sig.hermite = true;
            case 4  % tworld: the T-World myocyte (ThirdParty/TWorld) is the Ca source
                prev = [];
                if isfield(params, 'ca') && isstruct(params.ca) && isfield(params.ca, 'tw')
                    prev = params.ca.tw;             % reuse the pre-paced resolution if unchanged
                end
                tw = tworldCaLayer(params, ca, prev);
                ca.tw = tw;
                ca.beatKnots = unique([0, min(tw.stimDur, ca.T)]);   % stimulus on / off
                ca.Cadia = tw.Cadia;
                if tw.coupling > 1       % embedded: the 93 T-World states follow the thin-filament state
                    ca.nStates = ca.nStates + tw.n;
                    ca.x0 = [ca.x0, tw.x0];
                    ca.idx = base + (1:ca.nStates);
                    ca.absTolIdx = ca.idx(end - tw.n + 1:end);
                    ca.absTol = tw.absTol;
                end
        end
    end
end

function tf = isTnCRequested(params)
% The linked TnC state is on when CaTnC.use is set or the T-World coupling is 'xbtnc'.
    tf = false;
    if isfield(params, 'CaTnC') && isstruct(params.CaTnC) && isfield(params.CaTnC, 'use')
        tf = logical(params.CaTnC.use);
    end
    if isfield(params, 'CaInput') && strcmp(params.CaInput, 'tworld') && isfield(params, 'CaTworld') ...
            && isstruct(params.CaTworld) && isfield(params.CaTworld, 'coupling') ...
            && strcmp(params.CaTworld.coupling, 'xbtnc')
        tf = true;
    end
end

function tnc = buildTnC(params)
% Constants of the linked TnC-Ca state (calciumActivation.m, twoState). Defaults:
% Land 2017 intact-mode TnC as in T-World (ca50 0.7645 uM, n 1.65, koff 78.54 /s);
% lambda = 10 (switch-on equilibrium gain of Ca-bound over Ca-free units = the
% TnC affinity gain of permissive over blocked units when mu = 1); k_sw matches
% the twoState on-rate k_on*Ca at Ca = ca50 for a Ca-bound fraction 1/2.
    opt = struct();
    if isfield(params, 'CaTnC') && isstruct(params.CaTnC), opt = params.CaTnC; end
    tnc = struct('use', isTnCRequested(params), 'lambda', 10, 'mu', 1, ...
        'ca50', 0.7645, 'n', 1.65, 'koff', 78.54, 'k_sw', []);
    for f = {'lambda', 'mu', 'ca50', 'n', 'koff', 'k_sw'}
        if isfield(opt, f{1}) && ~isempty(opt.(f{1})), tnc.(f{1}) = opt.(f{1}); end
    end
    if isempty(tnc.k_sw), tnc.k_sw = 2*params.tf_k_on*tnc.ca50; end
    if ~(tnc.lambda >= 1) || ~(tnc.mu >= 0 && tnc.mu <= 1)
        error('getParams:CaTnC', 'CaTnC needs lambda >= 1 and 0 <= mu <= 1 (got %g, %g).', tnc.lambda, tnc.mu);
    end
    tnc.koffOn = tnc.koff/tnc.lambda^tnc.mu;    % Ca off rate from permissive units (1/s)
    tnc.k_swApo = tnc.k_sw/tnc.lambda;          % switch-on rate of Ca-free units (1/s)
end

function checkTnCRegulation(ca)
% Warn when the linked TnC set cannot regulate: the thin filament alone (no bound
% heads) is integrated to steady state at pCa 9 and pCa 4.5. Two failure modes:
% the Ca-free switch-on leak k_sw/lambda keeps units on at rest (lambda too small
% for k_off), or the capped Ca-bound on-rate k_sw cannot overcome the cooperative
% off-rate (k_sw too small, e.g. the default mapping with the Marzban set).
% Warns once per distinct set (getParams runs on every evaluateModel call).
    persistent seen
    if isempty(seen), seen = {}; end
    key = sprintf('%.12g|', ca.k_on, ca.k_off, ca.K_coop, ca.tnc.lambda, ca.tnc.mu, ...
        ca.tnc.ca50, ca.tnc.n, ca.tnc.koff, ca.tnc.k_sw);
    if any(strcmp(seen, key)), return; end
    seen{end+1} = key;
    cc = ca;  cc.input = 1;  cc.tw = [];  cc.nTF = 3;
    A = zeros(1, 2);  pCas = [9 4.5];
    for k = 1:2
        cc.Ca_const = 10^(6 - pCas(k));
        P = struct('ca', cc);
        [~, X] = ode15s(@(t, x) tfDeriv(x, P), [0 30], [1 0 0], odeset('RelTol', 1e-8, 'AbsTol', 1e-10));
        A(k) = 1 - X(end, 1);
    end
    if A(1) > 0.1
        warning('getParams:CaTnCLeak', ['CaTnC: %.0f %% of units are permissive at pCa 9 (no heads): the ' ...
            'Ca-free switch-on rate k_sw/lambda = %.3g /s is too fast for k_off = %.3g /s. Raise lambda or lower k_sw.'], ...
            100*A(1), ca.tnc.k_swApo, ca.k_off);
    end
    if A(2) < 0.5
        warning('getParams:CaTnCCap', ['CaTnC: only %.0f %% of units are permissive at pCa 4.5 (no heads): ' ...
            'k_sw = %.3g /s cannot overcome k_off*(1 + K_coop) = %.3g /s. Raise k_sw (e.g. tf_k_on*25 uM).'], ...
            100*A(2), ca.tnc.k_sw, ca.k_off*(1 + ca.K_coop));
    end
end

function d = tfDeriv(x, P)
    [~, dCa] = calciumActivation(0, x, 0, P, 1);
    d = dCa(1:3);
end

function params = fillInDefaults(params, defaults)
    % thanks to Adam Danz from MatlabCentral
    % List fields in both structs
    paramsfn = fieldnames(params); 
    defsfn = fieldnames(defaults); 
    % List fields missing in s
    missingIdx = find(~ismember(defsfn,paramsfn));
    % Assign missing fields to s
    for i = 1:length(missingIdx)
        params.(defsfn{missingIdx(i)}) = defaults.(defsfn{missingIdx(i)}); 
    end
end   

function K = makeKernel(dS, Ax, kernelType)
    arguments
        dS (1,1) double {mustBePositive}
        Ax (1,1) double {mustBePositive}
        kernelType (1,:) char {mustBeMember(kernelType,{'tri','gauss'})} = 'gauss'
    end

    % number of grid points on each side
    halfSpan = ceil(Ax / dS);    % in bins
    
    % make odd length
    L = 2*halfSpan + 1;

    % spatial coordinates (centered)
    x = (-halfSpan:halfSpan) * dS;

    switch kernelType
        case 'tri'
            % triangular kernel: w = max(0, 1 - |x|/Ax)
            K = max(0, 1 - abs(x)/Ax);

        case 'gauss'
            % gaussian: sigma chosen so Ax spans roughly 3σ
            sigma = Ax/3;
            K = exp(-(x.^2)/(2*sigma^2));
    end

    % normalize so sum(K)*dS = 1
    K = K / (sum(K));
end
