function [eff, dCa, diag] = calciumActivation(t, xCa, bound, params, Nov, SL)
%CALCIUMACTIVATION  Ca source + thin-filament activation, as effectors on the XB cycle.
%
%   [EFF, DCA, DIAG] = CALCIUMACTIVATION(T, XCA, BOUND, PARAMS, NOV) is called once
%   per RHS evaluation by dPUdT_CombinedTransitions when PARAMS.ca.model ~= 0.
%   It never runs for CaModel = 'none', which is the calibrated saturating-Ca
%   model and stays byte-identical.
%
%   Inputs
%     T       time (s)
%     XCA     the Ca-layer states, PU(params.ca.idx) (empty for 'clamp'):
%             [N (thin filament); C, Q (linked TnC state, if on); T-World states
%             (93) when CaInput = 'tworld' with an embedded coupling, see
%             tworldCaLayer.m]. params.ca.nTF = number of thin-filament states.
%     BOUND   attached-head fraction p1_0 + p2_0 + p3_0. Proxy for the bound-site
%             fraction (one binding site per head); the overlap factor stays
%             in the RHS's own RD1 = ka_eff*PD*N_overlap*f_lattice.
%     NOV     geometric filament overlap (fraction of sites in the overlap zone),
%             before the RHS turns it into its overlap factor; read by 'myosim' only
%     PARAMS  read only. PARAMS.ca is resolved by getParams (buildCaLayer):
%             numeric ids, precomputed constants and transient coefficients.
%             Writing into PARAMS here would copy its ~300-field header on
%             every call (measured 10.6 us, ~7 % of an RHS call); reading is free.
%
%   Outputs
%     EFF     effector multipliers on the cross-bridge cycle. EFF(1) multiplies
%             ka_eff (attachment availability). Further effectors (SRX exit,
%             attachment kinetics) take the next indices when implemented.
%     DCA     d(XCA)/dt, same length as XCA
%     DIAG    [Ca (uM, NaN for 'clamp'), EFF(1)], appended to the RHS outputs
%
%   Layers (see Analyses/CalciumTwitch/conclusions.md):
%     source  params.ca.input  1 const (pCa) | 2 analytic (caTransient kind,
%                              fired every CaPeriod from CaFirstBeat) | 3 signal
%                              | 4 tworld (the T-World human ventricular myocyte,
%                              ThirdParty/TWorld; see tworldCaLayer.m: either its
%                              standalone-beat Ca as a periodic table, or its 93
%                              states integrated here, with Land's or this model's
%                              thin filament buffering the troponin Ca)
%     model   params.ca.model  1 clamp    : rectangular availability pulse per
%                                            beat, no state (bandwidth probe)
%                              2 twoState : Tewari 2016 / Campbell 2018 /
%                                            Marzban 2020, one state N (non-
%                                            permissive fraction of sites):
%         Jon  = k_on*Ca*N*(1 + K_coop*(1-N))
%         Joff = k_off*Pu*(1 + K_coop*N),   Pu = max(0, 1 - N - bound)
%         gate = Pu/(1 - bound)
%       Sites held by bound heads cannot switch off (cross-bridge feedback);
%       at N = 0 the gate is exactly 1.
%       With the linked TnC state (params.CaTnC.use, or CaTworld.coupling 'xbtnc'),
%       XCA = [N; C; Q]: C = Ca-bound TnC fraction (the troponin Ca buffer), Q = Ca-
%       bound AND permissive. Ca binds TnC with Land's kinetics, the switch-on rate
%       is k_sw for Ca-bound and k_sw/lambda for Ca-free units, and permissive units
%       release Ca lambda^mu times slower (mu = 1: detailed balance; mu = 0: C is
%       Land's buffer). See linkedTnC below and
%       Analyses/TWorldCoupling/tnc_state_proposal.md.
%                              3 myosim   : the same kinetics written as in MyoSim
%                                            (Campbell lab MATMyoSim, update_*.m), one
%                                            state N_on (permissive fraction of ALL
%                                            sites), switchable only inside the overlap:
%         Jon  = k_on*Ca*(Nov - N_on)*(1 + K_coop*N_on/Nov)
%         Joff = k_off*(N_on - bound)*(1 + K_coop*(Nov - N_on)/Nov)
%       MyoSim attaches in proportion to the free ON sites (N_on - bound). The RHS
%       already applies its overlap factor (Nov - bound)/unattached (UseOverlapFactor),
%       so the gate is (N_on - bound)/(Nov - bound): the product is MyoSim's site
%       term, and the gate is 1 when every overlap site is on. Without
%       UseOverlapFactor the RHS applies Nov, and the gate is (N_on - bound)/Nov.
%       At Nov = 1 the model reduces exactly to twoState with N = 1 - N_on, except
%       for the gate normalisation (1 - bound) vs (Nov - bound) = the same at Nov = 1.
%                              4 land     : the Land 2017 human thin filament as in
%                                            T-World (getContractionLand, intact mode),
%                                            two states [Ca_TRPN, B]:
%         dCa_TRPN = koff*((Ca/ca50)^n*(1 - Ca_TRPN) - Ca_TRPN)
%         dB       = kb*min(100, Ca_TRPN^(-nperm/2))*Pu - ku*Ca_TRPN^(nperm/2)*B
%         Pu = max(0, 1 - B - bound),  gate = Pu/(1 - bound)
%       Land's own attached fraction XW + XS is replaced by BOUND. Length
%       dependence: ca50 + land_beta1*min(0.2, SL/land_SLref - 1), SL = the
%       tissue-length state (Land's lambda). Constants land_* in getParams.
%     SL      tissue length (um), read by 'land' only
%
%   See also: getParams, caTransient, tworldCaLayer, dPUdT_CombinedTransitions

ca = params.ca;
switch ca.model
    case 1  % clamp
        tt = t - ca.t1;
        on = tt >= 0 && mod(tt, ca.T) < ca.clampD;
        eff = double(on);
        dCa = zeros(0, 1);
        diag = [NaN, eff];

    case 2  % twoState
        Ca = caSource(t, ca, xCa);
        N  = min(1, max(0, xCa(1)));
        Pu = max(0, 1 - N - bound);
        if ~ca.tnc.use
            Jon  = ca.k_on*Ca*N*(1 + ca.K_coop*(1 - N));
            Joff = ca.k_off*Pu*(1 + ca.K_coop*N);
            dCa  = Joff - Jon;
            dA   = Jon - Joff;                          % permissive fraction A = 1 - N
            dC   = dA;
        else
            [dCa, dC] = linkedTnC(Ca, N, xCa(2), xCa(3), Pu, ca);
            dA = -dCa(1);
        end
        eff  = Pu/max(1 - bound, eps);
        diag = [Ca, eff];

    case 3  % myosim
        Ca  = caSource(t, ca, xCa);
        Nov = max(Nov, eps);
        Non = min(Nov, max(0, xCa(1)));
        Pu  = max(0, Non - bound);                      % free ON sites
        Jon  = ca.k_on*Ca*(Nov - Non)*(1 + ca.K_coop*Non/Nov);
        Joff = ca.k_off*Pu*(1 + ca.K_coop*(Nov - Non)/Nov);
        dCa  = Jon - Joff;
        dA   = dCa;                                     % permissive fraction A = N_on
        dC   = dA;
        if ca.useOverlapFactor
            eff = Pu/max(Nov - bound, eps);
        else
            eff = Pu/Nov;
        end
        diag = [Ca, eff];

    case 4  % land: Land 2017 thin filament (TnC + tropomyosin block), Ca in uM, t in s
        Ca = caSource(t, ca, xCa);
        L  = ca.land;
        cT = min(1, max(0, xCa(1)));
        B  = min(1, max(0, xCa(2)));
        Pu = max(0, 1 - B - bound);                     % Land's XU: unblocked and unbound
        ca50 = L.ca50 + L.beta1*min(0.2, SL/L.SLref - 1);   % Land's lambda = tissue length / reference
        dcT = L.koff*((Ca/ca50)^L.n*(1 - cT) - cT);
        dB  = L.kb*min(100, cT^(-L.nperm/2))*Pu - L.ku*cT^(L.nperm/2)*B;
        dCa = [dcT; dB];
        dA  = dcT;                                      % TnC Ca flux, as T-World's buffer
        eff = Pu/max(1 - bound, eps);
        diag = [Ca, eff];
end

% T-World embedded in the state vector: its derivatives follow the thin-filament state
if ca.input == 4 && ca.tw.coupling > 1
    if ca.tw.coupling == 4, dBuf = dC; else, dBuf = dA; end
    dCa = [dCa; tworldDerivs(t, xCa(ca.nTF + 1:end), ca, dBuf)];
end
end

function [dX, dC] = linkedTnC(Ca, N, C, Q, Pu, ca)
% twoState thin filament with a linked TnC-Ca state (Analyses/TWorldCoupling/
% tnc_state_proposal.md). A regulatory unit is (blocked | permissive) x (Ca-free |
% Ca-bound); states N (blocked), C (Ca-bound TnC) and Q (Ca-bound AND permissive):
%   X01 = C - Q (blocked, Ca)   X10 = 1 - N - Q (permissive, no Ca)   X00 = N - X01
% Ca binding (Land 2017 TnC kinetics, Hill-type on-rate, same in both states):
%   kb = koff*(Ca/ca50)^n;  off rate koff (blocked), koff/lambda^mu (permissive)
% Switching, cooperative factors and bound-head holding as in twoState:
%   on : k_sw (Ca-bound), k_sw/lambda (Ca-free), x (1 + K_coop*(1 - N))
%   off: k_off x (1 + K_coop*N) x fu, fu = Pu/(1 - N) the head-free permissive units
% mu = 1: detailed balance on the (switch x Ca) square; mu = 0: C is exactly Land's
% buffer, dC = kb*(1 - C) - koff*C, with no back-action of the switch on TnC.
T   = ca.tnc;
C   = min(1, max(0, C));
Q   = min(C, max(0, Q));
X01 = max(0, C - Q);
X10 = max(0, 1 - N - Q);
X00 = max(0, N - X01);
kb  = T.koff*(Ca/T.ca50)^T.n;
fu  = Pu/max(1 - N, eps);
cOn  = 1 + ca.K_coop*(1 - N);
cOff = ca.k_off*(1 + ca.K_coop*N)*fu;
b0 = kb*X00 - T.koff*X01;                       % Ca binding, blocked units
b1 = kb*X10 - T.koffOn*Q;                       % Ca binding, permissive units
s1 = T.k_sw*X01*cOn - cOff*Q;                   % switch on, Ca-bound
s0 = T.k_swApo*X00*cOn - cOff*X10;              % switch on, Ca-free
dC = b0 + b1;
dX = [-(s0 + s1); dC; b1 + s1];
end

function Ca = caSource(t, ca, xCa)
% Cytosolic [Ca2+] (uM) at time t.
switch ca.input
    case 1  % const
        Ca = ca.Ca_const;
    case 2  % analytic, one fixed frequency
        tt = t - ca.t1;
        if tt < 0
            Ca = ca.Cadia;
        else
            Ca = caTransient(ca.kind, tt, ca.opt);
        end
    case 3  % measured
        Ca = sigLookup(ca.sig, t);
    case 4  % T-World
        if ca.tw.coupling == 1           % periodic table of one standalone beat
            tt = t - ca.t1;
            if tt < 0
                Ca = ca.tw.Cadia;
            else
                Ca = sigLookup(ca.tw.sig, mod(tt, ca.T));
            end
        else                             % embedded: cytosolic Ca is a state (mM -> uM)
            Ca = 1e3*xCa(ca.nTF + ca.tw.iCa);
        end
end
end

function dy = tworldDerivs(t, y, ca, dBuf)
% d/dt (1/s) of the 93 embedded T-World states (model_TWorld works in ms and mM).
% Before the first beat the block is frozen at its pre-paced state.
tw = ca.tw;
tt = t - ca.t1;
if tt < 0
    dy = zeros(numel(y), 1);
    return;
end
tms  = 1e3*mod(tt, ca.T);                 % ms since the beat onset: the stimulus is on for tms <= stimDur
ydot = model_TWorld(tms, y(:), 1, tw.args{:});
if tw.coupling >= 3
    % 'xb' / 'xbtnc': the troponin Ca flux is this model's thin filament, not Land's
    % Ca_TRPN: dBuf = dA (permissive fraction, 'xb') or dC (Ca-bound TnC, 'xbtnc').
    % ydot(iTnC) = Bmax_TnClow*dCa_TRPN/dt is Land's flux (mM/ms), already subtracted
    % from the cytosolic Ca derivative; put it back and take ours out instead.
    Jours = tw.Bmax_TnClow*dBuf/1e3;      % mM/ms, dBuf in 1/s
    ydot(tw.iCa)  = ydot(tw.iCa) + ydot(tw.iTnC) - Jours;
    ydot(tw.iTnC) = Jours;                % bookkeeping state: Ca bound to TnC (mM)
end
dy = 1e3*ydot(:);
end
