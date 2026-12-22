%% TestTnCState.m -- checks of the linked TnC-Ca state (CaTnC, CaTworld.coupling 'xbtnc')
%
%   U1  state layout: 'twoState' + CaTnC.use adds 3 states [N C Q]; 'xbtnc' puts the
%       93 T-World states after them; CaModel 'myosim' + CaTnC is refused
%   U2  detailed balance (mu = 1): thin filament alone at constant Ca, no bound heads,
%       integrated to steady state -> every edge flux of the (switch x Ca) square is 0
%       (the cycle flux), and C/Q satisfy the two binding equilibria
%   U3  Land limit (mu = 0): C relaxes to Land's buffer, x^n/(1 + x^n), x = Ca/ca50,
%       whatever the switch does; and dC equals Land's dCa_TRPN at any state
%   U4  bound-head feedback: at fixed Ca, more bound heads -> more permissive units
%       -> more Ca on TnC (mu = 1) and none extra (mu = 0)
%   Byte-identity of the existing configurations is RhsFingerprint.m (compare with
%   a fingerprint saved before the change).

P0 = loadParams('human_twitch_t1_isoT');
P0.CaModel = 'twoState';  P0.CaInput = 'const';  P0.pCa = 6.1;
pass = true;

%% U1 layout
P = mk(P0, struct('use', true));
assert(P.ca.nStates == 3 && P.ca.nTF == 3 && isequal(P.ca.x0, [1 0 0]), 'U1 TnC layout');
Pm = P0;  Pm.CaModel = 'myosim';  Pm.CaTnC = struct('use', true);
try, getParams(Pm, [], true, false); ok = false; catch, ok = true; end
assert(ok, 'U1 myosim + CaTnC must be refused');
fprintf('U1 layout ok: nStates %d, nTF %d, myosim refused\n', P.ca.nStates, P.ca.nTF);

%% U2 detailed balance at mu = 1, U3 Land limit at mu = 0
Ca = 10^(6 - P0.pCa);
for mu = [1 0]
    P = mk(P0, struct('use', true, 'mu', mu));
    f = @(t, x) rhsTF(t, x, 0, P);
    [~, X] = ode15s(f, [0 50], [1 0 0], odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
    x = X(end, :);
    [J, cyc] = edgeFluxes(Ca, x, 0, P);
    T = P.ca.tnc;  xx = (Ca/T.ca50)^T.n;
    Cland = xx/(1 + xx);
    fprintf('U2/U3 mu=%g: N %.4f C %.4f Q %.4f | edge fluxes %s | cycle %.2e | Land C %.4f\n', ...
        mu, x(1), x(2), x(3), mat2str(J, 3), cyc, Cland);
    if mu == 1
        pass = pass && max(abs(J)) < 1e-8;
    else
        pass = pass && abs(x(2) - Cland) < 1e-8;
        % dC = Land's dCa_TRPN at arbitrary states
        rng(2);  e = 0;
        for k = 1:20
            w = -log(rand(1, 4));  w = w/sum(w);                 % [X00 X01 X10 X11], a valid state
            xs = [w(1) + w(2), w(2) + w(4), w(4)];
            d = rhsTF(0, xs', 0.1*rand, P);
            e = max(e, abs(d(2) - T.koff*(xx*(1 - xs(2)) - xs(2))));
        end
        fprintf('     mu=0: max |dC - Land dCa_TRPN| over 20 random states = %.2e\n', e);
        pass = pass && e < 1e-10;
    end
end

%% U4 bound-head feedback on TnC at fixed Ca
for mu = [1 0]
    P = mk(P0, struct('use', true, 'mu', mu));
    Cs = [];
    for bnd = [0 0.05 0.15]
        [~, X] = ode15s(@(t, x) rhsTF(t, x, bnd, P), [0 50], [1 0 0], odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
        Cs(end+1, :) = [bnd, 1 - X(end, 1), X(end, 2)]; %#ok<SAGROW>
    end
    fprintf('U4 mu=%g  bound -> (permissive, C): %s\n', mu, mat2str(Cs, 4));
    if mu == 1, pass = pass && all(diff(Cs(:, 3)) > 0); else, pass = pass && max(abs(diff(Cs(:, 3)))) < 1e-8; end
end

fprintf('TestTnCState: %s\n', string(pass));

function P = mk(P0, tnc)
P0.CaTnC = tnc;
P = getParams(P0, [], true, false);
end

function d = rhsTF(t, x, bound, P)
% thin-filament derivatives only (the first nTF entries of calciumActivation's dCa)
[~, dCa] = calciumActivation(t, x, bound, P, 1);
d = dCa(1:3);
end

function [J, cyc] = edgeFluxes(Ca, x, bound, P)
% net fluxes on the four edges of the (blocked/permissive) x (Ca-free/Ca-bound) square
ca = P.ca;  T = ca.tnc;
N = x(1);  C = x(2);  Q = x(3);
X01 = C - Q;  X10 = 1 - N - Q;  X00 = N - X01;
Pu = max(0, 1 - N - bound);  fu = Pu/max(1 - N, eps);
kb = T.koff*(Ca/T.ca50)^T.n;
cOn = 1 + ca.K_coop*(1 - N);  cOff = ca.k_off*(1 + ca.K_coop*N)*fu;
J = [kb*X00 - T.koff*X01, kb*X10 - T.koffOn*Q, T.k_sw*X01*cOn - cOff*Q, T.k_swApo*X00*cOn - cOff*X10];
cyc = J(1) - J(2);      % at steady state the four edge fluxes are +-cyc
end
