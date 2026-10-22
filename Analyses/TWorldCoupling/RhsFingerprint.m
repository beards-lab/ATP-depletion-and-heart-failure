function S = RhsFingerprint()
%RHSFINGERPRINT  PU0 and RHS outputs of a few Ca-layer configurations on fixed, non-trivial states.
%   Used to check that a change to the Ca layer leaves existing configurations byte-identical:
%   save S before the change, rerun after, and compare with isequal.
cfgs = {
    'ExampleHighATP',       {}
    'human_twitch_t1_isoT', {}
    'human_twitch_t1_isoT', {'CaModel', 'twoState', 'CaInput', 'const', 'pCa', 5.6}
    'human_twitch_t1_isoT', {'CaModel', 'twoState', 'CaInput', 'tworld', 'CaFirstBeat', 0.05, 'CaTworld', struct('coupling', 'land')}
    'human_twitch_t1_isoT', {'CaModel', 'twoState', 'CaInput', 'tworld', 'CaFirstBeat', 0.05, 'CaTworld', struct('coupling', 'xb')}
    };
S = struct('name', {}, 'PU0', {}, 'f', {}, 'o', {});
for c = 1:size(cfgs, 1)
    b = loadParams(cfgs{c, 1});
    nv = cfgs{c, 2};
    for i = 1:2:numel(nv), b.(nv{i}) = nv{i+1}; end
    P = getParams(b, [], true, false);  P.Vums = 0;  P.v = 0;
    rng(1);
    Y = P.PU0(:)' + 1e-3*rand(3, numel(P.PU0)).*(P.PU0(:)' ~= 0 | true);
    f = [];  o = [];
    for k = 1:size(Y, 1)
        for vel = [0 -0.5]
            P.Vums = vel;
            [fk, ok] = dPUdT_CombinedTransitions(0.1 + 0.07*k, Y(k, :)', P);
            f = [f; fk(:)'];  o = [o; ok(:)']; %#ok<AGROW>
        end
    end
    S(c) = struct('name', sprintf('%s %s', cfgs{c, 1}, strjoin(cellfun(@toStr, nv, 'UniformOutput', false), ' ')), ...
        'PU0', P.PU0, 'f', f, 'o', o);
end
end
function s = toStr(v)
if ischar(v), s = v; elseif isstruct(v), s = jsonencode(v); else, s = num2str(v); end
end
