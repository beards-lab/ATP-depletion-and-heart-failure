function PR = protocolSpec()
%PROTOCOLSPEC  The shared protocol battery for the Land reference and the cross-bridge model.
PR.pCa    = [7.0 6.6 6.4 6.2 6.1 6.0 5.9 5.8 5.7 5.6 5.4 5.2 5.0 4.5];
PR.pCaMax = 4.5;
PR.Tktr   = 1.0;                       % s, redevelopment window
PR.T      = 1.0;                       % s, pacing period (T-World 1 Hz)
PR.tb     = (0:0.005:0.995)';          % s, twitch grid after the stimulus
PR.nbLand = 6;                         % Land beats from diastole (last one scored)
PR.vels   = [0.1 0.25 0.5 1 1.5 2 3];  % ML/s shortening
PR.fvDist = 0.1;                       % ML of shortening before the read-out (runFVExperiment rule)
end
