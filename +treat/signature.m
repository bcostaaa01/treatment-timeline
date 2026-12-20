function sig = signature(scn)
%SIGNATURE The scenario values a replay file depends on.
%   A stored replay is only shown when its signature equals the current one.
sig = [scn.shiftMax, scn.D50, scn.phaseS, scn.rampS, scn.doseMg, ...
    scn.pulseEveryS, scn.pulseMs, scn.tau, scn.el0, scn.seed];
end
