function scn = scenario()
%SCENARIO Parameters of the illustrative treatment timeline. Edit them here.
%   The dose labels are mapped to an arbitrary excitability shift chosen by
%   hand (see treat.calibrate). Nothing here models serotonin, drug levels
%   or real treatment response.

% ---- Easy-to-edit parameters -------------------------------------------
scn.shiftMax = 1.25;             % mV, shift the mapping approaches at very high doses
scn.D50 = 40;                    % mg, dose that gives half of shiftMax
scn.phaseS = [20 20 20 20];      % simulated seconds per phase
scn.rampS = [0 20 20 0];         % simulated seconds of ramp at the start of each phase
scn.doseMg = [0 10 20 20];       % dose label per phase
scn.pulseEveryS = 5;             % a dlPFC pulse every this many simulated seconds
scn.pulseMs = 150;               % length of each scripted dlPFC pulse, ms
scn.tau = 2.15;                  % ms, vACC AMPA decay in the depression-like column
scn.el0 = -70;                   % mV, untreated leak reversal
scn.seed = 1;                    % fixed, so a run is reproducible
% -------------------------------------------------------------------------
% Why these values (treat.calibrate, seed 1, 2026-12-20): with 150 ms pulses the
% dlPFC first takes over when the leak reversal is at about -70.35 mV. The
% mapping puts 10 mg at -70.25 mV (vACC weaker, pulses still fail) and 20 mg
% at about -70.42 mV (past that point). A 250 ms pulse, the length of the
% manual button, takes over even untreated, so the script uses a shorter one.

scn.names = {'Untreated', 'Escitalopram 10 mg', 'Escitalopram 20 mg', 'Follow-up'};
scn.notes = {'baseline', 'weeks 0-4 (time compressed)', ...
    'dose increased (time compressed)', 'final value held'};
scn.disclaimer = ['Illustrative scenario. Dose labels are mapped to an arbitrary ' ...
    'excitability shift chosen by hand; this model does not simulate serotonin, ' ...
    'drug levels or real treatment response. Time is compressed. Not clinical evidence.'];

% Saturating dose-to-effect mapping: doubling the dose less than doubles the shift.
scn.shiftOf = @(dose) scn.shiftMax * dose ./ (dose + scn.D50);
scn.elTarget = scn.el0 - scn.shiftOf(scn.doseMg);   % mV per phase
scn.edgesS = [0 cumsum(scn.phaseS)];                % phase boundaries, simulated s
scn.totalS = scn.edgesS(end);
scn.el = @(tS) elAt(scn, tS);
scn.phaseAt = @(tS) min(numel(scn.phaseS), find(tS >= scn.edgesS(1:end - 1), 1, 'last'));
end

function el = elAt(scn, tS)
% Leak reversal at simulated time tS: each phase ramps linearly from the
% previous phase's target to its own target over its ramp time, then holds.
k = min(numel(scn.phaseS), find(tS >= scn.edgesS(1:end - 1), 1, 'last'));
if isempty(k)
    k = 1;
end
if k == 1
    from = scn.el0;
else
    from = scn.elTarget(k - 1);
end
to = scn.elTarget(k);
if scn.rampS(k) <= 0
    el = to;
else
    f = min(1, (tS - scn.edgesS(k)) / scn.rampS(k));
    el = from + f * (to - from);
end
end
