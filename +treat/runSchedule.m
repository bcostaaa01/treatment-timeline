function out = runSchedule(sched, opts)
%RUNSCHEDULE Run the depression-like network headless under a parameter schedule.
%   sched.T       run length, simulated ms
%   sched.tau     vACC AMPA decay (ms), constant
%   sched.el      @(tMs) -> vACC excitatory leak reversal (mV)
%   sched.pulses  onsets (ms) of dlPFC task pulses, each sched.pulseMs long
%   sched.pulseMs pulse length (ms)
%   opts.seed (default 1), opts.binMs (default 100)
%
%   out.t (bin centres, ms), out.vACC and out.dlPFC (excitatory spikes/s per
%   cell per bin), out.el (schedule value per bin), out.status.
%   The network model itself is models.twoArea, unchanged.

if nargin < 2
    opts = struct();
end
seed = getOpt(opts, 'seed', 1);
binMs = getOpt(opts, 'binMs', 100);

m = models.twoArea();
dt = m.dt;
p = m.prepare(m.defaults(), seed);
p.tauAMPA_vACC = sched.tau;
state = m.init(p, m.N);

iV = m.groups(strcmp({m.groups.name}, 'vACC E')).idx;
iD = m.groups(strcmp({m.groups.name}, 'dlPFC E')).idx;
binSteps = round(binMs / dt);
nBins = floor(sched.T / binMs);
out.t = ((1:nBins)' - 0.5) * binMs;
out.vACC = zeros(nBins, 1);
out.dlPFC = zeros(nBins, 1);
out.el = zeros(nBins, 1);
out.status = 'ok';

for b = 1:nBins
    tBin = (b - 1) * binMs;
    % The schedule is slow compared with a bin, so one value per bin is enough.
    p.VL_vACC_E = sched.el(tBin);
    out.el(b) = p.VL_vACC_E;
    cV = 0;
    cD = 0;
    for s = 1:binSteps
        t = tBin + (s - 1) * dt;
        p.stimOn = [0, double(any(t >= sched.pulses & t < sched.pulses + sched.pulseMs))];
        [state, spiked] = sim.step(m, state, 0, p, t, dt);
        cV = cV + sum(spiked(iV));
        cD = cD + sum(spiked(iD));
    end
    if ~sim.checkState(state)
        out.status = 'diverged';
        out.t = out.t(1:b);
        out.vACC = out.vACC(1:b);
        out.dlPFC = out.dlPFC(1:b);
        out.el = out.el(1:b);
        break
    end
    out.vACC(b) = cV / (numel(iV) * binMs * 1e-3);
    out.dlPFC(b) = cD / (numel(iD) * binMs * 1e-3);
end
end

function v = getOpt(opts, name, default)
if isfield(opts, name)
    v = opts.(name);
else
    v = default;
end
end
