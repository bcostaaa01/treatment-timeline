function result = runTwoArea(params, T, opts)
%RUNTWOAREA Simulate the two-area network for T ms and return a result struct.
%   params: from models.twoArea().defaults(), with control values changed.
%   opts (optional):
%     seed     (default 1)
%     dt       (ms, default model dt)
%     binMs    (default 1): rates and lfp are averaged over bins of this length
%     pulses   struct array with fields area ('vACC' or 'dlPFC'), t0 (ms),
%              dur (ms). Task pulses: 200 Hz Poisson, 2.4 nS (Fig. 2 legend).
%              Default: none (the healthy high state needs input, Results).
%   status: 'ok', 'diverged' (state left bounds, trace kept) or
%   'rate_limit' (a group's mean rate above 200 spikes/s over 10 ms, run stopped).
%   lfp: our own proxy per area (see models/twoArea.m, signals), not from the paper.

if nargin < 3 || isempty(opts)
    opts = struct();
end
m = models.twoArea();
seed = getOpt(opts, 'seed', 1);
dt = getOpt(opts, 'dt', m.dt);
binMs = getOpt(opts, 'binMs', 1);
pulses = getOpt(opts, 'pulses', struct('area', {}, 't0', {}, 'dur', {}));

if dt > m.dtMax
    warning('net:dtAboveMax', 'dt = %g ms is above the maximum %g ms.', dt, m.dtMax);
end

% Memory guard: spike storage at the 200 spikes/s cap, plus the state.
maxBytes = m.N * 200 * (T / 1000) * 8 + m.N * 6 * 8;
if maxBytes > 2e9
    error('net:memory', 'Run would need up to %.1f GB; refusing to start (limit 2 GB).', ...
        maxBytes / 1e9);
end

p = m.prepare(params, seed);
nSteps = round(T / dt);
binSteps = round(binMs / dt);
nBins = floor(nSteps / binSteps);
state = m.init(p, m.N);
spikeTimes = cell(m.N, 1);
for u = 1:m.N
    spikeTimes{u} = zeros(0, 1);
end
groupSize = arrayfun(@(g) numel(g.idx), m.groups);
rates = zeros(nBins, numel(m.groups));
lfp = zeros(nBins, 2);
counts = zeros(1, numel(m.groups));
lfpAcc = zeros(1, 2);
status = 'ok';
message = '';
binsDone = 0;

for i = 1:nBins * binSteps
    t = (i - 1) * dt;
    p.stimOn = [pulseOn(pulses, 'vACC', t), pulseOn(pulses, 'dlPFC', t)];
    [state, spiked] = sim.step(m, state, 0, p, t, dt);
    if ~sim.checkState(state)
        status = 'diverged';
        message = sprintf('state left bounds during step to t = %g ms', t + dt);
        break
    end
    for u = find(spiked)'
        spikeTimes{u}(end + 1, 1) = t + dt; %#ok<AGROW>
    end
    for g = 1:numel(m.groups)
        counts(g) = counts(g) + sum(spiked(m.groups(g).idx));
    end
    sig = m.signals(state, p);
    lfpAcc = lfpAcc + sig.lfp;
    if mod(i, binSteps) == 0
        binsDone = binsDone + 1;
        rates(binsDone, :) = counts ./ (groupSize * binMs / 1000);
        lfp(binsDone, :) = lfpAcc / binSteps;
        counts(:) = 0;
        lfpAcc(:) = 0;
        if binsDone >= 10
            recent = mean(rates(binsDone - 9:binsDone, :), 1);
            if any(recent > 200)
                status = 'rate_limit';
                message = sprintf('a group mean rate exceeded 200 spikes/s at t = %g ms', t + dt);
                break
            end
        end
    end
end

nKeep = binsDone;
result.t = binMs * ((1:nKeep)' - 0.5);
result.rates = rates(1:nKeep, :);
result.groupNames = {m.groups.name};
result.lfp = lfp(1:nKeep, :);
result.lfpDefined = true;
result.lfpLabel = sig.lfpLabel;
result.spikeTimes = spikeTimes;
result.params = params;
result.seed = seed;
result.dt = dt;
result.commit = gitCommit();
result.status = status;
result.message = message;
end

function on = pulseOn(pulses, area, t)
on = false;
for k = 1:numel(pulses)
    if strcmp(pulses(k).area, area) && t >= pulses(k).t0 && t < pulses(k).t0 + pulses(k).dur
        on = true;
        return
    end
end
end

function value = getOpt(opts, name, default)
if isfield(opts, name)
    value = opts.(name);
else
    value = default;
end
end

function c = gitCommit()
root = fileparts(fileparts(mfilename('fullpath')));
[code, out] = system(sprintf('git -C "%s" rev-parse --short HEAD', root));
if code == 0
    c = strtrim(out);
else
    c = 'unknown';
end
end
