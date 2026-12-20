function result = run(model, params, stimulus, T, opts)
%RUN Simulate a model for T ms with a fixed step and return a result struct.
%   stimulus is @(t) -> input (scalar or N-by-1).
%   opts (optional): dt (ms, default model.dt), N (default 1), seed (default 1).
%   The seed is stored in the result; the three models are deterministic,
%   so it has no effect yet.
%   On divergence the run stops, keeps the trace so far and sets status 'diverged'.

if nargin < 5 || isempty(opts)
    opts = struct();
end
dt = getOpt(opts, 'dt', model.dt);
N = getOpt(opts, 'N', 1);
seed = getOpt(opts, 'seed', 1);

if dt > model.dtMax
    warning('sim:dtAboveMax', ...
        'dt = %g ms is above the safe maximum %g ms for model %s.', ...
        dt, model.dtMax, model.name);
end

nSteps = round(T / dt);
t = (0:nSteps)' * dt;
V = zeros(nSteps + 1, N);
spikeTimes = cell(N, 1);
for u = 1:N
    spikeTimes{u} = zeros(0, 1);
end

state = model.init(params, N);
V(1, :) = model.observables(state).V';
status = 'ok';
message = '';
nKeep = nSteps + 1;

for i = 1:nSteps
    [state, spiked] = sim.step(model, state, stimulus(t(i)), params, t(i), dt);
    if ~sim.checkState(state)
        status = 'diverged';
        message = sprintf('state left bounds during step to t = %g ms', t(i + 1));
        nKeep = i;
        break
    end
    V(i + 1, :) = model.observables(state).V';
    for u = find(spiked)'
        spikeTimes{u}(end + 1, 1) = t(i + 1); %#ok<AGROW>
    end
end

result.t = t(1:nKeep);
result.V = V(1:nKeep, :);
result.spikeTimes = spikeTimes;
result.params = params;
result.dt = dt;
result.seed = seed;
result.model = model.name;
result.status = status;
result.message = message;
end

function value = getOpt(opts, name, default)
if isfield(opts, name)
    value = opts.(name);
else
    value = default;
end
end
