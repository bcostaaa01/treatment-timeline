function [state, spiked] = step(model, state, input, params, t, dt)
%STEP Advance a model by one fixed step of dt ms.
%   input is a scalar or N-by-1. spiked is N-by-1 logical.
%   Optional model.preStep(state, params, dt) runs before the integrator
%   (used for Poisson input); models without it are unaffected.

if isfield(model, 'preStep') && ~isempty(model.preStep)
    state = model.preStep(state, params, dt);
end

if isempty(model.afterStep)
    Vbefore = model.observables(state).V;
end

switch model.integrator
    case 'euler'
        state = state + dt * model.deriv(t, state, input, params);
    case 'rk4'
        k1 = model.deriv(t, state, input, params);
        k2 = model.deriv(t + dt / 2, state + dt / 2 * k1, input, params);
        k3 = model.deriv(t + dt / 2, state + dt / 2 * k2, input, params);
        k4 = model.deriv(t + dt, state + dt * k3, input, params);
        state = state + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
    otherwise
        error('sim:integrator', 'Unknown integrator "%s" in model %s.', ...
            model.integrator, model.name);
end

if isempty(model.afterStep)
    % No reset rule: a spike is an upward crossing of 0 mV.
    Vafter = model.observables(state).V;
    spiked = Vbefore < 0 & Vafter >= 0;
else
    [state, spiked] = model.afterStep(state, params);
end
end
