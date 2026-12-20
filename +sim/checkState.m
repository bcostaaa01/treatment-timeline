function ok = checkState(state)
%CHECKSTATE True if all state values are finite and |V| <= 500 mV.
%   Column 1 of the state is the membrane voltage for every model.

ok = all(isfinite(state(:))) && all(abs(state(:, 1)) <= 500);
end
