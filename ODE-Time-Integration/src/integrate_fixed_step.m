function S = integrate_fixed_step(stepper, s0, t)
%INTEGRATE_FIXED_STEP  March a one-step method over the time grid t.
%   stepper : @(s, dt) -> next state
%   s0      : initial state (column vector)
%   S       : numel(s0)-by-numel(t) array; S(:,1) is the initial condition at t(1)
    S = zeros(numel(s0), numel(t));
    S(:,1) = s0(:);
    for n = 1:numel(t)-1
        S(:,n+1) = stepper(S(:,n), t(n+1) - t(n));
    end
end
