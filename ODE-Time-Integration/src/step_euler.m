function s_next = step_euler(f, s, dt)
%STEP_EULER  One explicit (forward) Euler step.  First-order accurate.
%   s_next = s + dt*f(s)
    s_next = s + dt*f(s);
end
