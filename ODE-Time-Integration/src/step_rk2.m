function s_next = step_rk2(f, s, dt)
%STEP_RK2  One explicit midpoint Runge-Kutta step.  Second-order accurate.
    k1 = f(s);
    k2 = f(s + 0.5*dt*k1);
    s_next = s + dt*k2;
end
