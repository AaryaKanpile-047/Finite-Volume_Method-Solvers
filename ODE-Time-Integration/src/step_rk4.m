function s_next = step_rk4(f, s, dt)
%STEP_RK4  One classical fourth-order Runge-Kutta step.
    k1 = f(s);
    k2 = f(s + 0.5*dt*k1);
    k3 = f(s + 0.5*dt*k2);
    k4 = f(s + dt*k3);
    s_next = s + (dt/6)*(k1 + 2*k2 + 2*k3 + k4);
end
