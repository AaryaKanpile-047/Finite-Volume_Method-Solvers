function s_next = step_backward_euler(f, jac, s, dt, tol, maxIter)
%STEP_BACKWARD_EULER  One fully implicit (backward) Euler step, solved with Newton-Raphson.
%   Solves  G(z) = z - s - dt*f(z) = 0  with Jacobian  dG/dz = I - dt*df/dz.
%   f   : @(s) -> column vector, right-hand side of ds/dt = f(s)
%   jac : @(s) -> df/ds (Jacobian of f)
    z = s + dt*f(s);                      % explicit Euler predictor as initial guess
    I = eye(numel(s));
    for it = 1:maxIter
        G = z - s - dt*f(z);
        if norm(G, inf) < tol
            s_next = z;
            return
        end
        z = z - (I - dt*jac(z)) \ G;     % Newton update
    end
    warning('step_backward_euler:noConvergence', ...
        'Newton iteration did not converge in %d iterations.', maxIter);
    s_next = z;
end
