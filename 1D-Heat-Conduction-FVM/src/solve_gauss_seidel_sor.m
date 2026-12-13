function [T, nIter, res] = solve_gauss_seidel_sor(A, b, T0, omega, tol, maxIter)
%SOLVE_GAUSS_SEIDEL_SOR  Gauss-Seidel iteration with over-relaxation factor omega.
%   omega = 1 gives plain Gauss-Seidel.
%   Convergence is declared when the summed absolute residual
%       R = sum_i | aP*TP - sum(aNB*TNB) - b |   <=  tol
%   res : residual history, one entry per iteration
    N = numel(b);
    T = T0(:);
    res = zeros(maxIter, 1);
    for nIter = 1:maxIter
        for i = 1:N
            sumNb = A(i, :)*T - A(i, i)*T(i);       % neighbor contribution
            Tgs   = (b(i) - sumNb)/A(i, i);         % plain Gauss-Seidel value
            T(i)  = T(i) + omega*(Tgs - T(i));      % relaxed update
        end
        res(nIter) = sum(abs(A*T - b));
        if res(nIter) <= tol
            res = res(1:nIter);
            return
        end
    end
    warning('solve_gauss_seidel_sor:noConvergence', ...
        'No convergence in %d iterations (omega = %.2f).', maxIter, omega);
end
