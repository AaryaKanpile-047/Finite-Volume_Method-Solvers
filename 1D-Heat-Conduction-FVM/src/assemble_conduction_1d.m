function [A, b, x] = assemble_conduction_1d(N, L, T1, k, q)
%ASSEMBLE_CONDUCTION_1D  Finite volume system for 1-D steady conduction with heat generation.
%   Governs  d/dx(k dT/dx) + q = 0,  T(0) = T1 (Dirichlet),  dT/dx(L) = 0 (insulated).
%   Uniform cell-centered grid of N control volumes. Equations are written per unit
%   cross-sectional area, so the area cancels.
%   Discretization:  aP*TP = aE*TE + aW*TW + b
%   A : N-by-N coefficient matrix (A(i,i) = aP, off-diagonals = -aE, -aW)
%   b : right-hand side vector
%   x : control-volume centers
    dx = L/N;
    A = zeros(N, N);
    b = q*dx*ones(N, 1);

    for i = 1:N
        aW = k/dx;  aE = k/dx;
        if i == 1                       % left boundary: fixed T1 at distance dx/2
            aW = 2*k/dx;
            b(i) = b(i) + aW*T1;
        else
            A(i, i-1) = -aW;
        end
        if i == N                       % right boundary: insulated (no east flux)
            aE = 0;
        else
            A(i, i+1) = -aE;
        end
        A(i, i) = aW + aE;
    end
    x = ((1:N) - 0.5).' * dx;
end
