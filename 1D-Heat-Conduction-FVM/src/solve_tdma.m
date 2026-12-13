function T = solve_tdma(A, b)
%SOLVE_TDMA  Tri-diagonal matrix algorithm (Thomas algorithm) for A*T = b.
%   Forward elimination with  T(i) = P(i)*T(i+1) + Q(i),  then back substitution.
%   A must be tri-diagonal.
    N = numel(b);
    aP = diag(A);
    aW = [0; diag(A, -1)];              % sub-diagonal (entry 1 unused)
    aE = [diag(A, 1); 0];               % super-diagonal (entry N unused)
    P = zeros(N, 1);  Q = zeros(N, 1);

    P(1) = -aE(1)/aP(1);
    Q(1) =  b(1)/aP(1);
    for i = 2:N
        d    = aP(i) + aW(i)*P(i-1);
        P(i) = -aE(i)/d;
        Q(i) = (b(i) - aW(i)*Q(i-1))/d;
    end

    T = zeros(N, 1);
    T(N) = Q(N);
    for i = N-1:-1:1
        T(i) = P(i)*T(i+1) + Q(i);
    end
end
