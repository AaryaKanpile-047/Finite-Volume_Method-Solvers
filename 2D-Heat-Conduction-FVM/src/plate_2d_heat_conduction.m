function plate_2d_heat_conduction()
%PLATE_2D_HEAT_CONDUCTION  Steady 2-D conduction in a square plate, finite volume method.
%   Compares point-by-point SOR with line-by-line SOR (TDMA) and runs a grid-convergence study.
%
%   Part A: 5x5 control volumes, south edge at 100 C (symmetric case)
%           - SOR relaxation-factor sweep, line-by-line solution, symmetry check, contours
%   Part B: south edge back at 50 C, grids 5x5, 25x25, 35x35, 49x49
%           - contours, center-point temperature vs step size, observed order p and GCI
%
%   Every iterative solution is checked against a direct sparse solve and a global heat balance.
%   Figures are saved to ../results.

    here = fileparts(mfilename('fullpath'));
    outDir = fullfile(here, '..', 'results');
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    % Problem definition (square copper plate)
    P.k  = 386;                  % thermal conductivity (W/m.K)
    P.Lx = 1;  P.Ly = 1;         % plate size (m)
    P.Tw = 50 + 273.15;          % west edge (K)
    P.Tn = 100 + 273.15;         % north edge (K)
    P.qE = 1e4;                  % heat flux into the plate through the east edge (W/m^2)
    P.tol = 1e-5;                % convergence: sum of absolute residuals
    P.maxIter = 50000;
    omegaPoint = 1.2;            % point SOR factor for the grid study
    omegaLine  = 1.1;            % line SOR factor

    %% Part A: symmetric case (south edge at 100 C), 5x5 control volumes
    N = 5;  TsA = 100 + 273.15;
    cA = assemble_plate(N, P, TsA);
    T0 = (P.Tw + P.Tn)/2 * ones(N, N);

    omegas = 1.0:0.1:1.9;
    iters  = zeros(size(omegas));
    Tsol   = cell(size(omegas));
    for m = 1:numel(omegas)
        [Tsol{m}, iters(m)] = solve_point_sor(cA, T0, omegas(m), P.tol, P.maxIter);
    end
    [~, mopt] = min(iters);
    TpA = Tsol{mopt};
    [TlA, itLine] = solve_line_sor(cA, T0, omegaLine, P.tol, P.maxIter);
    TdA = solve_direct(cA);

    fprintf('\nPart A: 5x5 CVs, south edge at 100 C\n  omega   point-SOR iterations\n');
    fprintf('  %4.1f    %5d\n', [omegas; iters]);
    fprintf('Optimum omega = %.1f (%d iterations)\n', omegas(mopt), iters(mopt));
    fprintf('Line-by-line, omega = %.1f: %d iterations\n', omegaLine, itLine);
    fprintf('Max |point SOR - direct| = %.2e K, max |line SOR - direct| = %.2e K\n', ...
        max(max(abs(TpA - TdA))), max(max(abs(TlA - TdA))));
    % The plate is symmetric about the horizontal mid-line (y -> Ly - y), i.e. j -> N+1-j
    fprintf('Symmetry error about y = 0.5 m: point %.2e K, line %.2e K\n', ...
        max(max(abs(TpA - fliplr(TpA)))), max(max(abs(TlA - fliplr(TlA)))));
    fprintf('Heat balance (W/m, should be ~0): %.2e\n', heat_balance(cA, TpA, P, TsA));
    disp('Temperature (C), optimum point SOR (rows: x, columns: y):'); disp(TpA - 273.15);

    figure; hold on; grid on
    plot(omegas, iters, 'bo-', 'LineWidth', 2)
    plot(omegas(mopt), iters(mopt), 'rs', 'MarkerSize', 10, 'LineWidth', 2)
    xlabel('Relaxation factor \omega'); ylabel('Iterations to converge')
    title('Point SOR: iterations vs \omega (5x5 CVs)')
    exportgraphics(gcf, fullfile(outDir, 'plate_omega_sweep.png'), 'Resolution', 160);

    dx = cA.dx;  xc = dx/2:dx:P.Lx - dx/2;  yc = dx/2:dx:P.Ly - dx/2;
    figure;
    subplot(1, 2, 1); contourf(xc, yc, (TpA - 273.15).', 20); colorbar; axis equal tight
    xlabel('x (m)'); ylabel('y (m)'); title(sprintf('Point SOR, \\omega = %.1f', omegas(mopt)))
    subplot(1, 2, 2); contourf(xc, yc, (TlA - 273.15).', 20); colorbar; axis equal tight
    xlabel('x (m)'); ylabel('y (m)'); title(sprintf('Line-by-line, \\omega = %.1f', omegaLine))
    sgtitle('Symmetric case: temperature (C), south edge at 100 C')
    exportgraphics(gcf, fullfile(outDir, 'plate_symmetry_contour.png'), 'Resolution', 160);

    %% Part B: grid-convergence study (south edge at 50 C)
    TsB   = 50 + 273.15;
    grids = [5 25 35 49];                          % odd N: a CV is centered at (0.5, 0.5)
    nG    = numel(grids);
    hVals = zeros(1, nG);  Tc = zeros(nG, 2);  itG = zeros(nG, 2);
    figure;
    fprintf('\nPart B: grid study, south edge at 50 C\n');
    fprintf('    N   center T point (K)  center T line (K)  iter point  iter line  max|diff vs direct| (K)\n');
    for g = 1:nG
        N = grids(g);
        c = assemble_plate(N, P, TsB);
        T0 = (P.Tw + P.Tn)/2 * ones(N, N);
        [Tp, itG(g, 1)] = solve_point_sor(c, T0, omegaPoint, P.tol, P.maxIter);
        [Tl, itG(g, 2)] = solve_line_sor(c, T0, omegaLine, P.tol, P.maxIter);
        Td = solve_direct(c);
        mc = ceil(N/2);
        Tc(g, :) = [Tp(mc, mc), Tl(mc, mc)];
        hVals(g) = c.dx;
        fprintf('%5d   %14.5f   %14.5f   %9d  %9d   %.2e\n', N, Tc(g, 1), Tc(g, 2), ...
            itG(g, 1), itG(g, 2), max(max(abs([Tp - Td; Tl - Td]))));

        xg = c.dx/2:c.dx:P.Lx - c.dx/2;
        subplot(2, 2, g); contourf(xg, xg, (Tp - 273.15).', 20); colorbar; axis equal tight
        xlabel('x (m)'); ylabel('y (m)'); title(sprintf('%dx%d CVs', N, N))
    end
    sgtitle('Temperature (C), south edge at 50 C')
    exportgraphics(gcf, fullfile(outDir, 'plate_grid_contours.png'), 'Resolution', 160);

    figure; hold on; grid on
    plot(hVals, Tc(:, 1) - 273.15, 'bo-', 'LineWidth', 2)
    plot(hVals, Tc(:, 2) - 273.15, 'rs--', 'LineWidth', 1.5)
    set(gca, 'XDir', 'reverse')
    xlabel('Step size \Deltax = \Deltay (m)'); ylabel('T(0.5 m, 0.5 m) (C)')
    title('Center-point temperature vs step size')
    legend('Point SOR', 'Line-by-line', 'Location', 'best')
    exportgraphics(gcf, fullfile(outDir, 'plate_center_temperature.png'), 'Resolution', 160);

    % Order of accuracy and grid convergence index from the 25, 35 and 49 grids
    sel = find(ismember(grids, [25 35 49]));
    names = {'Point SOR', 'Line-by-line'};
    fprintf('\nObserved order and GCI (coarse 25x25, medium 35x35, fine 49x49), Fs = 1.25\n');
    for s = 1:2
        [p, gciMF, gciCM] = order_and_gci(Tc(sel, s), hVals(sel));
        fprintf('%-13s p = %.3f, GCI medium-fine = %.5f %%, GCI coarse-medium = %.5f %%\n', ...
            names{s}, p, gciMF, gciCM);
    end
end

%% ----------------------------- Local functions -----------------------------

function c = assemble_plate(N, P, Ts)
% Cell-centered FVM coefficients for steady 2-D conduction, aP*TP = sum(aNB*TNB) + b.
% Dirichlet edges (west, south, north): boundary value applied half a CV away.
% East edge: prescribed heat flux qE entering the plate.
    dx = P.Lx/N;  dy = P.Ly/N;
    DE = P.k*dy/dx;  DN = P.k*dx/dy;
    aE = DE*ones(N);  aW = DE*ones(N);  aN = DN*ones(N);  aS = DN*ones(N);
    Sp = zeros(N);  Su = zeros(N);
    aW(1, :) = 0;  Sp(1, :) = Sp(1, :) - 2*DE;  Su(1, :) = Su(1, :) + 2*DE*P.Tw;
    aE(N, :) = 0;  Su(N, :) = Su(N, :) + P.qE*dy;
    aS(:, 1) = 0;  Sp(:, 1) = Sp(:, 1) - 2*DN;  Su(:, 1) = Su(:, 1) + 2*DN*Ts;
    aN(:, N) = 0;  Sp(:, N) = Sp(:, N) - 2*DN;  Su(:, N) = Su(:, N) + 2*DN*P.Tn;
    c = struct('N', N, 'dx', dx, 'dy', dy, 'DE', DE, 'DN', DN, ...
        'aE', aE, 'aW', aW, 'aN', aN, 'aS', aS, 'aP', aE + aW + aN + aS - Sp, 'b', Su);
end

function R = residual(c, T)
% R = sum over CVs of | aP*TP - sum(aNB*TNB) - b |
    N = c.N;
    Tp = zeros(N + 2);  Tp(2:N+1, 2:N+1) = T;
    R = sum(sum(abs(c.aP.*T - c.aE.*Tp(3:N+2, 2:N+1) - c.aW.*Tp(1:N, 2:N+1) ...
                  - c.aN.*Tp(2:N+1, 3:N+2) - c.aS.*Tp(2:N+1, 1:N) - c.b)));
end

function [T, nIter] = solve_point_sor(c, T0, omega, tol, maxIter)
% Point-by-point Gauss-Seidel with over-relaxation (latest values used immediately).
    N = c.N;  T = T0;
    for nIter = 1:maxIter
        for i = 1:N
            for j = 1:N
                s = c.b(i, j);
                if i < N, s = s + c.aE(i, j)*T(i+1, j); end
                if i > 1, s = s + c.aW(i, j)*T(i-1, j); end
                if j < N, s = s + c.aN(i, j)*T(i, j+1); end
                if j > 1, s = s + c.aS(i, j)*T(i, j-1); end
                T(i, j) = T(i, j) + omega*(s/c.aP(i, j) - T(i, j));
            end
        end
        if residual(c, T) <= tol, return; end
    end
    warning('plate:noConvergence', 'Point SOR did not converge (omega = %.2f).', omega);
end

function [T, nIter] = solve_line_sor(c, T0, omega, tol, maxIter)
% Line-by-line SOR with TDMA. One iteration = a west-to-east sweep (each column solved
% implicitly in y) followed by a south-to-north sweep (each row solved implicitly in x).
    N = c.N;  T = T0;
    for nIter = 1:maxIter
        for i = 1:N
            d = c.b(i, :).';
            if i > 1, d = d + c.aW(i, :).'.*T(i-1, :).'; end
            if i < N, d = d + c.aE(i, :).'.*T(i+1, :).'; end
            x = tdma(-c.aS(i, :).', c.aP(i, :).', -c.aN(i, :).', d);
            T(i, :) = T(i, :) + omega*(x.' - T(i, :));
        end
        for j = 1:N
            d = c.b(:, j);
            if j > 1, d = d + c.aS(:, j).*T(:, j-1); end
            if j < N, d = d + c.aN(:, j).*T(:, j+1); end
            x = tdma(-c.aW(:, j), c.aP(:, j), -c.aE(:, j), d);
            T(:, j) = T(:, j) + omega*(x - T(:, j));
        end
        if residual(c, T) <= tol, return; end
    end
    warning('plate:noConvergence', 'Line SOR did not converge (omega = %.2f).', omega);
end

function x = tdma(a, b, c, d)
% Thomas algorithm: a(k)*x(k-1) + b(k)*x(k) + c(k)*x(k+1) = d(k); a(1) and c(n) unused.
    n = numel(b);
    for k = 2:n
        m = a(k)/b(k-1);
        b(k) = b(k) - m*c(k-1);
        d(k) = d(k) - m*d(k-1);
    end
    x = zeros(n, 1);
    x(n) = d(n)/b(n);
    for k = n-1:-1:1
        x(k) = (d(k) - c(k)*x(k+1))/b(k);
    end
end

function T = solve_direct(c)
% Sparse direct solve of the same system, used as the reference for the iterative solvers.
    N = c.N;  n = N*N;
    idx = @(i, j) i + (j - 1)*N;
    rows = zeros(5*n, 1);  cols = rows;  vals = rows;  m = 0;
    for j = 1:N
        for i = 1:N
            p = idx(i, j);
            m = m + 1;  rows(m) = p;  cols(m) = p;  vals(m) = c.aP(i, j);
            if i < N, m = m + 1; rows(m) = p; cols(m) = idx(i+1, j); vals(m) = -c.aE(i, j); end
            if i > 1, m = m + 1; rows(m) = p; cols(m) = idx(i-1, j); vals(m) = -c.aW(i, j); end
            if j < N, m = m + 1; rows(m) = p; cols(m) = idx(i, j+1); vals(m) = -c.aN(i, j); end
            if j > 1, m = m + 1; rows(m) = p; cols(m) = idx(i, j-1); vals(m) = -c.aS(i, j); end
        end
    end
    A = sparse(rows(1:m), cols(1:m), vals(1:m), n, n);
    T = reshape(A \ c.b(:), N, N);
end

function Q = heat_balance(c, T, P, Ts)
% Net heat entering the plate (W per m depth): Dirichlet edges + east flux. Zero at steady state.
    Q = sum(2*c.DE*(P.Tw - T(1, :))) + sum(2*c.DN*(Ts - T(:, 1))) ...
      + sum(2*c.DN*(P.Tn - T(:, end))) + P.qE*P.Ly;
end

function [p, gciMF, gciCM] = order_and_gci(phi, h)
% phi and h ordered coarse, medium, fine. Roache's observed order and GCI (Fs = 1.25).
    Fs = 1.25;
    p = log(abs((phi(1) - phi(2))/(phi(2) - phi(3))))/log(h(1)/h(2));
    gciMF = 100*Fs*abs((phi(2) - phi(3))/phi(3))/((h(2)/h(3))^p - 1);
    gciCM = 100*Fs*abs((phi(1) - phi(2))/phi(2))/((h(1)/h(2))^p - 1);
end
