%% Case 1 - Steady 1-D conduction with heat generation, solved with TDMA
%  Rod with fixed temperature at x = 0 and an insulated end at x = L.
%  Verified against the analytical solution  T(x) = T1 + (q/k)*(L*x - x^2/2).
function case1_tdma_steady_conduction()
    here = fileparts(mfilename('fullpath'));
    outDir = fullfile(here, '..', 'results');
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    % Parameters
    L  = 0.1;                 % rod length (m)
    T1 = 373;                 % fixed end temperature, 100 C (K)
    k  = 20;                  % thermal conductivity (W/m.K)
    q  = 1e6;                 % volumetric heat generation (W/m^3)
    N  = 10;                  % control volumes

    Texact = @(x) T1 + (q/k)*(L*x - x.^2/2);

    [A, b, x] = assemble_conduction_1d(N, L, T1, k, q);
    T = solve_tdma(A, b);

    fprintf('\nTDMA solution, N = %d control volumes\n', N);
    disp(table(x, T, Texact(x), T - Texact(x), ...
        'VariableNames', {'x_m', 'T_FVM_K', 'T_exact_K', 'error_K'}));
    fprintf('Max |TDMA - direct solve| = %.2e K\n', max(abs(T - A\b)));

    % Temperature profile
    xf = linspace(0, L, 200);
    figure; hold on; grid on
    plot(xf, Texact(xf), 'Color', [0.1 0.7 0.1], 'LineWidth', 3)
    plot(x, T, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5)
    xlabel('Position (m)'); ylabel('Temperature (K)')
    title('Steady conduction with heat generation (N = 10)')
    legend('Analytical', 'FVM + TDMA (CV centers)', 'Location', 'northwest')
    exportgraphics(gcf, fullfile(outDir, 'case1_temperature_profile.png'), 'Resolution', 160);

    % Grid-refinement study
    Ns  = [5 10 20 40];
    err = zeros(size(Ns));
    for j = 1:numel(Ns)
        [Aj, bj, xj] = assemble_conduction_1d(Ns(j), L, T1, k, q);
        err(j) = max(abs(solve_tdma(Aj, bj) - Texact(xj)));
    end
    fprintf('\n  N     max error (K)   order\n');
    for j = 1:numel(Ns)
        if j == 1, p = NaN; else, p = log2(err(j-1)/err(j)); end
        fprintf('%4d   %12.4e   %5.2f\n', Ns(j), err(j), p);
    end

    dxs = L./Ns;
    figure;
    loglog(dxs, err, 'bs-', 'LineWidth', 1.5); hold on; grid on
    loglog(dxs, err(1)*(dxs/dxs(1)).^2, '--', 'Color', [0.6 0.6 0.6])
    xlabel('Control volume size \Deltax (m)'); ylabel('max |error| (K)')
    title('Grid convergence')
    legend('FVM + TDMA', 'slope 2', 'Location', 'southeast')
    exportgraphics(gcf, fullfile(outDir, 'case1_grid_convergence.png'), 'Resolution', 160);
end
