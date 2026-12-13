%% Case 2 - Gauss-Seidel with over-relaxation on the same conduction problem
%  Sweeps the relaxation factor to find the value that minimizes iterations, and compares
%  it with the theoretical optimum  w_opt = 2/(1 + sqrt(1 - rho_J^2)),
%  where rho_J is the spectral radius of the Jacobi iteration matrix.
function case2_gauss_seidel_sor()
    here = fileparts(mfilename('fullpath'));
    outDir = fullfile(here, '..', 'results');
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    % Parameters
    L = 0.1;  T1 = 373;  k = 20;  q = 1e6;  N = 10;
    tol = 1e-5;  maxIter = 5000;
    omegas = 1.00:0.05:1.95;

    [A, b, x] = assemble_conduction_1d(N, L, T1, k, q);
    T0 = T1*ones(N, 1);                       % initial guess

    nIter = zeros(size(omegas));
    hist  = cell(size(omegas));
    Tsol  = cell(size(omegas));
    for j = 1:numel(omegas)
        [Tsol{j}, nIter(j), hist{j}] = solve_gauss_seidel_sor(A, b, T0, omegas(j), tol, maxIter);
    end

    [minIter, jopt] = min(nIter);
    wOpt = omegas(jopt);

    Jmat  = eye(N) - diag(diag(A)) \ A;       % Jacobi iteration matrix
    rhoJ  = max(abs(eig(Jmat)));
    wTheo = 2/(1 + sqrt(1 - rhoJ^2));

    fprintf('\n  omega   iterations\n');
    fprintf('  %5.2f   %5d\n', [omegas; nIter]);
    fprintf('\nOptimum omega in sweep = %.2f (%d iterations)\n', wOpt, minIter);
    fprintf('Theoretical optimum    = %.3f (rho_Jacobi = %.4f)\n', wTheo, rhoJ);
    fprintf('Max |SOR - TDMA| at optimum = %.2e K\n', max(abs(Tsol{jopt} - solve_tdma(A, b))));
    disp('Temperature (K) at the optimum omega:'); disp(Tsol{jopt});

    % Iterations vs relaxation factor
    figure; hold on; grid on
    plot(omegas, nIter, 'bo-', 'LineWidth', 2)
    xline(wTheo, '--', sprintf('theory %.3f', wTheo), 'Color', [0.1 0.7 0.1], 'LineWidth', 1.5);
    xlabel('Relaxation factor \omega'); ylabel('Iterations to converge')
    title('Iterations to convergence vs \omega')
    exportgraphics(gcf, fullfile(outDir, 'case2_iterations_vs_omega.png'), 'Resolution', 160);

    % Residual history for selected values
    sel = [1.00 1.20 1.50 1.75 1.95];
    figure; hold on; grid on
    cols = lines(numel(sel));
    for s = 1:numel(sel)
        j = find(abs(omegas - sel(s)) < 1e-9);
        plot(1:numel(hist{j}), log10(hist{j}), 'Color', cols(s, :), 'LineWidth', 1.8, ...
            'DisplayName', sprintf('\\omega = %.2f', sel(s)));
    end
    xlabel('Iteration'); ylabel('log_{10}(R)')
    title('Residual history'); legend('Location', 'northeast')
    exportgraphics(gcf, fullfile(outDir, 'case2_residual_history.png'), 'Resolution', 160);
end
