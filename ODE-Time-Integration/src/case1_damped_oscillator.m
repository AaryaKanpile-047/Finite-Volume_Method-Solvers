%% Case 1 - Damped mass-spring oscillator: explicit Euler vs midpoint RK2
%  Governing equation:  m*y'' + b*y' + k*y = 0,   y(0) = 0.5 m, y'(0) = 0
%  Verified against the closed-form underdamped solution.
function case1_damped_oscillator()
    here = fileparts(mfilename('fullpath'));
    outDir = fullfile(here, '..', 'results');
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    % Parameters
    m = 0.5;  b = 0.075;  k = 1;        % kg, kg/s, N/m
    y0 = 0.5; v0 = 0;                   % m, m/s
    T = 10;   dt = 0.05;                % s

    % First-order system  s = [y; v],  ds/dt = f(s)
    f = @(s) [s(2); -(b/m)*s(2) - (k/m)*s(1)];

    t = 0:dt:T;
    S_euler = integrate_fixed_step(@(s,h) step_euler(f,s,h), [y0; v0], t);
    S_rk2   = integrate_fixed_step(@(s,h) step_rk2(f,s,h),   [y0; v0], t);
    [y_ex, v_ex] = exact_solution(t, m, b, k, y0);

    % Displacement
    figure; hold on; grid on
    plot(t, y_ex, 'Color',[0.1 0.7 0.1], 'LineWidth', 3)
    plot(t, S_euler(1,:), 'r--', 'LineWidth', 1.5)
    plot(t, S_rk2(1,:),   'b-.', 'LineWidth', 1.5)
    xlabel('Time (s)'); ylabel('Displacement (m)')
    title('Damped oscillator: displacement, dt = 0.05 s')
    legend('Exact','Explicit Euler','RK2 (midpoint)')
    exportgraphics(gcf, fullfile(outDir,'q1_displacement.png'), 'Resolution', 160);

    % Velocity
    figure; hold on; grid on
    plot(t, v_ex, 'Color',[0.1 0.7 0.1], 'LineWidth', 3)
    plot(t, S_euler(2,:), 'r--', 'LineWidth', 1.5)
    plot(t, S_rk2(2,:),   'b-.', 'LineWidth', 1.5)
    xlabel('Time (s)'); ylabel('Velocity (m/s)')
    title('Damped oscillator: velocity, dt = 0.05 s')
    legend('Exact','Explicit Euler','RK2 (midpoint)')
    exportgraphics(gcf, fullfile(outDir,'q1_velocity.png'), 'Resolution', 160);

    % Error history
    figure; grid on
    semilogy(t(2:end), abs(S_euler(1,2:end) - y_ex(2:end)), 'r', 'LineWidth', 1.5); hold on
    semilogy(t(2:end), abs(S_rk2(1,2:end)   - y_ex(2:end)), 'b', 'LineWidth', 1.5)
    xlabel('Time (s)'); ylabel('|error| (m)'); grid on
    title('Displacement error vs exact solution')
    legend('Explicit Euler','RK2 (midpoint)')
    exportgraphics(gcf, fullfile(outDir,'q1_error.png'), 'Resolution', 160);

    % Grid-refinement (convergence) study
    dts = [0.1 0.05 0.025 0.0125];
    errE = zeros(size(dts)); errR = zeros(size(dts));
    for j = 1:numel(dts)
        tj = 0:dts(j):T;
        Ej = integrate_fixed_step(@(s,h) step_euler(f,s,h), [y0; v0], tj);
        Rj = integrate_fixed_step(@(s,h) step_rk2(f,s,h),   [y0; v0], tj);
        yj = exact_solution(tj, m, b, k, y0);
        errE(j) = max(abs(Ej(1,:) - yj));
        errR(j) = max(abs(Rj(1,:) - yj));
    end
    fprintf('\n  dt        Euler err   order   RK2 err     order\n');
    for j = 1:numel(dts)
        if j == 1, pE = NaN; pR = NaN;
        else, pE = log2(errE(j-1)/errE(j)); pR = log2(errR(j-1)/errR(j)); end
        fprintf('%7.4f  %10.3e  %6.2f  %10.3e  %6.2f\n', dts(j), errE(j), pE, errR(j), pR);
    end

    figure;
    loglog(dts, errE, 'ro-', 'LineWidth', 1.5); hold on; grid on
    loglog(dts, errR, 'bs-', 'LineWidth', 1.5)
    loglog(dts, errE(1)*dts/dts(1), ':', 'Color',[0.6 0.6 0.6])
    loglog(dts, errR(1)*(dts/dts(1)).^2, '--', 'Color',[0.6 0.6 0.6])
    xlabel('dt (s)'); ylabel('max |error| (m)'); title('Convergence study')
    legend('Explicit Euler','RK2 (midpoint)','slope 1','slope 2', 'Location','southeast')
    exportgraphics(gcf, fullfile(outDir,'q1_convergence.png'), 'Resolution', 160);
end

function [y, v] = exact_solution(t, m, b, k, y0)
% Closed-form underdamped response with v(0) = 0.
    a  = b/(2*m);
    wd = sqrt(k/m - a^2);
    c  = y0*a/wd;
    y = exp(-a*t).*(y0*cos(wd*t) + c*sin(wd*t));
    v = exp(-a*t).*(-a*(y0*cos(wd*t) + c*sin(wd*t)) + wd*(-y0*sin(wd*t) + c*cos(wd*t)));
end
