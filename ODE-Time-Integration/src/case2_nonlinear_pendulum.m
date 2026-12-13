%% Case 2 - Nonlinear pendulum: fully implicit Euler (Newton-Raphson) vs classical RK4
%  Governing equation:  theta'' = -(g/l) sin(theta),  theta(0) = pi/12, omega(0) = 0
%  Reference solution: ode45 with tight tolerances (no closed form for the nonlinear case).
function case2_nonlinear_pendulum()
    here = fileparts(mfilename('fullpath'));
    outDir = fullfile(here, '..', 'results');
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    g = 9.81;  l = 1;                   % m/s^2, m
    th0 = pi/12; om0 = 0;
    T = 2; dt = 0.05;
    tol = 1e-10; maxIter = 50;          % Newton settings

    f   = @(s) [s(2); -(g/l)*sin(s(1))];
    jac = @(s) [0, 1; -(g/l)*cos(s(1)), 0];
    energy = @(S) 0.5*S(2,:).^2 - (g/l)*cos(S(1,:));   % per unit m*l^2

    t = 0:dt:T;
    S_be  = integrate_fixed_step(@(s,h) step_backward_euler(f,jac,s,h,tol,maxIter), [th0; om0], t);
    S_rk4 = integrate_fixed_step(@(s,h) step_rk4(f,s,h), [th0; om0], t);
    S_ref = reference(f, [th0; om0], t);

    labels = {'Angular displacement (rad)','Angular velocity (rad/s)'};
    names  = {'q2_angle.png','q2_omega.png'};
    for i = 1:2
        figure; hold on; grid on
        plot(t, S_ref(i,:), 'Color',[0.1 0.7 0.1], 'LineWidth', 3)
        plot(t, S_be(i,:),  'r--', 'LineWidth', 1.5)
        plot(t, S_rk4(i,:), 'b-.', 'LineWidth', 1.5)
        xlabel('Time (s)'); ylabel(labels{i}); title('Nonlinear pendulum, dt = 0.05 s')
        legend('Reference (ode45)','Implicit Euler','RK4')
        exportgraphics(gcf, fullfile(outDir, names{i}), 'Resolution', 160);
    end

    figure; hold on; grid on
    plot(t, energy(S_ref)-energy(S_ref(:,1)), 'Color',[0.1 0.7 0.1], 'LineWidth', 3)
    plot(t, energy(S_be) -energy(S_be(:,1)),  'r--', 'LineWidth', 1.5)
    plot(t, energy(S_rk4)-energy(S_rk4(:,1)), 'b-.', 'LineWidth', 1.5)
    xlabel('Time (s)'); ylabel('E - E_0 (normalized)'); title('Energy drift')
    legend('Reference','Implicit Euler','RK4')
    exportgraphics(gcf, fullfile(outDir,'q2_energy.png'), 'Resolution', 160);

    % Grid-refinement study
    dts = [0.1 0.05 0.025 0.0125];
    errB = zeros(size(dts)); errR = zeros(size(dts));
    for j = 1:numel(dts)
        tj = 0:dts(j):T;
        Bj = integrate_fixed_step(@(s,h) step_backward_euler(f,jac,s,h,tol,maxIter), [th0; om0], tj);
        Rj = integrate_fixed_step(@(s,h) step_rk4(f,s,h), [th0; om0], tj);
        Sj = reference(f, [th0; om0], tj);
        errB(j) = max(abs(Bj(1,:) - Sj(1,:)));
        errR(j) = max(abs(Rj(1,:) - Sj(1,:)));
    end
    fprintf('\n  dt        BEuler err  order   RK4 err     order\n');
    for j = 1:numel(dts)
        if j == 1, pB = NaN; pR = NaN;
        else, pB = log2(errB(j-1)/errB(j)); pR = log2(errR(j-1)/errR(j)); end
        fprintf('%7.4f  %10.3e  %6.2f  %10.3e  %6.2f\n', dts(j), errB(j), pB, errR(j), pR);
    end

    figure;
    loglog(dts, errB, 'ro-', 'LineWidth', 1.5); hold on; grid on
    loglog(dts, errR, 'bs-', 'LineWidth', 1.5)
    loglog(dts, errB(1)*dts/dts(1), ':', 'Color',[0.6 0.6 0.6])
    loglog(dts, errR(1)*(dts/dts(1)).^4, '--', 'Color',[0.6 0.6 0.6])
    xlabel('dt (s)'); ylabel('max |error| (rad)'); title('Convergence study')
    legend('Implicit Euler','RK4','slope 1','slope 4', 'Location','southeast')
    exportgraphics(gcf, fullfile(outDir,'q2_convergence.png'), 'Resolution', 160);
end

function S = reference(f, s0, t)
    opts = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
    [~, Y] = ode45(@(~,s) f(s), t, s0, opts);
    S = Y.';
end
