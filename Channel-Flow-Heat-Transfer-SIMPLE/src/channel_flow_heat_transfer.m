function channel_flow_heat_transfer()
%CHANNEL_FLOW_HEAT_TRANSFER  Laminar developing flow and heat transfer between parallel plates (Re = 200).
%   Finite volume method on a staggered grid with the SIMPLE algorithm and power-law
%   differencing. Velocity, pressure and temperature are solved on five grids and compared
%   with the fully developed analytical values:
%       - maximum exit velocity  Umax/Uin -> 1.5
%       - Nusselt number         Nu_fd    -> 7.5407   (constant wall temperature, Dh = 2H)
%       - Fanning friction factor f_fd    -> 12/Re_H = 24/Re_Dh
%   The pressure-correction equation is solved with line-by-line TDMA (alternating columns,
%   implicit in y), which suits the strongly stretched cells and converges in far fewer
%   outer iterations than point Gauss-Seidel.
%
%   Figures are saved to ../results.

    here = fileparts(mfilename('fullpath'));
    outDir = fullfile(here, '..', 'results');
    if ~exist(outDir, 'dir'), mkdir(outDir); end
    info = dir(outDir);  outDir = info(1).folder;
    fprintf('Figures will be saved to: %s\n', outDir);

    %% Geometry, fluid and numerical settings
    S.H = 0.02;  S.L = 2.0;                  % channel height and length (m)
    S.Tin = 27;  S.Tw = 100;                 % inlet and wall temperatures (C)
    S.rho = 997;  S.k = 0.563;  S.mu = 8.71e-4;  S.Cp = 4179;
    S.Re = 200;                              % Reynolds number
    S.ReLength = S.H;                        % length scale in Re (H here; use 2*H for Dh)
    nu = S.mu/S.rho;
    S.U0 = S.Re*nu/S.ReLength;               % inlet velocity (m/s)
    S.wu = 0.3;  S.wv = 0.3;  S.wp = 0.7;    % under-relaxation factors
    S.tol = 1e-6;                            % Ru, Rv, Rp, RT
    S.maxIter = 100000;
    S.ppSweeps = 30;  S.ppRelTol = 1e-3;     % pressure-correction line sweeps and early exit
    Pr = S.mu*S.Cp/S.k;
    fExact = 12*nu/(S.U0*S.H);               % fully developed Fanning f (= 12/Re_H = 24/Re_Dh)
    NuExact = 7.5407;
    fprintf('Re = %d, U0 = %.6f m/s, Pr = %.4f, f_exact = %.5f\n', S.Re, S.U0, Pr, fExact);

    grids = [10 5; 20 10; 60 20; 120 40; 160 80];
    nG = size(grids, 1);
    R = cell(nG, 1);

    %% Solve on every grid
    for g = 1:nG
        NX = grids(g, 1);  NY = grids(g, 2);
        fprintf('\n=== Grid %d x %d ===\n', NX, NY);
        tic;
        R{g} = solve_channel(NX, NY, S);
        R{g}.time = toc;
        fprintf('Time %.1f s\n', R{g}.time);

        if NX == 10 && NY == 5
            fprintf('\nSymmetry check (10x5): U-velocity and temperature at cell centers\n');
            print_table('U-velocity (m/s)', R{g}.U_cc);
            print_table('Temperature (C)', R{g}.T_int);
            aU = abs(R{g}.U_cc(:, 1:2) - R{g}.U_cc(:, 5:-1:4));
            aT = abs(R{g}.T_int(:, 1:2) - R{g}.T_int(:, 5:-1:4));
            fprintf('Max asymmetry: U %.2e m/s, T %.2e C\n', max(aU(:)), max(aT(:)));
        end
    end

    %% Summary and comparison with analytical values
    fprintf('\n  grid        iterations  time (s)  Umax/Uin   Nu_fd    f_fd     Q_wall/Q_fluid\n');
    for g = 1:nG
        r = R{g};  idx = round(0.9*r.NX):r.NX;
        r.UmaxN = max(r.U_cc(r.NX, :))/S.U0;
        r.Nufd = mean(r.Nu_x(idx));
        r.ffd  = mean(r.f_x(idx));
        R{g} = r;
        fprintf('%4dx%-4d  %9d  %8.1f  %8.4f  %7.4f  %7.5f  %8.5f\n', r.NX, r.NY, r.iter, r.time, ...
            r.UmaxN, r.Nufd, r.ffd, r.heatBalance);
    end
    fprintf('Analytical: Umax/Uin = 1.5, Nu = %.4f, f = %.5f\n', NuExact, fExact);

    %% Figures
    col = lines(nG);
    gold = [1 0.75 0];

    figure; r = R{end};
    semilogy(r.hist(:, 1), 'LineWidth', 1.5); hold on
    semilogy(r.hist(:, 2), 'LineWidth', 1.5); semilogy(r.hist(:, 3), 'LineWidth', 1.5); semilogy(r.hist(:, 4), 'LineWidth', 1.5)
    yline(S.tol, '--', 'Color', gold, 'LineWidth', 1.5);
    grid on; xlabel('Iteration'); ylabel('Residual'); legend('R_u', 'R_v', 'R_p', 'R_T', 'tolerance')
    title(sprintf('Convergence history (%dx%d)', r.NX, r.NY))
    save_figure(gcf, fullfile(outDir, 'channel_convergence_history.png'));

    figure; hold on; grid on; box on
    for g = 1:nG
        r = R{g};
        plot(r.U_cc(r.NX, :)/S.U0, r.yp/S.H, 'Color', col(g, :), 'LineWidth', 1.5, ...
            'DisplayName', sprintf('%dx%d (U_{max}/U_{in} = %.3f)', r.NX, r.NY, r.UmaxN));
    end
    xline(1.5, '--', 'Color', gold, 'LineWidth', 1.5, 'DisplayName', 'U_{max}/U_{in} = 1.5');
    xlabel('U / U_{in}'); ylabel('y / H'); xlim([0 1.6]); legend('Location', 'best')
    title('Normalized velocity at the channel exit')
    save_figure(gcf, fullfile(outDir, 'channel_exit_velocity.png'));

    figure; hold on; grid on; box on
    for g = 2:nG
        r = R{g};
        theta = (S.Tw - r.T_int(r.NX, :))/(S.Tw - r.Tbulk(r.NX));
        plot(theta, r.yp/S.H, 'Color', col(g, :), 'LineWidth', 1.5, 'DisplayName', sprintf('%dx%d', r.NX, r.NY));
    end
    xlabel('(T_w - T) / (T_w - T_{bulk})'); ylabel('y / H'); legend('Location', 'best')
    title('Nondimensional temperature at x = 2 m')
    save_figure(gcf, fullfile(outDir, 'channel_exit_temperature.png'));

    r = R{end};
    figure; hold on; grid on; box on
    plot(r.xp, r.Tbulk, 'Color', col(1, :), 'LineWidth', 2)
    plot([0 S.L], [S.Tw S.Tw], '--', 'Color', col(2, :), 'LineWidth', 2)
    xlabel('x (m)'); ylabel('Temperature (C)'); legend('T_{bulk}(x)', 'T_w', 'Location', 'southeast')
    title(sprintf('Bulk and wall temperature (%dx%d)', r.NX, r.NY))
    save_figure(gcf, fullfile(outDir, 'channel_bulk_temperature.png'));

    figure; hold on; grid on; box on
    plot(r.xp, r.Nu_x, 'Color', col(1, :), 'LineWidth', 2)
    yline(NuExact, '--', 'Color', gold, 'LineWidth', 1.5);
    xlabel('x (m)'); ylabel('Nu_x'); legend('Nu_x (FVM)', sprintf('Nu_{exact} = %.4f', NuExact), 'Location', 'best')
    title(sprintf('Local Nusselt number (%dx%d)', r.NX, r.NY))
    save_figure(gcf, fullfile(outDir, 'channel_nusselt.png'));

    figure; hold on; grid on; box on
    plot(r.xp, r.f_x, 'Color', col(1, :), 'LineWidth', 2)
    yline(fExact, '--', 'Color', gold, 'LineWidth', 1.5);
    ylim([0 3*fExact]); xlabel('x (m)'); ylabel('Fanning friction factor f')
    legend('f(x) FVM', sprintf('f_{exact} = %.4f', fExact), 'Location', 'best')
    title(sprintf('Fanning friction factor (%dx%d)', r.NX, r.NY))
    save_figure(gcf, fullfile(outDir, 'channel_friction_factor.png'));
end

%% ----------------------------- Local functions -----------------------------

function R = solve_channel(NX, NY, S)
% SIMPLE iteration on a staggered grid with ghost cells.
%   P, T : (NX+2)x(NY+2), interior cells i = 2..NX+1, j = 2..NY+1
%   U    : (NX+1)x(NY+2), faces i = 1..NX+1, rows j = 2..NY+1 interior, j = 1 and NY+2 ghost
%   V    : (NX+2)x(NY+1), faces j = 1..NY+1, columns i = 2..NX+1 interior
    rho = S.rho;  mu = S.mu;  k = S.k;  Cp = S.Cp;  U0 = S.U0;
    dx = S.L/NX;  dy = S.H/NY;
    wu = S.wu;  wv = S.wv;  wp = S.wp;

    P = zeros(NX+2, NY+2);
    U = U0*ones(NX+1, NY+2);  U(:, 1) = -U(:, 2);  U(:, NY+2) = -U(:, NY+1);
    V = zeros(NX+2, NY+1);
    T = S.Tin*ones(NX+2, NY+2);  T(:, 1) = 2*S.Tw - T(:, 2);  T(:, NY+2) = 2*S.Tw - T(:, NY+1);
    dU = zeros(NX+1, NY+2);  dV = zeros(NX+2, NY+1);

    hist = zeros(S.maxIter, 4);
    refScale = rho*U0*S.H*S.L;               % floor for the Ru and Rv normalization
    iter = 0;  converged = false;

    while ~converged && iter < S.maxIter
        iter = iter + 1;

        %% U-momentum (one point Gauss-Seidel sweep)
        U_old = U;
        aP_U = zeros(NX+1, NY+2);  aE_U = aP_U;  aW_U = aP_U;  aN_U = aP_U;  aS_U = aP_U;  bU = aP_U;
        for i = 2:NX
            for j = 2:NY+1
                Fe = rho*0.5*(U(i, j) + U(i+1, j))*dy;      Fw = rho*0.5*(U(i-1, j) + U(i, j))*dy;
                Fn = rho*0.5*(V(i, j) + V(i+1, j))*dx;      Fs = rho*0.5*(V(i, j-1) + V(i+1, j-1))*dx;
                De = mu*dy/dx;  Dn = mu*dx/dy;
                aE = De*powerlaw_A(Fe/De) + max(-Fe, 0);    aW = De*powerlaw_A(Fw/De) + max(Fw, 0);
                aN = Dn*powerlaw_A(Fn/Dn) + max(-Fn, 0);    aS = Dn*powerlaw_A(Fs/Dn) + max(Fs, 0);
                aP0 = (aE + aW + aN + aS + (Fe - Fw + Fn - Fs))/wu;
                dU(i, j) = dy/aP0;
                bf = (P(i, j) - P(i+1, j))*dy + (1 - wu)*aP0*U_old(i, j);
                aP_U(i, j) = aP0;  aE_U(i, j) = aE;  aW_U(i, j) = aW;  aN_U(i, j) = aN;  aS_U(i, j) = aS;  bU(i, j) = bf;
                U(i, j) = (aE*U(i+1, j) + aW*U(i-1, j) + aN*U(i, j+1) + aS*U(i, j-1) + bf)/aP0;
            end
        end
        U(1, 2:NY+1) = U0;                                  % inlet
        U(NX+1, 2:NY+1) = U(NX, 2:NY+1);                    % outlet, zero gradient
        U(:, 1) = -U(:, 2);  U(:, NY+2) = -U(:, NY+1);      % no-slip ghost cells
        U(NX+1, 2:NY+1) = U(NX+1, 2:NY+1)*(rho*U0*S.H)/(rho*sum(U(NX+1, 2:NY+1))*dy);   % global mass correction

        %% V-momentum (one point Gauss-Seidel sweep)
        V_old = V;
        aP_V = zeros(NX+2, NY+1);  aE_V = aP_V;  aW_V = aP_V;  aN_V = aP_V;  aS_V = aP_V;  bV = aP_V;
        for i = 2:NX+1
            for j = 2:NY
                Fe = rho*0.5*(U(i, j) + U(i, j+1))*dy;      Fw = rho*0.5*(U(i-1, j) + U(i-1, j+1))*dy;
                Fn = rho*0.5*(V(i, j) + V(i, j+1))*dx;      Fs = rho*0.5*(V(i, j-1) + V(i, j))*dx;
                De = mu*dy/dx;  Dn = mu*dx/dy;
                aE = De*powerlaw_A(Fe/De) + max(-Fe, 0);    aW = De*powerlaw_A(Fw/De) + max(Fw, 0);
                aN = Dn*powerlaw_A(Fn/Dn) + max(-Fn, 0);    aS = Dn*powerlaw_A(Fs/Dn) + max(Fs, 0);
                aP0 = (aE + aW + aN + aS + (Fe - Fw + Fn - Fs))/wv;
                dV(i, j) = dx/aP0;
                bf = (P(i, j) - P(i, j+1))*dx + (1 - wv)*aP0*V_old(i, j);
                aP_V(i, j) = aP0;  aE_V(i, j) = aE;  aW_V(i, j) = aW;  aN_V(i, j) = aN;  aS_V(i, j) = aS;  bV(i, j) = bf;
                V(i, j) = (aE*V(i+1, j) + aW*V(i-1, j) + aN*V(i, j+1) + aS*V(i, j-1) + bf)/aP0;
            end
        end
        V(:, 1) = 0;  V(:, NY+1) = 0;
        V(1, :) = V(2, :);  V(NX+2, :) = V(NX+1, :);

        %% Pressure correction: line-by-line TDMA (alternating columns, implicit in y)
        I = 2:NX+1;  J = 2:NY+1;
        aE_P = zeros(NX+2, NY+2);  aW_P = aE_P;  aN_P = aE_P;  aS_P = aE_P;  b_P = aE_P;
        aE_P(I, J) = rho*dU(I, J)*dy;      aW_P(I, J) = rho*dU(I-1, J)*dy;
        aN_P(I, J) = rho*dV(I, J)*dx;      aS_P(I, J) = rho*dV(I, J-1)*dx;
        aP_P = aE_P + aW_P + aN_P + aS_P;
        b_P(I, J) = -(rho*(U(I, J) - U(I-1, J))*dy + rho*(V(I, J) - V(I, J-1))*dx);

        Pp = zeros(NX+2, NY+2);              % columns 1 and NX+2 stay zero (pressure datum)
        for sw = 1:S.ppSweeps
            PpOld = Pp(I, J);
            for i = I
                d = b_P(i, J) + aE_P(i, J).*Pp(i+1, J) + aW_P(i, J).*Pp(i-1, J);
                Pp(i, J) = tdma(aS_P(i, J).', aP_P(i, J).', aN_P(i, J).', d.').';
            end
            change = max(max(abs(Pp(I, J) - PpOld)));
            if change <= S.ppRelTol*max(max(abs(Pp(I, J)))) || change < 1e-14, break; end
        end

        %% Corrections
        for i = 2:NX
            U(i, 2:NY+1) = U(i, 2:NY+1) + dU(i, 2:NY+1).*(Pp(i, 2:NY+1) - Pp(i+1, 2:NY+1));
        end
        for i = 2:NX+1
            V(i, 2:NY) = V(i, 2:NY) + dV(i, 2:NY).*(Pp(i, 2:NY) - Pp(i, 3:NY+1));
        end
        P(I, J) = P(I, J) + wp*Pp(I, J);
        P(NX+2, :) = P(NX+1, :);  P(1, :) = P(2, :);
        U(:, 1) = -U(:, 2);  U(:, NY+2) = -U(:, NY+1);

        %% Temperature (one point Gauss-Seidel sweep); coefficients stored for the residual
        aP_T = zeros(NX+2, NY+2);  aE_T = aP_T;  aW_T = aP_T;  aN_T = aP_T;  aS_T = aP_T;
        for i = 2:NX+1
            for j = 2:NY+1
                Fe = rho*Cp*U(i, j)*dy;     Fw = rho*Cp*U(i-1, j)*dy;
                Fn = rho*Cp*V(i, j)*dx;     Fs = rho*Cp*V(i, j-1)*dx;
                De = k*dy/dx;  Dn = k*dx/dy;
                aE = De*powerlaw_A(Fe/De) + max(-Fe, 0);    aW = De*powerlaw_A(Fw/De) + max(Fw, 0);
                aN = Dn*powerlaw_A(Fn/Dn) + max(-Fn, 0);    aS = Dn*powerlaw_A(Fs/Dn) + max(Fs, 0);
                aP = aE + aW + aN + aS + (Fe - Fw + Fn - Fs);
                aP_T(i, j) = aP;  aE_T(i, j) = aE;  aW_T(i, j) = aW;  aN_T(i, j) = aN;  aS_T(i, j) = aS;
                T(i, j) = (aE*T(i+1, j) + aW*T(i-1, j) + aN*T(i, j+1) + aS*T(i, j-1))/aP;
            end
        end
        T(1, 2:NY+1) = S.Tin;  T(NX+2, 2:NY+1) = T(NX+1, 2:NY+1);
        T(:, 1) = 2*S.Tw - T(:, 2);  T(:, NY+2) = 2*S.Tw - T(:, NY+1);

        %% Residuals (stored coefficients, so they test the equations that were solved)
        Iu = 2:NX;  Ju = 2:NY+1;
        resU = aP_U(Iu, Ju).*U(Iu, Ju) - aE_U(Iu, Ju).*U(Iu+1, Ju) - aW_U(Iu, Ju).*U(Iu-1, Ju) ...
             - aN_U(Iu, Ju).*U(Iu, Ju+1) - aS_U(Iu, Ju).*U(Iu, Ju-1) - bU(Iu, Ju);
        Ru = sum(sum(abs(resU)))/max(sum(sum(aP_U(Iu, Ju).*abs(U(Iu, Ju)))), refScale);

        Jv = 2:NY;
        resV = aP_V(I, Jv).*V(I, Jv) - aE_V(I, Jv).*V(I+1, Jv) - aW_V(I, Jv).*V(I-1, Jv) ...
             - aN_V(I, Jv).*V(I, Jv+1) - aS_V(I, Jv).*V(I, Jv-1) - bV(I, Jv);
        Rv = sum(sum(abs(resV)))/max(sum(sum(aP_V(I, Jv).*abs(V(I, Jv)))), refScale);

        Rp = sum(sum(abs(rho*(U(I, J) - U(I-1, J))*dy + rho*(V(I, J) - V(I, J-1))*dx)))/(rho*U0*S.L);

        resT = aP_T(I, J).*T(I, J) - (aE_T(I, J).*T(I+1, J) + aW_T(I, J).*T(I-1, J) ...
             + aN_T(I, J).*T(I, J+1) + aS_T(I, J).*T(I, J-1));
        RT = sum(sum(abs(resT)))/(sum(sum(aP_T(I, J).*abs(T(I, J)))) + 1e-30);

        hist(iter, :) = [Ru Rv Rp RT];
        if mod(iter, 500) == 0
            fprintf('  iter %6d: Ru = %.2e  Rv = %.2e  Rp = %.2e  RT = %.2e\n', iter, Ru, Rv, Rp, RT);
        end
        converged = all([Ru Rv Rp RT] < S.tol);
    end
    if converged
        fprintf('  Converged at iteration %d\n', iter);
    else
        fprintf('  WARNING: not converged after %d iterations\n', iter);
    end

    %% Post-processing
    R.NX = NX;  R.NY = NY;  R.iter = iter;  R.converged = converged;  R.hist = hist(1:iter, :);
    R.xp = ((1:NX) - 0.5)*dx;  R.yp = ((1:NY) - 0.5)*dy;
    R.U_cc = 0.5*(U(1:NX, 2:NY+1) + U(2:NX+1, 2:NY+1));
    R.V_cc = 0.5*(V(2:NX+1, 1:NY) + V(2:NX+1, 2:NY+1));
    R.T_int = T(2:NX+1, 2:NY+1);
    R.P_int = P(2:NX+1, 2:NY+1);
    R.Tbulk = (sum(R.U_cc.*R.T_int, 2)./sum(R.U_cc, 2)).';
    dTs = (R.T_int(:, 1) - S.Tw)/(dy/2);  dTn = (S.Tw - R.T_int(:, NY))/(dy/2);
    qw = k*0.5*(abs(dTs) + abs(dTn));                                  % wall heat flux (W/m^2)
    R.Nu_x = (qw.'./(abs(S.Tw - R.Tbulk) + 1e-30))*2*S.H/k;           % Nu based on Dh = 2H
    ub = sum(R.U_cc, 2)*dy/S.H;
    tauw = 0.5*(mu*R.U_cc(:, 1)/(dy/2) + mu*R.U_cc(:, NY)/(dy/2));
    R.f_x = (tauw./(0.5*rho*ub.^2)).';
    Qwall = 2*sum(qw)*dx;  Qfluid = rho*U0*S.H*Cp*(R.Tbulk(NX) - S.Tin);
    R.heatBalance = Qwall/Qfluid;
end

function x = tdma(a, b, c, d)
% Thomas algorithm for  b(k)*x(k) = a(k)*x(k-1) + c(k)*x(k+1) + d(k)  (a, c positive coefficients).
    n = numel(b);
    a(1) = 0;  c(n) = 0;
    cp = zeros(n, 1);  dp = zeros(n, 1);  x = zeros(n, 1);
    cp(1) = c(1)/b(1);  dp(1) = d(1)/b(1);
    for k = 2:n
        den = b(k) - a(k)*cp(k-1);
        cp(k) = c(k)/den;
        dp(k) = (d(k) + a(k)*dp(k-1))/den;
    end
    x(n) = dp(n);
    for k = n-1:-1:1
        x(k) = dp(k) + cp(k)*x(k+1);
    end
end

function A = powerlaw_A(Pe)
% Power-law scheme: A(Pe) = max(0, (1 - 0.1|Pe|)^5)
    A = max(0, (1 - 0.1*abs(Pe))^5);
end

function print_table(name, F)
% Print a cell-centered field with 5 decimals; rows are y levels (top row first), columns are x.
    [NX, NY] = size(F);
    fprintf('\n%s\n      ', name);
    fprintf('   i=%-7d', 1:NX);  fprintf('\n');
    for j = NY:-1:1
        fprintf('j=%d   ', j);
        fprintf('%11.5f ', F(:, j));  fprintf('\n');
    end
end

function save_figure(fig, file)
% Hide the axes toolbars so they do not appear in the exported image.
    for ax = findall(fig, 'Type', 'axes')'
        try, ax.Toolbar.Visible = 'off'; catch, end
    end
    exportgraphics(fig, file, 'Resolution', 160);
    fprintf('Saved %s\n', file);
end
