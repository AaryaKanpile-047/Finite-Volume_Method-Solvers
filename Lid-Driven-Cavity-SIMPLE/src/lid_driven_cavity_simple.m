function lid_driven_cavity_simple()
%LID_DRIVEN_CAVITY_SIMPLE  Steady laminar flow in a lid-driven square cavity (Re = 100).
%   Finite volume method on a staggered grid with the SIMPLE algorithm, power-law
%   differencing and line-by-line TDMA as the inner solver.
%
%   For each grid in S.grids the script
%     - solves the flow with only the top lid moving at U_T,
%     - extracts the centerline profiles U*(y*) at x* = 0.5 and V*(x*) at y* = 0.5,
%     - compares them with the benchmark of Ghia, Ghia and Shin (1982).
%   The center-point velocities of the three finest grids give the observed order of
%   accuracy p and the Grid Convergence Index (GCI).
%
%   Figures are saved to ../results. The 256x256 grid takes a long time; remove it from
%   S.grids for a quick run (p and GCI then use the three finest remaining grids).

    here = fileparts(mfilename('fullpath'));
    outDir = fullfile(here, '..', 'results');
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    % Fluid, geometry and numerical settings
    S.rho = 998.3;                 % water at 20 C (kg/m^3)
    S.mu  = 1.002e-3;              % dynamic viscosity (N.s/m^2)
    S.L   = 1;                     % cavity side (m)
    S.Re  = 100;
    S.UT  = S.Re*S.mu/(S.rho*S.L); % lid speed from Re = rho*U_T*L/mu (m/s)
    S.grids = [8 16 32 64 128 256];% pressure control volumes per direction (even numbers)
    S.wu = 0.6;  S.wv = 0.6;  S.wp = 0.8;   % under-relaxation factors
    S.tolUV = 1e-6;  S.tolP = 1e-5;         % convergence: Ru, Rv < tolUV and Rp < tolP
    S.maxIter = 50000;
    S.maxInner = 50;  S.maxInnerP = 500;    % max line-by-line sweeps (momentum, pressure)
    S.tolInner = 1e-10;
    fieldGrid = 64;                         % grid used for the contour plot

    [yG, uG, xG, vG] = ghia_re100();
    nG = numel(S.grids);
    prof = cell(nG, 1);
    Uc = zeros(nG, 1);  Vc = zeros(nG, 1);  nIter = zeros(nG, 1);
    fprintf('Lid-driven cavity, Re = %d, U_T = %.8f m/s\n', S.Re, S.UT);

    for g = 1:nG
        N = S.grids(g);
        fprintf('\n--- %d x %d control volumes ---\n', N, N);
        tic;
        [u, v, P, nIter(g)] = solve_cavity(N, S);
        fprintf('Solved in %.1f s\n', toc);

        h = N/2;                                   % x = 0.5 and y = 0.5 fall on faces
        xc = ((1:N).' - 0.5)/N*S.L;
        prof{g}.y = xc;   prof{g}.U = u(h+1, 2:N+1).'/S.UT;     % U* along x* = 0.5
        prof{g}.x = xc;   prof{g}.V = v(2:N+1, h+1)/S.UT;       % V* along y* = 0.5
        Uc(g) = 0.5*(u(h+1, h+1) + u(h+1, h+2))/S.UT;           % U* at (0.5, 0.5)
        Vc(g) = 0.5*(v(h+1, h+1) + v(h+2, h+1))/S.UT;           % V* at (0.5, 0.5)

        if N == fieldGrid || (g == nG && ~ismember(fieldGrid, S.grids))
            fld.u = u;  fld.v = v;  fld.P = P;  fld.N = N;
        end
    end

    %% Verification against Ghia et al. (1982)
    fprintf('\nCenterline error against Ghia et al. (RMS, in units of U_T)\n');
    fprintf('  grid    U*(0.5,y*)   V*(x*,0.5)\n');
    for g = 1:nG
        eu = interp1([0; prof{g}.y; 1], [0; prof{g}.U; 1], yG) - uG;
        ev = interp1([0; prof{g}.x; 1], [0; prof{g}.V; 0], xG) - vG;
        fprintf('%5d    %9.5f    %9.5f\n', S.grids(g), sqrt(mean(eu.^2)), sqrt(mean(ev.^2)));
    end

    %% Center-point values, order of accuracy and GCI (three finest grids)
    fprintf('\n  grid   iterations   U*(0.5,0.5)    V*(0.5,0.5)\n');
    for g = 1:nG
        fprintf('%5d   %9d   %12.6f   %12.6f\n', S.grids(g), nIter(g), Uc(g), Vc(g));
    end
    fprintf('Ghia et al. (129x129):         %12.6f   %12.6f\n', -0.20581, 0.05454);
    if nG >= 3
        r = 2;  Fs = 1.25;
        [pU, gU21, gU32] = order_and_gci(Uc(end-2:end), r, Fs);
        [pV, gV21, gV32] = order_and_gci(Vc(end-2:end), r, Fs);
        fprintf('\nUsing grids %d, %d, %d (coarse, medium, fine):\n', S.grids(end-2:end));
        fprintf('U*: p = %.3f, GCI fine-medium = %.4f %%, GCI medium-coarse = %.4f %%\n', pU, gU21, gU32);
        fprintf('V*: p = %.3f, GCI fine-medium = %.4f %%, GCI medium-coarse = %.4f %%\n', pV, gV21, gV32);
    end

    %% Figures
    col = lines(nG);
    figure; hold on; grid on; box on
    for g = 1:nG
        plot(prof{g}.U, prof{g}.y, '-', 'Color', col(g, :), 'LineWidth', 1.5, ...
            'DisplayName', sprintf('%d x %d', S.grids(g), S.grids(g)));
    end
    plot(uG, yG, 'ko', 'MarkerFaceColor', 'y', 'DisplayName', 'Ghia et al. (1982)')
    xlabel('U^* = u / U_T'); ylabel('y^* = y / L'); legend('Location', 'best')
    title('Centerline U^* at x^* = 0.5')
    exportgraphics(gcf, fullfile(outDir, 'cavity_centerline_U.png'), 'Resolution', 160);

    figure; hold on; grid on; box on
    for g = 1:nG
        plot(prof{g}.x, prof{g}.V, '-', 'Color', col(g, :), 'LineWidth', 1.5, ...
            'DisplayName', sprintf('%d x %d', S.grids(g), S.grids(g)));
    end
    plot(xG, vG, 'ko', 'MarkerFaceColor', 'y', 'DisplayName', 'Ghia et al. (1982)')
    xlabel('x^* = x / L'); ylabel('V^* = v / U_T'); legend('Location', 'best')
    title('Centerline V^* at y^* = 0.5')
    exportgraphics(gcf, fullfile(outDir, 'cavity_centerline_V.png'), 'Resolution', 160);

    figure; hold on; grid on; box on
    plot(1./S.grids, Uc, 'bo-', 'LineWidth', 1.5, 'DisplayName', 'U^*(0.5, 0.5)')
    plot(1./S.grids, Vc, 'rs-', 'LineWidth', 1.5, 'DisplayName', 'V^*(0.5, 0.5)')
    yline(-0.20581, 'b--', 'Ghia U^*'); yline(0.05454, 'r--', 'Ghia V^*');
    set(gca, 'XScale', 'log', 'XDir', 'reverse')
    xlabel('Step size \Deltax / L'); ylabel('Center-point velocity'); legend('Location', 'east')
    title('Center-point velocities vs step size')
    exportgraphics(gcf, fullfile(outDir, 'cavity_center_convergence.png'), 'Resolution', 160);

    N = fld.N;  dx = S.L/N;  xc = ((1:N) - 0.5)*dx;
    Ucc = 0.5*(fld.u(1:N, 2:N+1) + fld.u(2:N+1, 2:N+1)).'/S.UT;
    Vcc = 0.5*(fld.v(2:N+1, 1:N) + fld.v(2:N+1, 2:N+1)).'/S.UT;
    figure;
    subplot(1, 3, 1); contourf(xc, xc, Ucc, 20, 'LineStyle', 'none'); colorbar; axis equal tight
    xlabel('x (m)'); ylabel('y (m)'); title('U^* = u / U_T')
    subplot(1, 3, 2); contourf(xc, xc, Vcc, 20, 'LineStyle', 'none'); colorbar; axis equal tight
    xlabel('x (m)'); ylabel('y (m)'); title('V^* = v / U_T')
    subplot(1, 3, 3); contourf(xc, xc, (fld.P - mean(fld.P(:))).', 20, 'LineStyle', 'none'); colorbar; axis equal tight
    xlabel('x (m)'); ylabel('y (m)'); title('Pressure (Pa, zero mean)')
    sgtitle(sprintf('Lid-driven cavity, Re = %d, %dx%d control volumes', S.Re, N, N))
    exportgraphics(gcf, fullfile(outDir, 'cavity_fields.png'), 'Resolution', 160);

    figure;
    [X, Y] = meshgrid(xc, xc);
    streamslice(X, Y, Ucc, Vcc, 2); axis equal tight
    xlabel('x (m)'); ylabel('y (m)'); title(sprintf('Streamlines, %dx%d control volumes', N, N))
    exportgraphics(gcf, fullfile(outDir, 'cavity_streamlines.png'), 'Resolution', 160);
end

%% ----------------------------- Local functions -----------------------------

function [u, v, P, it] = solve_cavity(N, S)
% SIMPLE iteration on a staggered grid.
%   P(i,j): pressure at CV centers, i = 1..N (x), j = 1..N (y)
%   u(i,j): x-velocity on vertical faces, i = 1..N+1 (i = 1, N+1 are walls),
%           j = 1..N+2 (j = 2..N+1 are the CV rows; j = 1 and N+2 are ghost rows)
%   v(i,j): y-velocity on horizontal faces, i = 1..N+2 (i = 2..N+1 are the CV columns),
%           j = 1..N+1 (j = 1, N+1 are walls)
    dx = S.L/N;  dy = dx;
    P = zeros(N, N);  u = zeros(N+1, N+2);  v = zeros(N+2, N+1);
    for it = 1:S.maxIter
        % Momentum predictors
        [aPu, aEu, aWu, aNu, aSu, bu] = assemble_u(u, v, P, N, dx, dy, S);
        us = lltdma(u, aPu, aEu, aWu, aNu, aSu, bu, 2:N, 2:N+1, S.maxInner, S.tolInner);
        [aPv, aEv, aWv, aNv, aSv, bv] = assemble_v(u, v, P, N, dx, dy, S);
        vs = lltdma(v, aPv, aEv, aWv, aNv, aSv, bv, 2:N+1, 2:N, S.maxInner, S.tolInner);

        % Pressure-correction equation
        du = zeros(N+1, N+2);  dv = zeros(N+2, N+1);
        du(2:N, 2:N+1)   = dy./aPu(2:N, 2:N+1);
        dv(2:N+1, 2:N)   = dx./aPv(2:N+1, 2:N);
        aEp = S.rho*du(2:N+1, 2:N+1)*dy;   aWp = S.rho*du(1:N, 2:N+1)*dy;
        aNp = S.rho*dv(2:N+1, 2:N+1)*dx;   aSp = S.rho*dv(2:N+1, 1:N)*dx;
        aEp(N, :) = 0;  aWp(1, :) = 0;  aNp(:, N) = 0;  aSp(:, 1) = 0;
        aPp = aEp + aWp + aNp + aSp;
        bp  = S.rho*((us(1:N, 2:N+1) - us(2:N+1, 2:N+1))*dy ...
                   + (vs(2:N+1, 1:N) - vs(2:N+1, 2:N+1))*dx);
        aPp(1, 1) = aPp(1, 1)*1e30;  bp(1, 1) = 0;      % pressure datum
        Pp = lltdma(zeros(N, N), aPp, aEp, aWp, aNp, aSp, bp, 1:N, 1:N, S.maxInnerP, S.tolInner);

        % Corrections
        us(2:N, 2:N+1)   = us(2:N, 2:N+1)   + du(2:N, 2:N+1).*(Pp(1:N-1, 1:N) - Pp(2:N, 1:N));
        vs(2:N+1, 2:N)   = vs(2:N+1, 2:N)   + dv(2:N+1, 2:N).*(Pp(1:N, 1:N-1) - Pp(1:N, 2:N));
        P = P + S.wp*Pp;
        u = us;  v = vs;
        u(1, :) = 0;  u(N+1, :) = 0;  u(2:N, 1) = 0;  u(2:N, N+2) = S.UT;
        v(:, 1) = 0;  v(:, N+1) = 0;  v(1, :) = 0;  v(N+2, :) = 0;

        % Residuals (normalized as in the problem statement)
        I = 2:N;  J = 2:N+1;
        nb = aEu(I, J).*u(I+1, J) + aWu(I, J).*u(I-1, J) + aNu(I, J).*u(I, J+1) + aSu(I, J).*u(I, J-1);
        Ru = sum(sum(abs(aPu(I, J).*u(I, J) - nb - bu(I, J)))) / max(sum(sum(abs(aPu(I, J).*u(I, J)))), 1e-30);
        I = 2:N+1;  J = 2:N;
        nb = aEv(I, J).*v(I+1, J) + aWv(I, J).*v(I-1, J) + aNv(I, J).*v(I, J+1) + aSv(I, J).*v(I, J-1);
        Rv = sum(sum(abs(aPv(I, J).*v(I, J) - nb - bv(I, J)))) / max(sum(sum(abs(aPv(I, J).*v(I, J)))), 1e-30);
        Rp = sum(sum(abs(S.rho*(u(1:N, 2:N+1) - u(2:N+1, 2:N+1))*dy ...
                       + S.rho*(v(2:N+1, 1:N) - v(2:N+1, 2:N+1))*dx))) / (S.rho*S.UT*S.L);

        if mod(it, 500) == 0 || it == 1
            fprintf('%6d   Ru = %.3e   Rv = %.3e   Rp = %.3e\n', it, Ru, Rv, Rp);
        end
        if Ru < S.tolUV && Rv < S.tolUV && Rp < S.tolP
            fprintf('Converged at iteration %d (Ru = %.2e, Rv = %.2e, Rp = %.2e)\n', it, Ru, Rv, Rp);
            return
        end
    end
    warning('cavity:noConvergence', 'SIMPLE did not converge in %d iterations (N = %d).', S.maxIter, N);
end

function [aP, aE, aW, aN, aS, b] = assemble_u(u, v, P, N, dx, dy, S)
% u-momentum coefficients (power-law scheme) with implicit under-relaxation.
% The top lid and bottom wall are half a CV from the first u nodes, so their
% diffusion coefficient is 2*D; it stays in aP and the wall value goes to the source.
    I = 2:N;  J = 2:N+1;
    ue = 0.5*(u(I, J) + u(I+1, J));    uw = 0.5*(u(I-1, J) + u(I, J));
    vn = 0.5*(v(I, J) + v(I+1, J));    vs = 0.5*(v(I, J-1) + v(I+1, J-1));
    Fe = S.rho*ue*dy;  Fw = S.rho*uw*dy;  Fn = S.rho*vn*dx;  Fs = S.rho*vs*dx;
    De = S.mu*dy/dx;   Dn = S.mu*dx/dy;
    pl = @(Pe) max(0, (1 - 0.1*abs(Pe)).^5);
    a_E = De*pl(Fe/De) + max(-Fe, 0);   a_W = De*pl(Fw/De) + max(Fw, 0);
    a_N = Dn*pl(Fn/Dn) + max(-Fn, 0);   a_S = Dn*pl(Fs/Dn) + max(Fs, 0);
    a_N(:, end) = 2*Dn;   a_S(:, 1) = 2*Dn;
    aP0 = a_E + a_W + a_N + a_S + (Fe - Fw + Fn - Fs);
    bsrc = zeros(size(aP0));
    bsrc(:, end) = a_N(:, end)*S.UT;                  % moving lid; the bottom wall has u = 0
    a_N(:, end) = 0;   a_S(:, 1) = 0;
    bp = (P(I-1, J-1) - P(I, J-1))*dy;

    [aP, aE, aW, aN, aS, b] = deal(zeros(N+1, N+2));
    aP(I, J) = aP0/S.wu;
    b(I, J)  = bp + bsrc + (1 - S.wu)/S.wu*aP0.*u(I, J);
    aE(I, J) = a_E;  aW(I, J) = a_W;  aN(I, J) = a_N;  aS(I, J) = a_S;
end

function [aP, aE, aW, aN, aS, b] = assemble_v(u, v, P, N, dx, dy, S)
% v-momentum coefficients; the side walls are half a CV from the first v nodes.
    I = 2:N+1;  J = 2:N;
    ue = 0.5*(u(I, J) + u(I, J+1));    uw = 0.5*(u(I-1, J) + u(I-1, J+1));
    vn = 0.5*(v(I, J) + v(I, J+1));    vs = 0.5*(v(I, J-1) + v(I, J));
    Fe = S.rho*ue*dy;  Fw = S.rho*uw*dy;  Fn = S.rho*vn*dx;  Fs = S.rho*vs*dx;
    De = S.mu*dy/dx;   Dn = S.mu*dx/dy;
    pl = @(Pe) max(0, (1 - 0.1*abs(Pe)).^5);
    a_E = De*pl(Fe/De) + max(-Fe, 0);   a_W = De*pl(Fw/De) + max(Fw, 0);
    a_N = Dn*pl(Fn/Dn) + max(-Fn, 0);   a_S = Dn*pl(Fs/Dn) + max(Fs, 0);
    a_W(1, :) = 2*De;   a_E(end, :) = 2*De;
    aP0 = a_E + a_W + a_N + a_S + (Fe - Fw + Fn - Fs);
    a_W(1, :) = 0;      a_E(end, :) = 0;              % wall value v = 0, so no source
    bp = (P(I-1, J-1) - P(I-1, J))*dx;

    [aP, aE, aW, aN, aS, b] = deal(zeros(N+2, N+1));
    aP(I, J) = aP0/S.wv;
    b(I, J)  = bp + (1 - S.wv)/S.wv*aP0.*v(I, J);
    aE(I, J) = a_E;  aW(I, J) = a_W;  aN(I, J) = a_N;  aS(I, J) = a_S;
end

function phi = lltdma(phi, aP, aE, aW, aN, aS, b, iSet, jSet, maxSw, tol)
% Line-by-line TDMA for aP*phi = aE*phiE + aW*phiW + aN*phiN + aS*phiS + b.
% Each sweep solves every row implicitly in x, then every column implicitly in y.
    [nR, nC] = size(phi);
    for sw = 1:maxSw
        old = phi;
        for j = jSet
            d = b(iSet, j);
            if j < nC, d = d + aN(iSet, j).*phi(iSet, j+1); end
            if j > 1,  d = d + aS(iSet, j).*phi(iSet, j-1); end
            phi(iSet, j) = tdma(aW(iSet, j), aP(iSet, j), aE(iSet, j), d);
        end
        for i = iSet
            d = b(i, jSet).';
            if i < nR, d = d + aE(i, jSet).'.*phi(i+1, jSet).'; end
            if i > 1,  d = d + aW(i, jSet).'.*phi(i-1, jSet).'; end
            phi(i, jSet) = tdma(aS(i, jSet).', aP(i, jSet).', aN(i, jSet).', d).';
        end
        if max(abs(phi(:) - old(:))) < tol, break; end
    end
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

function [p, gci21, gci32] = order_and_gci(f, r, Fs)
% f = [coarse; medium; fine], constant refinement ratio r.
    p = log(abs((f(1) - f(2))/(f(2) - f(3))))/log(r);
    gci21 = 100*Fs*abs((f(2) - f(3))/f(3))/(r^p - 1);      % fine-medium
    gci32 = 100*Fs*abs((f(1) - f(2))/f(2))/(r^p - 1);      % medium-coarse
end

function [yG, uG, xG, vG] = ghia_re100()
% Ghia, Ghia and Shin (1982), J. Comput. Phys. 48, 387-411, Re = 100 (129x129 grid).
    yG = [0 .0547 .0625 .0703 .1016 .1719 .2813 .4531 .5 .6172 .7344 .8516 .9531 .9609 .9688 .9766 1].';
    uG = [0 -.03717 -.04192 -.04775 -.06434 -.10150 -.15662 -.21090 -.20581 -.13641 .00332 .23151 .68717 .73722 .78871 .84123 1].';
    xG = [0 .0625 .0703 .0781 .0938 .1563 .2266 .2344 .5 .8047 .8594 .9063 .9453 .9531 .9609 .9688 1].';
    vG = [0 .09233 .10091 .10890 .12317 .16077 .17507 .17527 .05454 -.24533 -.22445 -.16914 -.10313 -.08864 -.07391 -.05906 0].';
end
