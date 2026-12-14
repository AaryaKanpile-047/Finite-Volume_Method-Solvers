function pod_square_obstacle()
%POD_SQUARE_OBSTACLE  Proper orthogonal decomposition of unsteady flow past a square obstacle (Re = 1000).
%   Snapshot POD by eigenvalue decomposition, applied separately to the Ux and Uy fluctuations:
%       1. cumulative energy and the number of modes that capture 90 % of it,
%       2. spatial modes (1st, 2nd, 10th and the 90 %-energy mode),
%       3. temporal coefficients of the same modes,
%       4. reconstruction of one snapshot with 1, 2, 10 and the 90 %-energy number of modes.
%   Checks: orthonormality of the modes, energy identity, and reconstruction error.
%
%   Data: place SnapshotsUxUy.mat (variables x, y, Ux, Uy, each [snapshots x grid points])
%   in ../data. The file is not included in this repository.

    here = fileparts(mfilename('fullpath'));
    outDir = fullfile(here, '..', 'results');
    if ~exist(outDir, 'dir'), mkdir(outDir); end
    info = dir(outDir);  outDir = info(1).folder;           % resolved absolute path
    fprintf('Figures will be saved to: %s\n', outDir);

    dataFile = fullfile(here, '..', 'data', 'SnapshotsUxUy.mat');
    if ~isfile(dataFile), dataFile = which('SnapshotsUxUy.mat'); end
    if isempty(dataFile)
        error('pod:noData', 'SnapshotsUxUy.mat not found. Put it in the data folder next to src.');
    end

    obstacleSide = 0.04;       % square obstacle side (m), centered at the origin
    tSnap  = 10;               % snapshot used for the reconstruction
    target = 0.90;             % cumulative energy target

    %% Load data and arrange as [grid points x snapshots]
    S  = load(dataFile);
    xg = S.x(1, :).';  yg = S.y(1, :).';
    [N, Nt] = size(S.Ux.');
    fprintf('Grid points: %d, snapshots: %d\n', N, Nt);

    % Triangulation for plotting; remove triangles that bridge the obstacle
    tri = delaunay(xg, yg);
    cx = mean(xg(tri), 2);  cy = mean(yg(tri), 2);
    tri = tri(~(abs(cx) < obstacleSide/2 & abs(cy) < obstacleSide/2), :);

    comp(1) = make_component(S.Ux.', 'U_x', 'Ux');
    comp(2) = make_component(S.Uy.', 'U_y', 'Uy');

    %% Energy analysis and verification
    for c = 1:2
        p = comp(c);
        comp(c).m90 = find(p.cum >= target, 1, 'first');
        r = p.rank;
        orthoErr = norm(p.Phi(:, 1:r).'*p.Phi(:, 1:r) - eye(r), 'fro');
        energyErr = abs(sum(p.fluc(:).^2)/(Nt - 1) - sum(p.lam))/sum(p.lam);
        fullErr = norm(p.fluc(:, tSnap) - p.Phi(:, 1:r)*p.A(1:r, tSnap))/norm(p.fluc(:, tSnap));
        fprintf('\n%s: modes for %.0f %% energy = %d (mode 1: %.3f %%, mode 2: %.3f %%, mode 10: %.3f %%)\n', ...
            p.name, 100*target, comp(c).m90, 100*p.energy(1), 100*p.energy(2), 100*p.energy(10));
        fprintf('   orthonormality error %.2e, energy-identity error %.2e, full-rank reconstruction error %.2e\n', ...
            orthoErr, energyErr, fullErr);
    end

    %% 1) Cumulative energy
    figure; hold on; grid on; box on
    plot(1:Nt, 100*comp(1).cum, 'b-',  'LineWidth', 2)
    plot(1:Nt, 100*comp(2).cum, 'r--', 'LineWidth', 2)
    yline(100*target, 'k:', 'LineWidth', 1.5);
    plot(comp(1).m90, 100*target, 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 8)
    plot(comp(2).m90, 100*target, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8)
    text(comp(1).m90 + 1, 100*target - 3, sprintf('U_x: %d modes', comp(1).m90), 'Color', 'b')
    text(comp(2).m90 + 1, 100*target - 8, sprintf('U_y: %d modes', comp(2).m90), 'Color', 'r')
    xlabel('Number of modes'); ylabel('Cumulative energy (%)'); xlim([1 min(100, Nt)]); ylim([0 100])
    legend('U_x', 'U_y', '90 % threshold', 'Location', 'southeast')
    title('Cumulative energy distribution')
    save_figure(gcf, fullfile(outDir, 'pod_cumulative_energy.png'));

    %% 2) Spatial modes and 3) temporal coefficients
    for c = 1:2
        p = comp(c);  modes = [1 2 10 p.m90];
        labels = {'1^{st} mode', '2^{nd} mode', '10^{th} mode', sprintf('%d^{th} mode (90%% energy)', p.m90)};

        figure('Position', [100 80 1200 800]);
        for i = 1:4
            vals = p.Phi(:, modes(i));  vals = vals/max(abs(vals));    % normalized for display
            subplot(2, 2, i); plot_field(tri, xg, yg, vals, obstacleSide); caxis([-1 1])
            title(sprintf('%s | %.3f %% energy', labels{i}, 100*p.energy(modes(i))))
        end
        sgtitle(sprintf('Spatial POD modes: %s', p.name))
        save_figure(gcf, fullfile(outDir, sprintf('pod_spatial_modes_%s.png', p.tag)));

        figure('Position', [100 80 1200 800]);
        for i = 1:4
            subplot(2, 2, i); plot(1:Nt, p.A(modes(i), :), 'LineWidth', 1.5); grid on
            xlabel('Snapshot'); ylabel('Temporal coefficient')
            title(sprintf('%s | %.3f %% energy', labels{i}, 100*p.energy(modes(i))))
        end
        sgtitle(sprintf('Temporal coefficients: %s', p.name))
        save_figure(gcf, fullfile(outDir, sprintf('pod_temporal_%s.png', p.tag)));
    end

    %% 4) Reconstruction of one snapshot
    for c = 1:2
        p = comp(c);  rList = [1 2 10 p.m90];
        orig = p.orig(:, tSnap);  lim = [min(orig) max(orig)];
        figure('Position', [50 50 1400 800]);
        fprintf('\n%s reconstruction at snapshot %d (relative fluctuation error):\n', p.name, tSnap);
        for i = 1:4
            r = rList(i);
            rec = p.mean + p.Phi(:, 1:r)*p.A(1:r, tSnap);
            err = norm(rec - orig)/norm(orig - p.mean);
            fprintf('  %2d modes: %6.2f %%\n', r, 100*err);
            subplot(2, 3, i); plot_field(tri, xg, yg, rec, obstacleSide); caxis(lim)
            title(sprintf('%d modes (error %.1f %%)', r, 100*err))
        end
        subplot(2, 3, 5); plot_field(tri, xg, yg, orig, obstacleSide); caxis(lim)
        title(sprintf('Original, snapshot %d', tSnap))
        sgtitle(sprintf('%s reconstruction vs original', p.name))
        save_figure(gcf, fullfile(outDir, sprintf('pod_reconstruction_%s.png', p.tag)));
    end
end

%% ----------------------------- Local functions -----------------------------

function comp = make_component(X, name, tag)
% POD of one velocity component plus labels used in plots and file names.
    comp = pod_snapshot(X);
    comp.name = name;  comp.tag = tag;  comp.orig = X;
end

function pod = pod_snapshot(X)
% Snapshot POD (Sirovich) of X [points x snapshots] by eigenvalue decomposition of the
% [snapshots x snapshots] correlation matrix of the fluctuations.
    Nt = size(X, 2);
    pod.mean = mean(X, 2);
    Xf = X - pod.mean;
    C = (Xf.'*Xf)/(Nt - 1);
    [V, Dm] = eig((C + C.')/2);
    [lam, ix] = sort(diag(Dm), 'descend');  V = V(:, ix);
    lam(lam < 0) = 0;
    r = nnz(lam > 1e-12*lam(1));                  % removing the mean leaves rank <= Nt-1
    Phi = zeros(size(X, 1), Nt);
    Phi(:, 1:r) = (Xf*V(:, 1:r))./sqrt((Nt - 1)*lam(1:r)).';
    pod.Phi = Phi;                                % orthonormal spatial modes
    pod.A = Phi.'*Xf;                             % temporal coefficients (row k = mode k)
    pod.lam = lam;  pod.rank = r;
    pod.energy = lam/sum(lam);  pod.cum = cumsum(pod.energy);
    pod.fluc = Xf;
end

function plot_field(tri, xg, yg, vals, D)
% Filled map on the unstructured mesh; the obstacle is drawn on top.
    trisurf(tri, xg, yg, vals, 'EdgeColor', 'none');
    view(2); shading interp; colorbar; colormap(gca, jet);
    hold on
    h = D/2;  z = max(abs(vals)) + 1;
    fill3([-h h h -h], [-h -h h h], z*ones(1, 4), 'k', 'EdgeColor', 'w', 'LineWidth', 1.2);
    hold off
    axis equal tight; xlabel('x (m)'); ylabel('y (m)')
end

function save_figure(fig, file)
% Hide the axes toolbars so they do not appear in the exported image.
    for ax = findall(fig, 'Type', 'axes')'
        try, ax.Toolbar.Visible = 'off'; catch, end
    end
    exportgraphics(fig, file, 'Resolution', 160);
    fprintf('Saved %s\n', file);
end
