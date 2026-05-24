function plot_pure_breakage_results(resultFile, figureDir, doExport)
% Plot final pure-breakage identification diagnostics.
%
% Figures:
%   1) kernel comparison
%   2) number density distribution
%   3) number density distribution subplots
%   4) mass conservation
%   5) trajectory error
%   6) STLS coefficient stem plot
%   7) post-processed kernel comparison
%   8) post-processed number density distribution
%   9) post-processed number density distribution subplots

if nargin < 1 || isempty(resultFile)
    resultFile = fullfile('results', 'stls_pbe_breakage_results.mat');
end
if nargin < 2 || isempty(figureDir)
    figureDir = 'figures';
end
if nargin < 3 || isempty(doExport)
    doExport = true;
end

if ~isfile(resultFile)
    error('Result file "%s" not found. Run run_lib.m first.', resultFile);
end

S = load(resultFile);
requiredFields = {'x','tspan','N_num','N_stls','Gamma_true','Gamma_stls','validRows'};
for i = 1:numel(requiredFields)
    if ~isfield(S, requiredFields{i})
        error('Missing "%s" in "%s".', requiredFields{i}, resultFile);
    end
end

x = S.x(:);
tspan = S.tspan(:).';
N_num = S.N_num;
N_stls = S.N_stls;
Gamma_true = S.Gamma_true(:);
Gamma_stls = S.Gamma_stls(:);
validRows = S.validRows(:);
hasPost = isfield(S, 'Gamma_post') && isfield(S, 'N_post');
hasCoefficients = isfield(S, 'pows') && isfield(S, 'Xi');

if isfield(S, 'Delta')
    Delta = S.Delta(:);
else
    Delta = estimate_cell_widths(x);
end

u_true = N_num ./ Delta;
u_stls = N_stls ./ Delta;
if hasPost
    Gamma_post = S.Gamma_post(:);
    u_post = S.N_post ./ Delta;
end

x_um = 1e6 * x;
xMin = max(x_um(2), eps);
snapIdx = unique(round(linspace(1, numel(tspan), 6)));

if doExport && ~isfolder(figureDir)
    mkdir(figureDir);
end

%% 1) Kernel comparison
fig = figure('Name', '01 Kernel Comparison');
plot(x_um, Gamma_true, 'r-', 'LineWidth', 2.0); hold on;
plot(x_um, Gamma_stls, 'g--', 'LineWidth', 1.8);
xline(x_um(validRows(1)), 'm:', 'LineWidth', 1.2);
xline(x_um(validRows(end)), 'm:', 'LineWidth', 1.2);
grid on;
xlabel('Particle size, x (um)');
ylabel('Breakage rate, Gamma(x)');
title('Kernel Comparison');
legend('True kernel', 'Identified STLS kernel', ...
    'Identification domain', 'Location', 'best');
export_if_needed(fig, figureDir, '01_kernel_comparison.png', doExport);

%% 2) Number density distribution
plot_density_overlay(x_um, tspan, snapIdx, u_true, u_stls, ...
    '02 Number Density Distribution', ...
    'Number Density Distribution', ...
    {'Fixed-pivot data', 'STLS re-simulation'}, ...
    {'-', '--'}, xMin);
export_if_needed(gcf, figureDir, '02_number_density_distribution.png', doExport);

%% 3) Number density distribution subplots
plot_density_subplots(x_um, tspan, snapIdx, u_true, u_stls, ...
    '03 Number Density Distribution Subplots', ...
    {'Fixed-pivot data', 'STLS re-simulation'}, ...
    {'r-', 'g--'}, xMin);
export_if_needed(gcf, figureDir, '03_number_density_distribution_subplots.png', doExport);

%% 4) Mass conservation
if isfield(S, 'mass_true') && isfield(S, 'mass_stls')
    fig = figure('Name', '04 Mass Conservation');
    plot(tspan, S.mass_true, 'r-', 'LineWidth', 1.8); hold on;
    plot(tspan, S.mass_stls, 'g--', 'LineWidth', 1.5);
    grid on;
    xlabel('Time, t');
    ylabel('sum x_i N_i');
    title('Mass Conservation');
    legend('Fixed-pivot data', 'STLS re-simulation', 'Location', 'best');
    export_if_needed(fig, figureDir, '04_mass_conservation.png', doExport);
end

%% 5) Trajectory error
if isfield(S, 'relErr_traj_stls')
    fig = figure('Name', '05 Trajectory Error');
    semilogy(tspan, max(S.relErr_traj_stls, realmin), 'g-', 'LineWidth', 1.8);
    grid on;
    xlabel('Time, t');
    ylabel('Relative L2 error');
    title('Trajectory Error');
    legend('STLS kernel', 'Location', 'best');
    export_if_needed(fig, figureDir, '05_trajectory_error.png', doExport);
end

%% 6) STLS coefficient stem plot
if hasCoefficients
    plot_stls_coefficients(S.pows(:), S.Xi(:));
    export_if_needed(gcf, figureDir, '06_stls_power_coefficients.png', doExport);
else
    fprintf('Coefficient fields pows and Xi not found. Skipped figure 06.\n');
end

if hasPost
    %% 7) Kernel postprocess
    fig = figure('Name', '07 Kernel Postprocess');
    plot(x_um, Gamma_true, 'r-', 'LineWidth', 2.0); hold on;
    plot(x_um, Gamma_stls, 'g--', 'LineWidth', 1.6);
    plot(x_um, Gamma_post, 'b-.', 'LineWidth', 1.8);
    grid on;
    xlabel('Particle size, x (um)');
    ylabel('Breakage rate, Gamma(x)');
    title('Kernel Postprocess');
    legend('True kernel', 'Identified STLS kernel', ...
        'Post-processed kernel', 'Location', 'best');
    export_if_needed(fig, figureDir, '07_kernel_postprocess.png', doExport);

    %% 8) Number density distribution post
    plot_density_overlay(x_um, tspan, snapIdx, u_true, u_post, ...
        '08 Number Density Distribution Post', ...
        'Number Density Distribution Post', ...
        {'Fixed-pivot data', 'Post-processed re-simulation'}, ...
        {'-', ':'}, xMin);
    export_if_needed(gcf, figureDir, '08_number_density_distribution_post.png', doExport);

    %% 9) Number density distribution subplots post
    plot_density_subplots(x_um, tspan, snapIdx, u_true, u_post, ...
        '09 Number Density Distribution Subplots Post', ...
        {'Fixed-pivot data', 'Post-processed re-simulation'}, ...
        {'r-', 'b:'}, xMin);
    export_if_needed(gcf, figureDir, '09_number_density_distribution_subplots_post.png', doExport);
else
    fprintf('Post-processed fields not found. Skipped figures 07 to 09.\n');
end

fprintf('Plots generated from "%s".\n', resultFile);
if doExport
    fprintf('Saved figures to "%s".\n', figureDir);
end
end

function plot_stls_coefficients(pows, Xi)
fig = figure('Name', '06 STLS Power Coefficients', 'Color', 'k');
ax = axes(fig);
stem(ax, pows, Xi, 'filled', ...
    'Color', [0.0000 0.4470 0.7410], ...
    'MarkerFaceColor', [0.0000 0.4470 0.7410], ...
    'MarkerEdgeColor', [0.0000 0.4470 0.7410], ...
    'LineWidth', 1.5, ...
    'MarkerSize', 5);
grid(ax, 'on');
box(ax, 'on');
xlabel(ax, 'Power p');
ylabel(ax, 'Coefficient \Xi_p');
title(ax, 'Sparse non-integer power coefficients');
xlim(ax, [min(pows), max(pows)]);
style_dark_axes(ax);
disable_axes_toolbar(fig);
end

function plot_density_overlay(x_um, tspan, snapIdx, u_ref, u_model, figName, figTitle, legendNames, lineStyles, xMin)
fig = figure('Name', figName);
colors = lines(numel(snapIdx));
legendLabels = strings(2 * numel(snapIdx), 1);
hold on;
for q = 1:numel(snapIdx)
    k = snapIdx(q);
    semilogy(x_um, max(u_ref(:, k), realmin), lineStyles{1}, ...
        'Color', colors(q, :), 'LineWidth', 1.8);
    semilogy(x_um, max(u_model(:, k), realmin), lineStyles{2}, ...
        'Color', colors(q, :), 'LineWidth', 1.5);
    legendLabels(2*q - 1) = sprintf('%s, t = %.4e', legendNames{1}, tspan(k));
    legendLabels(2*q) = sprintf('%s, t = %.4e', legendNames{2}, tspan(k));
end
grid on;
xlabel('Particle size, x (um)');
ylabel('Number density, n(x,t)');
title(figTitle);
legend(legendLabels, 'Location', 'best');
xlim([xMin, x_um(end)]);
disable_axes_toolbar(fig);
end

function plot_density_subplots(x_um, tspan, snapIdx, u_ref, u_model, figName, legendNames, lineStyles, xMin)
fig = figure('Name', figName);
tiledlayout(2, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
for q = 1:numel(snapIdx)
    k = snapIdx(q);
    nexttile;
    semilogy(x_um, max(u_ref(:, k), realmin), lineStyles{1}, 'LineWidth', 1.8); hold on;
    semilogy(x_um, max(u_model(:, k), realmin), lineStyles{2}, 'LineWidth', 1.5);
    grid on;
    xlabel('Particle size, x (um)');
    ylabel('Number density, n(x,t)');
    title(sprintf('t = %.4e', tspan(k)));
    legend(legendNames{:}, 'Location', 'best');
    xlim([xMin, x_um(end)]);
end
disable_axes_toolbar(fig);
end

function Delta = estimate_cell_widths(x)
x = x(:);
N = numel(x);
xh = zeros(N+1, 1);
xh(1) = 0;
for i = 2:N
    xh(i) = 0.5 * (x(i-1) + x(i));
end
xh(N+1) = x(N) + 0.5 * (x(N) - x(N-1));
Delta = diff(xh);
end

function style_dark_axes(ax)
ax.Color = [0.06 0.06 0.06];
ax.XColor = [0.88 0.88 0.88];
ax.YColor = [0.88 0.88 0.88];
ax.GridColor = [0.65 0.65 0.65];
ax.GridAlpha = 0.35;
ax.MinorGridColor = [0.65 0.65 0.65];
ax.MinorGridAlpha = 0.20;
ax.FontSize = 12;
ax.FontWeight = 'bold';
try
    ax.Toolbar.Visible = 'off';
catch
end
end

function export_if_needed(fig, figureDir, fileName, doExport)
if ~doExport
    return;
end

disable_axes_toolbar(fig);
outFile = fullfile(figureDir, fileName);
try
    exportgraphics(fig, outFile, 'Resolution', 300);
catch
    saveas(fig, outFile);
end
end

function disable_axes_toolbar(fig)
try
    axesList = findall(fig, 'Type', 'axes');
    for i = 1:numel(axesList)
        ax = axesList(i);
        if isprop(ax, 'Toolbar') && ~isempty(ax.Toolbar)
            ax.Toolbar.Visible = 'off';
        end
    end
catch
end
end
