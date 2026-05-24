function plot_pure_breakage_results_paper(resultFile, plotFigRoot, plotPngRoot, caseName, doExport)
%PLOT_PURE_BREAKAGE_RESULTS_PAPER Create paper-style pure-breakage plots.
%
% Saves editable MATLAB .fig files under:
%   plot fig/<caseName>/
% and high-resolution PNG files under:
%   plot png/<caseName>/

if nargin < 1 || isempty(resultFile)
    resultFile = fullfile('results', 'stls_pbe_breakage_results.mat');
end
if nargin < 2 || isempty(plotFigRoot)
    plotFigRoot = fullfile(pwd, 'plot fig');
end
if nargin < 3 || isempty(plotPngRoot)
    plotPngRoot = fullfile(pwd, 'plot png');
end
if nargin < 4
    caseName = '';
end
if nargin < 5 || isempty(doExport)
    doExport = true;
end

if ~isfile(resultFile)
    error('Result file "%s" not found.', resultFile);
end

S = load(resultFile);
requiredFields = {'x','tspan','N_num','N_stls','Gamma_true','Gamma_stls','validRows'};
for i = 1:numel(requiredFields)
    if ~isfield(S, requiredFields{i})
        error('Missing "%s" in "%s".', requiredFields{i}, resultFile);
    end
end

if isempty(caseName)
    caseName = derive_case_name(S, resultFile);
end
caseName = sanitize_folder_name(caseName);

figDir = fullfile(plotFigRoot, caseName);
pngDir = fullfile(plotPngRoot, caseName);
if doExport
    ensure_folder(figDir);
    ensure_folder(pngDir);
end

paper = paper_style();

x = S.x(:);
tspan = S.tspan(:).';
N_num = S.N_num;
N_stls = S.N_stls;
Gamma_true = S.Gamma_true(:);
Gamma_stls = S.Gamma_stls(:);
validRows = S.validRows(:);
validRows = validRows(validRows >= 1 & validRows <= numel(x));
if isempty(validRows)
    validRows = (1:numel(x)).';
end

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

[xPlot, xLabel, xMin] = scaled_x_axis(x);
snapIdx = unique(round(linspace(1, numel(tspan), 6)));

fig = new_paper_figure('01 Kernel Comparison', paper);
plot(xPlot, Gamma_true, '-', 'Color', paper.colors.true, 'LineWidth', paper.lineMain); hold on;
plot(xPlot, Gamma_stls, '--', 'Color', paper.colors.stls, 'LineWidth', paper.lineModel);
xline(xPlot(validRows(1)), ':', 'Color', paper.colors.domain, 'LineWidth', paper.lineThin);
xline(xPlot(validRows(end)), ':', 'Color', paper.colors.domain, 'LineWidth', paper.lineThin);
format_paper_axes(gca, paper);
xlabel(xLabel);
ylabel('Breakage rate, \Gamma(x)');
legend({'True kernel', 'STLS kernel', 'Identification domain'}, 'Location', 'best');
save_paper_figure(fig, figDir, pngDir, '01_kernel_comparison', doExport);

fig = plot_density_overlay(xPlot, xLabel, tspan, snapIdx, u_true, u_stls, ...
    '02 Number Density Distribution', ...
    {'Fixed-pivot data', 'STLS re-simulation'}, {'-', '--'}, ...
    [paper.colors.true; paper.colors.stls], xMin, paper);
save_paper_figure(fig, figDir, pngDir, '02_number_density_distribution', doExport);

fig = plot_density_subplots(xPlot, xLabel, tspan, snapIdx, u_true, u_stls, ...
    '03 Number Density Distribution Subplots', ...
    {'Fixed-pivot data', 'STLS re-simulation'}, {'-', '--'}, ...
    [paper.colors.true; paper.colors.stls], xMin, paper);
save_paper_figure(fig, figDir, pngDir, '03_number_density_distribution_subplots', doExport);

if isfield(S, 'mass_true') && isfield(S, 'mass_stls')
    fig = new_paper_figure('04 Mass Conservation', paper);
    plot(tspan, S.mass_true, '-', 'Color', paper.colors.true, 'LineWidth', paper.lineMain); hold on;
    plot(tspan, S.mass_stls, '--', 'Color', paper.colors.stls, 'LineWidth', paper.lineModel);
    if isfield(S, 'mass_post')
        plot(tspan, S.mass_post, '-.', 'Color', paper.colors.post, 'LineWidth', paper.lineModel);
        legend({'Fixed-pivot data', 'STLS re-simulation', 'Post-processed re-simulation'}, 'Location', 'best');
    else
        legend({'Fixed-pivot data', 'STLS re-simulation'}, 'Location', 'best');
    end
    format_paper_axes(gca, paper);
    xlabel('Time, t');
    ylabel('\Sigma x_i N_i');
    save_paper_figure(fig, figDir, pngDir, '04_mass_conservation', doExport);
end

if isfield(S, 'relErr_traj_stls')
    fig = new_paper_figure('05 Trajectory Error', paper);
    semilogy(tspan, max(S.relErr_traj_stls, realmin), '-', ...
        'Color', paper.colors.stls, 'LineWidth', paper.lineMain); hold on;
    labels = {'STLS kernel'};
    if isfield(S, 'relErr_traj_post')
        semilogy(tspan, max(S.relErr_traj_post, realmin), '-.', ...
            'Color', paper.colors.post, 'LineWidth', paper.lineModel);
        labels{end+1} = 'Post-processed kernel';
    end
    format_paper_axes(gca, paper);
    xlabel('Time, t');
    ylabel('Relative L_2 error');
    legend(labels, 'Location', 'best');
    save_paper_figure(fig, figDir, pngDir, '05_trajectory_error', doExport);
end

if hasCoefficients
    fig = plot_stls_coefficients(S.pows(:), S.Xi(:), paper);
    save_paper_figure(fig, figDir, pngDir, '06_stls_power_coefficients', doExport);
else
    fprintf('Coefficient fields pows and Xi not found. Skipped figure 06.\n');
end

if hasPost
    fig = new_paper_figure('07 Kernel Postprocess', paper);
    plot(xPlot, Gamma_true, '-', 'Color', paper.colors.true, 'LineWidth', paper.lineMain); hold on;
    plot(xPlot, Gamma_stls, '--', 'Color', paper.colors.stls, 'LineWidth', paper.lineModel);
    plot(xPlot, Gamma_post, '-.', 'Color', paper.colors.post, 'LineWidth', paper.lineModel);
    format_paper_axes(gca, paper);
    xlabel(xLabel);
    ylabel('Breakage rate, \Gamma(x)');
    legend({'True kernel', 'STLS kernel', 'Post-processed kernel'}, 'Location', 'best');
    save_paper_figure(fig, figDir, pngDir, '07_kernel_postprocess', doExport);

    fig = plot_density_overlay(xPlot, xLabel, tspan, snapIdx, u_true, u_post, ...
        '08 Number Density Distribution Post', ...
        {'Fixed-pivot data', 'Post-processed re-simulation'}, {'-', '-.'}, ...
        [paper.colors.true; paper.colors.post], xMin, paper);
    save_paper_figure(fig, figDir, pngDir, '08_number_density_distribution_post', doExport);

    fig = plot_density_subplots(xPlot, xLabel, tspan, snapIdx, u_true, u_post, ...
        '09 Number Density Distribution Subplots Post', ...
        {'Fixed-pivot data', 'Post-processed re-simulation'}, {'-', '-.'}, ...
        [paper.colors.true; paper.colors.post], xMin, paper);
    save_paper_figure(fig, figDir, pngDir, '09_number_density_distribution_subplots_post', doExport);
else
    fprintf('Post-processed fields not found. Skipped figures 07 to 09.\n');
end

fprintf('Paper plots generated from "%s".\n', resultFile);
if doExport
    fprintf('Saved .fig files to "%s".\n', figDir);
    fprintf('Saved .png files to "%s".\n', pngDir);
end
end

function paper = paper_style()
paper.fontName = 'Arial';
paper.fontSize = 10;
paper.axesLineWidth = 0.9;
paper.lineMain = 1.8;
paper.lineModel = 1.5;
paper.lineThin = 1.1;
paper.markerSize = 4.5;
paper.figurePosition = [100, 100, 760, 520];
paper.colors.true = [0.0000, 0.0000, 0.0000];
paper.colors.stls = [0.0000, 0.4470, 0.7410];
paper.colors.post = [0.8500, 0.3250, 0.0980];
paper.colors.domain = [0.4940, 0.1840, 0.5560];
paper.colors.grid = [0.82, 0.82, 0.82];
paper.colors.snapshots = [ ...
    0.0000, 0.4470, 0.7410;
    0.8500, 0.3250, 0.0980;
    0.9290, 0.6940, 0.1250;
    0.4940, 0.1840, 0.5560;
    0.4660, 0.6740, 0.1880;
    0.3010, 0.7450, 0.9330];
end

function fig = new_paper_figure(figName, paper)
fig = figure('Name', figName, 'Color', 'w', 'Position', paper.figurePosition);
maximize_figure(fig);
disable_axes_toolbar(fig);
end

function format_paper_axes(ax, paper)
grid(ax, 'off');
box(ax, 'on');
ax.Color = 'w';
ax.XColor = 'k';
ax.YColor = 'k';
ax.FontName = paper.fontName;
ax.FontSize = paper.fontSize;
ax.LineWidth = paper.axesLineWidth;
ax.XMinorGrid = 'off';
ax.YMinorGrid = 'off';
ax.TickDir = 'out';
ax.Layer = 'top';
disable_axes_toolbar(ancestor(ax, 'figure'));
end

function fig = plot_density_overlay(xPlot, xLabel, tspan, snapIdx, uRef, uModel, figName, ...
    legendNames, lineStyles, ~, xMin, paper)
fig = new_paper_figure(figName, paper);
ax = axes(fig);
hold on;
for q = 1:numel(snapIdx)
    k = snapIdx(q);
    c = paper.colors.snapshots(mod(q - 1, size(paper.colors.snapshots, 1)) + 1, :);
    plot(xPlot, uRef(:, k), lineStyles{1}, ...
        'Color', c, 'LineWidth', paper.lineMain);
end
timeHandles = gobjects(numel(snapIdx), 1);
timeLabels = strings(numel(snapIdx), 1);
for q = 1:numel(snapIdx)
    c = paper.colors.snapshots(mod(q - 1, size(paper.colors.snapshots, 1)) + 1, :);
    timeHandles(q) = plot(nan, nan, '-', 'Color', c, 'LineWidth', paper.lineMain);
    timeLabels(q) = sprintf('t = %.3g sec', tspan(snapIdx(q)));
end
format_paper_axes(ax, paper);
grid(ax, 'off');
xlabel(xLabel);
ylabel('Number of Particles');
legend(timeHandles, cellstr(timeLabels), 'Location', 'best', 'FontSize', paper.fontSize);
xlim([min(xPlot), xPlot(end)]);
yTop = max(max(uRef(:, snapIdx)));
ylim([0, yTop * 1.1]);
end

function fig = plot_density_subplots(xPlot, xLabel, tspan, snapIdx, uRef, uModel, figName, ...
    legendNames, lineStyles, modelColors, xMin, paper)
fig = new_paper_figure(figName, paper);
tl = tiledlayout(2, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
panelLetters = 'abcdefghijklmnopqrstuvwxyz';
xLimits = [min(xPlot), xPlot(end)];
yTop = max(max([uRef(:, snapIdx); uModel(:, snapIdx)]));
yLimits = [0, yTop * 1.15];
for q = 1:numel(snapIdx)
    k = snapIdx(q);
    ax = nexttile(tl);
    plot(xPlot, uRef(:, k), lineStyles{1}, ...
        'Color', modelColors(1, :), 'LineWidth', paper.lineMain); hold on;
    markerIdx = unique(round(linspace(1, numel(xPlot), 26)));
    plot(xPlot(markerIdx), uModel(markerIdx, k), 'o', ...
        'Color', modelColors(2, :), ...
        'MarkerFaceColor', modelColors(2, :), ...
        'MarkerSize', 3.5, ...
        'LineStyle', 'none');
    format_paper_axes(ax, paper);
    grid(ax, 'off');
    xlabel(xLabel);
    ylabel('Number of Particles');
    title(sprintf('(%c) t = %.3g sec', panelLetters(q), tspan(k)), 'FontWeight', 'bold');
    if q == 1
        legend(legendNames, 'Location', 'best', 'FontSize', max(paper.fontSize - 2, 6));
    end
    xlim(xLimits);
    ylim(yLimits);
end
disable_axes_toolbar(fig);
end

function fig = plot_stls_coefficients(pows, Xi, paper)
fig = new_paper_figure('06 STLS Power Coefficients', paper);
stem(pows, Xi, 'filled', ...
    'Color', paper.colors.stls, ...
    'MarkerFaceColor', paper.colors.stls, ...
    'MarkerEdgeColor', paper.colors.stls, ...
    'LineWidth', paper.lineModel, ...
    'MarkerSize', paper.markerSize);
format_paper_axes(gca, paper);
xlabel('Power, p');
ylabel('Coefficient, \Xi_p');
xlim([min(pows), max(pows)]);
end

function [xPlot, xLabel, xMin] = scaled_x_axis(x)
xmax = max(abs(x));
if xmax < 1e-2
    xPlot = 1e6 * x;
    xLabel = 'Particle size, x (\mum)';
else
    xPlot = x;
    xLabel = 'Particle size, x';
end
xMin = max(xPlot(2), eps);
end

function save_paper_figure(fig, figDir, pngDir, baseName, doExport)
if ~doExport
    return;
end
maximize_figure(fig);
style_legends(fig);
disable_axes_toolbar(fig);
drawnow;
savefig(fig, fullfile(figDir, [baseName, '.fig']));
pngFile = fullfile(pngDir, [baseName, '.png']);
try
    exportgraphics(fig, pngFile, 'Resolution', 300);
catch
    saveas(fig, pngFile);
end
end

function style_legends(fig)
try
    legends = findall(fig, 'Type', 'Legend');
    for i = 1:numel(legends)
        legends(i).Color = 'w';
        legends(i).TextColor = 'k';
        legends(i).Box = 'off';
    end
catch
end
end

function maximize_figure(fig)
try
    fig.WindowState = 'maximized';
catch
    try
        fig.Units = 'normalized';
        fig.OuterPosition = [0, 0, 1, 1];
    catch
    end
end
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

function caseName = derive_case_name(S, resultFile)
if isfield(S, 'kernelMode') && ~isempty(S.kernelMode)
    caseName = char(string(S.kernelMode));
    return;
end
[resultDir, stem] = fileparts(resultFile);
[~, parent] = fileparts(fileparts(resultDir));
if ~isempty(parent) && ~strcmpi(parent, 'Cases')
    caseName = parent;
else
    caseName = stem;
end
end

function cleanName = sanitize_folder_name(name)
cleanName = char(string(name));
cleanName = regexprep(cleanName, '[<>:"/\\|?*]', '_');
cleanName = strtrim(cleanName);
if isempty(cleanName)
    cleanName = 'case';
end
end

function ensure_folder(folderName)
if ~isfolder(folderName)
    mkdir(folderName);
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
