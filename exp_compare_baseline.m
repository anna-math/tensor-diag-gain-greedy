%% Baseline comparison across all four methods 

close all
clc
clear
addpath('utils');
rng(0, 'twister'); % Reproduce tensor generation and pair sampling

%% Parameters
nn = 50; % problem dimension
sig = 1; % noise level
paras.maxiter = 2000;
numTrials = 20;
lineSpec = {'b', 'r', 'k-', 'g-'};
colorSpec = {[0 114 178]/255, [213 94 0]/255, [0 0 0], [0 158 115]/255}; % Okabe-Ito palette
savebool = false

mets_cyclic_objErrVec = [];
mets_random_objErrVec = [];
mets_ggrad_objErrVec = [];
mets_ggrad2_objErrVec = [];
mets_ggain_objErrVec = [];

mets_cyclic_timeVec = [];
mets_random_timeVec = [];
mets_ggrad_timeVec = [];
mets_ggrad2_timeVec = [];
mets_ggain_timeVec = [];

for tt = 1:numTrials
tt

	%% Generate AA 
	DD = zeros(nn, nn, nn);
	idx = sub2ind([nn nn nn], 1:nn, 1:nn, 1:nn);
	DD(idx) = randi(nn^3, nn, 1);
	XX = randn(nn);
	[Ust,~,~] = svd(XX);
	% Average all mode permutations to preserve tensor symmetry.
	noise = randn(nn, nn, nn);
	AA = apply_rotation123(DD, Ust) + sig .* noise;
	AA = AA / norm(AA(:));

	%% Apply methods 
	[~, mets_cyclic] = diag_jacobi_cyclic(AA, paras);
	[~, mets_random] = diag_jacobi_random(AA, paras);
	[~, mets_ggrad] = diag_jacobi_greedy_grad_v2(AA, paras);
	[~, mets_ggain] = diag_jacobi_greedy_gain_v2(AA, paras);
	[~, mets_ggrad2] = diag_jacobi_greedy_grad_v3(AA, paras);

	% Collect metrics 
	mets_cyclic_objErrVec = [mets_cyclic_objErrVec; mets_cyclic.objErrVec];
	mets_random_objErrVec = [mets_random_objErrVec; mets_random.objErrVec];
	mets_ggrad_objErrVec = [mets_ggrad_objErrVec; mets_ggrad.objErrVec];
	mets_ggrad2_objErrVec = [mets_ggrad2_objErrVec; mets_ggrad2.objErrVec];
	mets_ggain_objErrVec = [mets_ggain_objErrVec; mets_ggain.objErrVec];
    
	mets_cyclic_timeVec = [mets_cyclic_timeVec; mets_cyclic.timeVec];
	mets_random_timeVec = [mets_random_timeVec; mets_random.timeVec];
	mets_ggrad_timeVec = [mets_ggrad_timeVec; mets_ggrad.timeVec];
	mets_ggrad2_timeVec = [mets_ggrad2_timeVec; mets_ggrad2.timeVec];
	mets_ggain_timeVec = [mets_ggain_timeVec; mets_ggain.timeVec];

end




% ------ Plotting ------ %

% Plot all methods
fig = figure('Color', 'w', 'Position', [100 100 1400 500]);

ax1 = subplot(1,2,1);
plot(cumsum(mean(mets_cyclic_timeVec)), mean(mets_cyclic_objErrVec), lineSpec{1}, 'Color', colorSpec{1}, 'DisplayName', 'Cyclic')
hold on
plot(cumsum(mean(mets_random_timeVec)), mean(mets_random_objErrVec), lineSpec{2}, 'Color', colorSpec{2}, 'DisplayName', 'Random')
plot(cumsum(mean(mets_ggrad_timeVec)), mean(mets_ggrad_objErrVec), lineSpec{3}, 'Color', colorSpec{3}, 'DisplayName', 'Jacobi-G-max')
plot(cumsum(mean(mets_ggrad2_timeVec)), mean(mets_ggrad2_objErrVec), lineSpec{3}, 'Color', colorSpec{3}, 'DisplayName', 'Jacobi-G')
plot(cumsum(mean(mets_ggain_timeVec)), mean(mets_ggain_objErrVec), lineSpec{4}, 'Color', colorSpec{4}, 'DisplayName', 'Gain greedy')
xlabel('Computational time')
ylabel('Off-diagonal error')
legend('show', 'Interpreter', 'latex', 'Location', 'northeast', 'FontSize', 16)

ax2 = subplot(1,2,2);
plotMinMaxShade(mean(mets_cyclic_objErrVec), min(mets_cyclic_objErrVec), max(mets_cyclic_objErrVec), lineSpec{1}, colorSpec{1});
hold on
plotMinMaxShade(mean(mets_random_objErrVec), min(mets_random_objErrVec), max(mets_random_objErrVec), lineSpec{2}, colorSpec{2});
plotMinMaxShade(mean(mets_ggrad_objErrVec), min(mets_ggrad_objErrVec), max(mets_ggrad_objErrVec), lineSpec{3}, colorSpec{3});
plotMinMaxShade(mean(mets_ggrad2_objErrVec), min(mets_ggrad2_objErrVec), max(mets_ggrad2_objErrVec), lineSpec{3}, colorSpec{3});
plotMinMaxShade(mean(mets_ggain_objErrVec), min(mets_ggain_objErrVec), max(mets_ggain_objErrVec), lineSpec{4}, colorSpec{4});
xlabel('Iteration')
ylabel('Off-diagonal error')
grid off

% Fonts and line widths
set([ax1 ax2], 'FontSize', 18);
set(findall(fig, 'Type', 'text'), 'FontSize', 20);
set(findall(fig, 'Type', 'line'), 'LineWidth', 2);

% Match horizontal and vertical limits
yl = [min(ax1.YLim(1), ax2.YLim(1)), max(ax1.YLim(2), ax2.YLim(2))];
set([ax1 ax2], 'YLim', yl);

% Save in a figs folder beside this script
if savebool
    [scriptDir, scriptName] = fileparts(mfilename('fullpath'));
    figDir = fullfile(scriptDir, 'figs');
    if ~isfolder(figDir)
        mkdir(figDir);
    end

    filename = fullfile(figDir, ...
        sprintf('%s_nn%d_sig%g', scriptName, nn, sig));

    savefig(fig, [filename '.fig']);
    exportgraphics(fig, [filename '.png'], 'Resolution', 600);
end









