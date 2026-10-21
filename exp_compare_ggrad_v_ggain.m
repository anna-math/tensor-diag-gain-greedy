%% Compare different sample sizes 

close all
clc
clear
addpath('utils');
rng(0, 'twister'); % Reproduce tensor generation and pair sampling

%% Parameters
nn = 50; % problem dimension
sig = 0; % noise level
paras.maxiter = 1000;
sampSizeVec = [nn (nn^2-nn)/2];
legendName = {'n', '\frac{n^2-n}{2}'};
lineSpec = {'g--', 'g-', 'k--', 'k-'};
colorSpec = {[0 158 115]/255, [0 158 115]/255, [0 0 0], [0 0 0]}; % Okabe-Ito palette
numTrials = 20;
savebool = true



fig = figure('Color', 'w', 'Position', [100 100 1400 500]);

ax1 = subplot(1,2,1);
ax2 = subplot(1,2,2);

%% Generate AA 
DD = zeros(nn, nn, nn);
idx = sub2ind([nn nn nn], 1:nn, 1:nn, 1:nn);
DD(idx) = randi(nn^3, nn, 1);
XX = randn(nn);
[Ust,~,~] = svd(XX);
% Average all mode permutations to preserve tensor symmetry.
noise = randn(nn, nn, nn);
noise = (noise + permute(noise, [1 3 2]) ...
    + permute(noise, [2 1 3]) + permute(noise, [2 3 1]) ...
    + permute(noise, [3 1 2]) + permute(noise, [3 2 1])) / 6;
AA = apply_rotation123(DD, Ust) + sig .* noise;
AA = AA / norm(AA(:));

for ss = 1:length(sampSizeVec)
	paras.samplesize = sampSizeVec(ss);

	mets_ggain_objErrVec = [];
	mets_ggain_timeVec = [];	
    mets_ggrad_objErrVec = [];
	mets_ggrad_timeVec = [];	

	for tt = 1:numTrials

        tt

		%% Apply methods 
		[~, mets_ggain] = diag_jacobi_greedy_gain_v2(AA, paras);
        [~, mets_ggrad] = diag_jacobi_greedy_grad_v2(AA, paras);

		% Collect metrics 
		mets_ggain_objErrVec = [mets_ggain_objErrVec; mets_ggain.objErrVec];
		mets_ggain_timeVec = [mets_ggain_timeVec; mets_ggain.timeVec];
		mets_ggrad_objErrVec = [mets_ggrad_objErrVec; mets_ggrad.objErrVec];
		mets_ggrad_timeVec = [mets_ggrad_timeVec; mets_ggrad.timeVec];
	end

	subplot(1,2,1)
	plot(cumsum(mean(mets_ggain_timeVec)), mean(mets_ggain_objErrVec), lineSpec{ss}, 'Color', colorSpec{ss}, 'DisplayName', "Gain greedy, $s = " + legendName{ss} + "$")
	hold on
    plot(cumsum(mean(mets_ggrad_timeVec)), mean(mets_ggrad_objErrVec), lineSpec{ss+2}, 'Color', colorSpec{ss+2}, 'DisplayName', "Gradient-based greedy, $s = " + legendName{ss} + "$")
	
	subplot(1,2,2);
	plotMinMaxShade(mean(mets_ggain_objErrVec), min(mets_ggain_objErrVec), max(mets_ggain_objErrVec),lineSpec{ss}, colorSpec{ss});
	hold on
    plotMinMaxShade(mean(mets_ggrad_objErrVec), min(mets_ggrad_objErrVec), max(mets_ggrad_objErrVec),lineSpec{ss+2}, colorSpec{ss+2});

end




% ------ Plotting ------ %

% Plot all methods
subplot(1,2,1)
xlabel('Computational time')
ylabel('Off-diagonal error')
legend('show', 'Interpreter', 'latex', 'Location','southwest', 'FontSize', 14)

subplot(1,2,2)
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









