%% Baseline comparison across all four methods 
function exp_compare_fixed(nn,sig)
    close all

    addpath('utils');
    rng(0, 'twister'); % Reproduce tensor generation and pair sampling
    
    %% Parameters
    %nn = 100; % problem dimension
    %sig = 1; % noise level
    paras.maxiter = 3*nn^2;
    numTrials = 20;
    lineSpec = {'b', 'r', 'k-', 'g-'};
    colorSpec = {[0 114 178]/255, [213 94 0]/255, [0 0 0], [0 158 115]/255}; % Okabe-Ito palette
    savebool = true;
    
    mets_cyclic_objErrVec = [];
    mets_gred_objErrVec = [];
    mets_gmax_objErrVec = [];
    mets_gain_objErrVec = [];
    
    mets_cyclic_timeVec = [];
    mets_gred_timeVec = [];
    mets_gmax_timeVec = [];
    mets_gain_timeVec = [];
    
    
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
    AA = apply_rotation123(DD, Ust) + sig.*nn^2 .* noise;
    AA = AA / norm(AA(:));
    
    
    for tt = 1:numTrials
	    
    
	    %% Apply methods 
	    [~, mets_cyclic] = diag_jacobi_cyclic(AA, paras);
	    [~, mets_gred] = diag_jacobi_g(AA, paras);
	    [~, mets_gmax] = diag_jacobi_g_max(AA, paras);
	    [~, mets_gain] = diag_jacobi_gain(AA, paras);
    
	    % Collect metrics 
	    mets_cyclic_objErrVec = [mets_cyclic_objErrVec; mets_cyclic.objErrVec];
	    mets_gred_objErrVec = [mets_gred_objErrVec; mets_gred.objErrVec];
	    mets_gmax_objErrVec = [mets_gmax_objErrVec; mets_gmax.objErrVec];
	    mets_gain_objErrVec = [mets_gain_objErrVec; mets_gain.objErrVec];
        
	    mets_cyclic_timeVec = [mets_cyclic_timeVec; mets_cyclic.timeVec];
	    mets_gred_timeVec = [mets_gred_timeVec; mets_gred.timeVec];
	    mets_gmax_timeVec = [mets_gmax_timeVec; mets_gmax.timeVec];
	    mets_gain_timeVec = [mets_gain_timeVec; mets_gain.timeVec];
    
    end
    
    
    
    
    % ------ Plotting ------ %
    
    % Plot all methods
figTime = figure('Color', 'w', 'Position', [100 100 500 400]);

plotMinMaxShade(cumsum(mean(mets_cyclic_timeVec)),  mean(mets_cyclic_objErrVec), min(mets_cyclic_objErrVec), max(mets_cyclic_objErrVec), lineSpec{1}, colorSpec{1}, 'Cyclic')
hold on
plotMinMaxShade(cumsum(mean(mets_gred_timeVec)), mean(mets_gred_objErrVec), min(mets_gred_objErrVec), max(mets_gred_objErrVec), lineSpec{2}, colorSpec{2}, 'Jacobi-G')
plotMinMaxShade(cumsum(mean(mets_gmax_timeVec)), mean(mets_gmax_objErrVec), min(mets_gmax_objErrVec), max(mets_gmax_objErrVec), lineSpec{3}, colorSpec{3}, 'Jacobi-G-max')
plotMinMaxShade(cumsum(mean(mets_gain_timeVec)), mean(mets_gain_objErrVec), min(mets_gain_objErrVec), max(mets_gain_objErrVec), lineSpec{4}, colorSpec{4}, 'Gain greedy')
xlabel('Computation time (seconds)')
if(sig == 0.001)
    ylabel('Off-superdiagonal error')
end
if(nn == 50)
    %legend('show', 'Interpreter', 'latex', 'Location', 'northeast', 'FontSize', 16)
    xlim([0, 0.6])
else
    xlim([0, 14])
end
grid off
ax1 = gca;



figIter = figure('Color', 'w', 'Position', [650 100 500 400]);

plotMinMaxShade(1:length(mean(mets_cyclic_objErrVec)), mean(mets_cyclic_objErrVec), min(mets_cyclic_objErrVec), max(mets_cyclic_objErrVec), lineSpec{1}, colorSpec{1},'');
hold on
plotMinMaxShade(1:length(mean(mets_gred_objErrVec)), mean(mets_gred_objErrVec), min(mets_gred_objErrVec), max(mets_gred_objErrVec), lineSpec{2}, colorSpec{2}, '');
plotMinMaxShade(1:length(mean(mets_gmax_objErrVec)), mean(mets_gmax_objErrVec), min(mets_gmax_objErrVec), max(mets_gmax_objErrVec), lineSpec{3}, colorSpec{3}, '');
plotMinMaxShade(1:length(mean(mets_gain_objErrVec)), mean(mets_gain_objErrVec), min(mets_gain_objErrVec), max(mets_gain_objErrVec), lineSpec{4}, colorSpec{4}, '');
yscale log
xlabel('Iteration')
if(sig == 0.001)
    ylabel('Off-superdiagonal error')
end
xlim([0, paras.maxiter])
grid off
ax2 = gca;
    
    % Fonts and line widths
    set([ax1 ax2], 'FontSize', 18);
    set(findall([figTime figIter], 'Type', 'text'), 'FontSize', 20);
    set(findall([figTime figIter], 'Type', 'line'), 'LineWidth', 2);
    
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
    
        savefig(figTime, [filename '_cputime.fig']);
        exportgraphics(figTime, [filename '_cputime.png'], 'Resolution', 600);
        savefig(figIter, [filename '_iterations.fig']);
        exportgraphics(figIter, [filename '_iterations.png'], 'Resolution', 600);
    end
    
    





end

