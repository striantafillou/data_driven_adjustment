%% Task 1, exists admissible adjustment set
clear; clc;
addpath(genpath('/Users/striant/Dropbox/MATLAB/causal_graphs'))
addpath(genpath(pwd));
rmpath('trash');
warning('off', 'MATLAB:nearlySingularMatrix');
warning('off', 'MATLAB:singularMatrix');

% number of samples, runs
runs =100;
samples =[100 1000 10000];
len_samp = length(samples);

% thresholds, test
commonthres = 0.01;
thresdep = 0.01; thresind = 0.1;
test ='fisher';

% graph parameters
nobs=10; nhid=5;nvar =nobs+nhid;
x1 = nobs-2; x2 = nobs-1; y= nobs;
maxK = nobs-3;

% algorithms
algs ={'Build','Combine', 'FCI+GAC'};
nAlgs = length(algs);

% initialize to save results
times= nan(runs, len_samp, nAlgs);
[tp, fp, tpr, effects]= deal(nan(runs, len_samp, nAlgs));
dec = zeros(runs, len_samp, nAlgs);
[gteffect, gtdec, gtGAC]= deal(nan(runs, 1));

% initialize to save simulations
genSkel = cell(runs,1);
adjsets = cell(runs, 1);
simOut = cell(runs, 1);
outs{runs,len_samp} = nan;


% data simulation stuff
maxParents=3; 
probeffect =0;
savefile = sprintf('Results/randomdags_nvars_%d_indegree_%d_probeffect_%d_task3.mat', nvar, maxParents, probeffect);


load(savefile)

algs ={'R1 Build','R1 Combine', 'FCI+GAC'};
%
[folder, base, ~] = fileparts(savefile);


close all
methodLabels = algs;
sampleSizes = {'n = 100', 'n = 1000', 'n = 10000'};



% ----- 1. Decisions -----
fig1 = figure('Position', [100, 100, 1400, 400]);
t1 = tiledlayout(1, nAlgs, 'Padding', 'compact', 'TileSpacing', 'compact');

xlabels = {'100', '1000', '10000'};  % These match the 4 bars per tile

for i = 1:nAlgs
    nexttile(t1);
    hold on;
    
    % Prepare data
    data_i = [dec(:, :, i)]; %gtdec];
    tpr_i = [tpr(:, :, i)]; %gtdec];
    data_i = [sum(data_i==1 & tpr_i>0); sum(data_i==1 & tpr_i==0);sum(data_i>1); sum(data_i==0);]';  % 4x4 matrix

    % Plot stacked bar
    bh = bar(data_i, 'stacked');

    
    if i == 1
        ylabel('Count','FontSize', 30);
        legendHandles = bh;
    end
    
    % Set the stack component's colors
    bh(3).FaceColor = [0.8500 0.3250 0.0980];% RGB triplet for gray
    bh(2).FaceColor = [0.5 0.5 0.5];  % RGB triplet for gray
    bh(4).FaceColor = [0.9290    0.6940    0.1250];  % RGB triplet for gray

  %  bh(2).FaceColor = [0.5 0.5 0.5];  % RGB triplet for gray
    

    xticks([]);
    yticks([50, 100, 150, 200]);              % Set tick positions
    yticklabels({'50', '100', '150', '200'}); % Set corresponding labels   
    set(gca, 'FontSize', 20)
    title(algs{i}, 'FontSize', 30, 'Color', [0.2 0.2 0.2]);


    % Add labels inside bars
    for k = 1:3%4  % for each group of stacked bars (100, 1000, 10000, oracle)
        ySum = sum(data_i(k, :));
        if ySum > 0
            text(k+0.2, 10, xlabels{k}, ...
                 'HorizontalAlignment', 'left', ...
                 'VerticalAlignment', 'bottom', ...
                 'Rotation', 90, ...
                 'FontSize', 30, ...
                 'FontWeight', 'bold', ...
                 'Color', 'white');
        end
        % if k<4
        %  text(k-0.2, 180, num2str(isGT(k)), ...
        %          'VerticalAlignment', 'bottom', ...
        %          'FontSize', 20, ...
        %          'Color', 'black');
        % end
    end
end

lgd = legend(legendHandles, {'Correct Set', 'None Correct', 'Negative', 'Unknown'}, ...
    'Orientation', 'horizontal', ...
    'FontSize', 30);
lgd.Layout.Tile = 'south';
exportgraphics(fig1, fullfile(folder, [base '_decisions.pdf']), 'ContentType', 'vector');
%%
% ----- 3. Effect Differences -----
fig3 = figure('Position', [100, 100, 1400, 400]);
t3 = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
%title(t3, 'Effect Differences', 'FontSize', 16, 'FontWeight', 'bold');

allData = effects(:, :,:) - gteffect;

for i = 1:3
    nexttile(t3);
    hold on;
    data = squeeze(allData(:, :, i));
    boxplot(data, 'Labels', sampleSizes, 'Widths', 0.5);
    scatter(1:nAlgs, mean(data, 1, 'omitnan'), 50, 'd', 'k', 'filled');
    ylim([-2, 2]);
    title(algs{i}, 'FontSize', 30)
    ylabel('Bias', 'FontSize', 30);
    xtickangle(30);
    set(gca, 'FontSize', 20);
    box on;

    % numnotnan = squeeze(sum(~isnan(allData(:, i, :))));
    % yMax = max(data, [], 'all', 'omitnan');
    % yOffset = 0.1;
    % for j = 1:nAlgs
    %     text(j, 1.9, num2str(numnotnan(j)), ...
    %          'HorizontalAlignment', 'center', ...
    %          'FontSize', 25, 'Color', 'k');
    % end
end
exportgraphics(fig3, fullfile(folder, [base '_effectDiffs.pdf']), 'ContentType', 'vector');
