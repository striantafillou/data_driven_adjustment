%%
clear; clc;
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
nobs=13; nhid=5;nvar =nobs+nhid;
x1 = nobs-2; x2 = nobs-1; y= nobs;
maxK = nobs-2;

% algorithms
algs ={'Build-single','Build + Extra tests', 'Combine-single', 'Combine + Extra Tests', 'FCI'};
nAlgs = length(algs);

% initialize to save results
times= nan(runs, len_samp, nAlgs);
[tp, fp, tpr, effects]= deal(nan(runs, len_samp, nAlgs));
dec = zeros(runs, len_samp, nAlgs);
[gteffect, gtdec, gtGAC]= deal(nan(runs, 1));

% initialize to save simulations
genSkel = cell(runs,1);
genOrder = cell(runs,1);
adjsets = cell(runs, 1);
simOut = cell(runs, 1);
outs{runs,len_samp} = nan;


% data simulation stuff
para_gen = struct('indegree', 3, 'prob0', 0, 'prob_conf', 1, ... 
               'datatype', 'Gauss', 'parminmax' ...
               , [0.1, 1.5], 'errminmax', [0.1, 1]);

savefile = sprintf('Results/randomdags_nvars_%d_indegree_%d_ce_%d.mat', nvar, para_gen.indegree, 1-para_gen.prob0);
%

load(savefile)%
%
[folder, base, ~] = fileparts(savefile);

algs ={'Build-single','Build + Extra tests', 'Combine-single', 'Combine + Extra Tests', 'FCI'};

close all
methodLabels = algs;
sampleSizes = {'n = 100', 'n = 1000', 'n = 10000'};
pdfFile = fullfile(folder, [base '_combined.pdf']);

fig = figure('Position', [100, 100, 1400, 1200]);
t = tiledlayout(3, nAlgs, 'Padding', 'compact', 'TileSpacing', 'compact');
if para_gen.prob0 ==0
    title(t, 'Results, Causal Effect', 'FontSize', 16, 'FontWeight', 'bold');
elseif para_gen.prob0==1
    title(t, 'Results, No Causal Effect', 'FontSize', 16, 'FontWeight', 'bold');
end


% --- 1. Decisions (Row 1: tiles 1–5) ---
for i = 1:nAlgs
    nexttile(t, i); % i = 1..5
    hold on;
    data_i = [dec(:, :, i)];
    data_i = [sum(data_i==0); sum(data_i==1); sum(data_i>=2)]';
    bar(data_i, 'stacked');
    xlabel(algs{i});
    if i == 1
        ylabel('Count');
    end
    if i == 3
        legend({'maybe', 'yes', 'no', 'no, set'}, 'Location', 'northeast', 'FontSize', 8);
    end
    title(['Decisions - ' algs{i}]);
end


% --- 2. TPRs (Row 2: tiles 6, 7, 8) ---
for i = 1:3
    nexttile(t, nAlgs + i); % tiles 6, 7, 8
    hold on;
    data = squeeze(tpr(:, i, 1:nAlgs));
    boxplot(data, 'Labels', methodLabels, 'Widths', 0.5);
    scatter(1:nAlgs, mean(data, 1, 'omitnan'), 50, 'd', 'k', 'filled');
    ylim([0, 1]);
    title(['TPR - ' sampleSizes{i}]);
    ylabel('TPR');
    xtickangle(30);
    set(gca, 'FontSize', 10);
    box on;
end

% --- 3. Effect Differences (Row 3: tiles 11, 12, 13) ---

allData = effects(:, :, 1:nAlgs) - gteffect;
for i = 1:3
    nexttile(t, nAlgs*2 + i); % tiles 11, 12, 13
    hold on;
    data = squeeze(allData(:, i, :));
    boxplot(data, 'Labels', methodLabels, 'Widths', 0.5);
    scatter(1:nAlgs, mean(data, 1, 'omitnan'), 50, 'd', 'k', 'filled');
    ylim([-1, 1]);
    title(['Effect Diff - ' sampleSizes{i}]);
    ylabel('Effect Diff');
    xtickangle(30);
    set(gca, 'FontSize', 10);
    box on;
end

% --- Save as PDF ---
exportgraphics(fig, pdfFile, 'ContentType', 'vector');