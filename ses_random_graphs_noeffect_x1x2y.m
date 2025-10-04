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
commonthres =0.05;
thresdep = 0.01; thresind = 0.1;
test ='fisher';

% graph parameters
nobs=10; nhid=5;nvar =nobs+nhid;
x1 = nobs-2; x2 = nobs-1; y= nobs;
maxK = nvar-2;



% initialize to save results
timeBuild = nan(runs, len_samp);
timeCombine = nan(runs, len_samp);
timeFCI = nan(runs, len_samp);


genSkel = cell(runs,1);
genOrder = cell(runs,1);
adjsets = cell(runs, 1);
simOut = cell(runs, 1);
outs{runs,len_samp} = nan;


[tpC, fpC, tprC, tpB, fpB, tprB, tpF, fpF, tprF, tpC2, fpC2, tprC2, tpB2, fpB2, tprB2,...
    buildeffect, combineeffect, buildeffect2, combineeffect2, fcieffect]= deal(nan(runs, len_samp));
fcihaseffect = false(runs, len_samp);
gteffect = nan(runs, 1);

% data simulation stuff
para_gen = struct('indegree', 3, 'prob0', 0, 'prob_conf', 0, ... 
               'datatype', 'Gauss', 'parminmax' ...
               , [0.1, 1.5], 'errminmax', [0.1, 1], 'states', [], 'admissible', 0);

savefile = sprintf('Results/random_no_x1x2y_nvars_%d_parminmax_%.3g_%.3g_errminmax_%.3g_%.3g.mat', ...
   nvar, para_gen.parminmax(1),para_gen.parminmax(2), para_gen.errminmax(1), para_gen.errminmax(2));
t =tic;

for irun =1 :runs
    fprintf('----------Run %d----------\n', irun) 

    [B_skel, p] = genSkeleton_xy2(nobs, nhid, para_gen.indegree, para_gen.prob0, para_gen.prob_conf,  para_gen.admissible);
    k = [nobs+1:nvar,p]; % to permute B_skel to lower triangular B_skel_tri
   
    genSkel{irun} = B_skel; %genSkel_no_x2{i} = B_skel_nox2;
    genOrder{irun} = k;
    fprintf('model generated\n');

    % generate all data, find ground truth pag
    [D, Bp, cp, ep,covtrue] = genData_gauss(B_skel, k, nobs, nhid, samples(len_samp), para_gen.parminmax, para_gen.errminmax);
    fprintf('data generated\n');
    simOut{irun} = D;

    gtpag = Tetrad_wrapper('graphbg', 'fci', B_skel, nobs, nhid, 'continuous', 0.05, false, false);
    pagsets =  pcalgAdjustmentSets(gtpag, [x1 x2], y, 'pag', 'minimal');delete('rOut.txt')
    gtGAC(irun) = ~isempty(pagsets); % if there is a set discoverable by GAC
            

    for iS =1:len_samp
        ns = samples(iS);
        data = D(:, 1:ns)';    covmat = cov(data);

        % run build
        t0 = tic;
        outB = R1BuildRunTests(data, x1, x2, y, nobs, test);
        buildsets = R1BuildGetZs(outB, commonthres, commonthres);
        timeBuild(irun, iS) = toc(t0);
        [tpB(irun,iS), fpB(irun,iS) , tprB(irun,iS), isTPCB{irun,iS}]= evaluateTPFP(buildsets, x1,x2, y, B_skel);
        buildeffect(irun,iS) = calculate_causal_effect(covmat, x1, x2, y, buildsets);
    
        % run Build two Thresholds
        buildsets2 = R1BuildGetZs(outB, thresdep, thresind);
        [tpB2(irun,iS), fpB2(irun,iS) , tprB2(irun,iS), isTPCB2{irun}]= evaluateTPFP(buildsets2, x1,x2, y, B_skel);
        buildeffect2(irun,iS) = calculate_causal_effect(covmat, x1, x2, y, buildsets2);
    
    
        % % run Combine
        % t0 = tic;
        % outx1 = R1(data, nobs, x1, y, 1:nobs-3, nobs-3, test);
        % outx2 = R1(data, nobs, x2, y, [1:nobs-3 x1],  nobs-3, test);
        % combinesets= R1Combine(x1, x2, y, outx1, outx2, nobs, commonthres, commonthres, data, test);
        % timeCombine(irun, iS) = toc(t0);
        % [tpC(irun,iS), fpC(irun,iS), tprC(irun,iS), isTPCC{irun}]= evaluateTPFP(combinesets, x1,x2, y, B_skel);
        % combineeffect(irun,iS) = calculate_causal_effect(covmat, x1, x2, y, combinesets);
        % 
        %  % run Combine2
        % combinesets2= R1Combine(x1, x2, y, outx1, outx2, nobs, thresdep, thresind, data, test);
        % [tpC2(irun,iS), fpC2(irun,iS), tprC2(irun,iS), isTPCC2{irun,iS}]= evaluateTPFP(combinesets2, x1,x2, y, B_skel);
        % combineeffect2(irun,iS) = calculate_causal_effect(covmat, x1, x2, y, combinesets2);
    
        %run FCI
        t0 = tic;
        pag = Tetrad_wrapper('databg', 'fci', data, nobs, nhid, 'continuous', 0.05, false, false);      
        fcisets =  pcalgAdjustmentSets(pag, [x1 x2], y, 'pag', 'all'); delete('rOut.txt')

        if pag(y, x2) ==3 ||  pag(y, x1)==3 % if x1->y or x2->y
            fcihaseffect(irun, iS)= 1;
        end
        timeFCI(irun, iS) = toc(t0);


        [tpF(irun,iS), fpF(irun,iS), tprF(irun,iS), isTPCF{irun, iS}]= evaluateTPFP(fcisets, x1,x2, y, B_skel);
        fcieffect(irun,iS) = calculate_causal_effect(covmat, x1, x2, y, fcisets);
        alleffect(irun, iS) = calculate_causal_effect(covmat, x1, x2, y, 1:nobs-3);
    
        % calculate effects
        gtadjSet= findGtAdjustmentSet(B_skel, x1, x2, y, nobs);
        delete('rOut.txt')
        if isempty(gtadjSet)
            gteffect(irun) = nan;
        else 
            gteffect(irun) = calculate_causal_effect(covtrue, x1, x2, y, gtadjSet);
        end
        gtadjSets{irun} = gtadjSet;
        nanmean([tprC(:, iS) tprC2(:, iS) tprB(:,iS), tprB2(:, iS) tprF(:, iS)])
    end
end

toc(t)
save(savefile);

%%
close all
figure('Position', [100, 100, 1200, 400]);  % Wider layout

% Decision: O no effect, 1 don't know, 
decB = ~~(tpB+fpB);
decB2 = ~~(tpB2+fpB2);
decFCI = ~~(tpF+fpF); % take into account fcihaseffect

allData = cat(3, decB, decB2,  decFCI);
for i = 1:3  % for each sample size
    subplot(1,3,i); hold on;
    data_i= allData(:, :, i);
    data_i = [sum(data_i==0);sum(data_i==1);sum(data_i==2)]';
    % Stacked bar plot for number of decisions
    bar(data_i, 'stacked');
end

% Add labels
xlabel('Group');
ylabel('Value');
title('Stacked Bar Plot Example');
legend({'maybe', 'yes', 'no'}, 'Location', 'northeast');



%%
% Each method effect matrix has 3 columns: [n=100, n=1000, n=5000]

% Combine all into one big 3D matrix: [N x 5 methods x 3 sample sizes]
% method order: Combine-single, Combine-mixed, Build-single, Build-mixed, FCI

allData = cat(3, ...
    [tprC(:,1), tprC2(:,1), tprB(:,1), tprB2(:,1), tprF(:,1)], ...
    [tprC(:,2), tprC2(:,2), tprB(:,2), tprB2(:,2), tprF(:,2)], ...
    [tprC(:,3), tprC2(:,3), tprB(:,3), tprB2(:,3), tprF(:,3)]);

% Labels
methodLabels = {'Combine-single', 'Combine-mixed', ...
                'Build-single', 'Build-mixed', 'FCI'};
sampleSizes = {'n = 500', 'n = 1000', 'n = 5000'};

% --- Plot ---
figure('Position', [100, 100, 1200, 400]);  % Wider layout
tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');  % controls spacing

for i = 1:3  % for each sample size
    subplot(1,3,i); hold on;
    
    % Extract data: [N x 5 methods] for this sample size
    data = allData(:,:,i);
    
    % Plot boxplot
    boxplot(data, 'Labels', methodLabels, 'Widths', 0.5);

    means = mean(data, 1, 'omitnan');
    scatter(1:5, means, 50, 'd', 'k', 'filled');

    % adjust ylim
    dmin = min(data(:), [], 'omitnan');
    dmax = max(data(:), [], 'omitnan');
    yrange = dmax - dmin;
    margin = 0.05 * yrange;
    ylim([dmin - margin, dmax + margin]);
    
    title(['Sample Size: ', sampleSizes{i}]);

    xtickangle(30);
    ylabel('True Positive Rate');
    set(gca, 'FontSize', 11);
    box on;
end
sgtitle('True Positive Rates Across Sample Sizes', 'FontSize', 14, 'FontWeight', 'bold');
[folder, base, ~] = fileparts(savefile);
exportgraphics(gcf, fullfile(folder, [base '_tprs.pdf']), 'ContentType', 'vector');

%%
% Each method effect matrix has 3 columns: [n=100, n=1000, n=5000]
% Compute differences from ground truth
c_single = combineeffect - gteffect;      % [N x 3]
c_mixed  = combineeffect2 - gteffect;
b_single = buildeffect - gteffect;
b_mixed  = buildeffect2 - gteffect;
fci      = fcieffect - gteffect;

% Combine all into one big 3D matrix: [N x 5 methods x 3 sample sizes]
% method order: Combine-single, Combine-mixed, Build-single, Build-mixed, FCI
allData = cat(3, ...
    [c_single(:,1), c_mixed(:,1), b_single(:,1), b_mixed(:,1), fci(:,1)], ...
    [c_single(:,2), c_mixed(:,2), b_single(:,2), b_mixed(:,2), fci(:,2)], ...
    [c_single(:,3), c_mixed(:,3), b_single(:,3), b_mixed(:,3), fci(:,3)]);

% Labels
methodLabels = {'Combine-single', 'Combine-mixed', ...
                'Build-single', 'Build-mixed', 'FCI'};
sampleSizes = {'n = 500', 'n = 1000', 'n = 5000'};


% --- Plot ---
figure('Position', [100, 100, 1200, 400]);  % Wider layout

for i = 1:3  % for each sample size
    subplot(1,3,i); hold on;
    
    % Extract data: [N x 5 methods] for this sample size
    data = allData(:,:,i);
    
    % Plot boxplot
    boxplot(data, 'Labels', methodLabels, 'Widths', 0.5);
    % add means
    means = mean(data, 1, 'omitnan');
    scatter(1:5, means, 50, 'd', 'k', 'filled'); 
    % adjust ylim
    dmin = min(data(:), [], 'omitnan');
    dmax = max(data(:), [], 'omitnan');
    yrange = dmax - dmin;
    margin = 0.05 * yrange;
    ylim([dmin - margin, dmax + margin]);
    % Horizontal zero line
    yline(0, '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2);
    
    title(['Sample Size: ', sampleSizes{i}]);
    xtickangle(30);
    ylabel('Effect - Ground Truth');
    set(gca, 'FontSize', 11);
    box on;
end
sgtitle('Effect Differences Across Sample Sizes');
[folder, base, ~] = fileparts(savefile);
exportgraphics(gcf, fullfile(folder, [base '_effects.pdf']), 'ContentType', 'vector');





%%
