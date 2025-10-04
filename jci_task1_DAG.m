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
probeffect =1;
savefile = sprintf('Results/randomdags_nvars_%d_indegree_%d_probeffect_%d_task1_DAG.mat', nvar, maxParents, probeffect);
%
t =tic;
irun =1;
while irun <= runs
    fprintf('----------Run %d----------\n', irun) 
    

   % [B_skel, p] = genSkeleton_xy2_modified(nobs, nhid, para_gen.indegree, para_gen.prob0, 0);
    %k = p;%[nobs+1:nvar,p]; % to permute B_skel to lower triangular B_skel_tri
    dag= randomdag_x1x2y(nobs, nhid, maxParents, probeffect);
    final_order = [nhid+1:nvar 1:nhid]; % put hidden in the end
    dag = dag(final_order, final_order);
    B_skel = dag';

    genSkel{irun} = B_skel; %genSkel_no_x2{i} = B_skel_nox2;
    fprintf('model generated\n');

    % generate all data, find ground truth pag
   % [D, Bp, cp, ep,covtrue] = genData_gauss(B_skel, k, nobs, nhid, samples(len_samp), para_gen.parminmax, para_gen.errminmax);
    [nodes, ~, ordering] = dag2randBN(dag, 'linear');
    D = simulateLinearData(nodes, samples(len_samp), ordering);
    fprintf('data generated\n');
    simOut{irun} = D;

    % find ground truth decision, pag
    gtpag = Tetrad_wrapper('graphbg', 'fci', B_skel, nobs, nhid, 'continuous', commonthres, false, false);
    gtpagsets =  pcalgAdjustmentSets(gtpag, [x1 x2], y, 'pag', 'minimal');delete('rOut.txt')

    dagsets  = pcalgAdjustmentSets(dag, [x1 x2], y, 'dag', 'all');delete('rOut.txt')
    if  ~any(sum(dagsets(:, nobs+1:nvar),2)==0)
        printsets(dagsets)
         continue;
    else
         fprintf('Run %d\n', irun)
         dagsetind = find(sum(dagsets(:, nobs+1:nvar),2)==0, 1);
         printsets(dagsets(dagsetind, :))
    end
    %if  isempty(gtpagsets)
    %     continue;
    % else
    %     fprintf('Run %d\n', irun)
    %     printsets(gtpagsets)
    % end

    
    gtdec(irun) = getdecisionPag(gtpag, gtpagsets, x1, x2, y);
    
    gtGAC(irun) = ~isempty(gtpagsets); % if there is a set discoverable by GAC

    Bp_= zeros(1, nvar);
    Bp_(nodes{y}.parents) = nodes{y}.beta;
    gteffect(irun) = Bp_(x1)+Bp_(x2);
    disp(gteffect(irun))
       

    for iS =1:len_samp
        ns = samples(iS);
        data = D(1:ns, :); covmat = cov(data);
       % data = D(:, 1:ns)';    covmat = cov(data);

        % run build
        ialg =1;
        t0 = tic;
        outB = R1BuildRunTests(data, x1, x2, y, nobs, test, true);
        buildsets = R1BuildGetZs(outB, commonthres, commonthres, false);
        times(irun, iS,ialg) = toc(t0);
        [tp(irun,iS, ialg), fp(irun,iS, ialg) , tpr(irun,iS, ialg), isTPCB{irun,iS, ialg}]= evaluateTPFP(buildsets, x1,x2, y, B_skel);
        effects(irun,iS,ialg) = calculate_causal_effect(covmat, x1, x2, y, buildsets);
        if ~isempty(buildsets)
            dec(irun, iS, ialg) = 1;
        end
        fprintf('Build ')
        printsets(buildsets); 
    
        % % run Build + R2
        % ialg =2;
        % buildsets2 = R1BuildGetZs(outB, commonthres, commonthres, true);
        % %buildsets2 = R1BuildGetZs(outB, thresdep, thresind);
        % [tp(irun,iS, ialg), fp(irun,iS, ialg) , tpr(irun,iS, ialg), isTPCB{irun,iS, ialg}]= evaluateTPFP(buildsets2, x1,x2, y, B_skel);
        % effects(irun,iS,ialg) = calculate_causal_effect(covmat, x1, x2, y, buildsets2);
        % if ~isempty(buildsets2)
        %      dec(irun, iS, ialg) = 1;
        % end

        
        ialg =2;
        t0=tic;
        outx1 = R1R2(data, nobs, x1, y, 1:nobs-3, nobs-3, test);
        outx2 = R1R2(data, nobs, x2, y, [1:nobs-3 x1],  nobs-3, test);
        combinesets = R1Combine(x1, x2, y, outx1, outx2, nobs, commonthres, commonthres, data, test, false);
        times(irun, iS,ialg) = toc(t0);
        [tp(irun,iS, ialg), fp(irun,iS, ialg) , tpr(irun,iS, ialg), isTPCB{irun,iS, ialg}]= evaluateTPFP(combinesets, x1,x2, y, B_skel);
        effects(irun,iS,ialg) = calculate_causal_effect(covmat, x1, x2, y, combinesets);
        if ~isempty(combinesets)
             dec(irun, iS, ialg) = 1;
        end
        fprintf('Combine ')
        printsets(combinesets);    


        % ialg =4;
        % t0=tic;
        % combinesets2 = R1Combine(x1, x2, y, outx1, outx2, nobs, commonthres, commonthres, data, test, true);
        % times(irun, iS,ialg) = toc(t0);
        % [tp(irun,iS, ialg), fp(irun,iS, ialg) , tpr(irun,iS, ialg), isTPCB{irun,iS, ialg}]= evaluateTPFP(combinesets2, x1,x2, y, B_skel);
        % effects(irun,iS,ialg) = calculate_causal_effect(covmat, x1, x2, y, combinesets2);
        % if ~isempty(combinesets2)
        %      dec(irun, iS, ialg) = 1;
        % end
        % fprintf('Combine +R2 ')
        % printsets(combinesets2);

       
    
        %run FCI
        ialg = 3;
        t0 = tic;
        pag = Tetrad_wrapper('databg', 'fci', data, nobs, nhid, 'continuous', 0.05, false, false);      
        fcisets =  pcalgAdjustmentSets(pag, [x1 x2], y, 'pag', 'all'); delete('rOut.txt')
        times(irun, iS, ialg) = toc(t0);
        [tp(irun,iS, ialg), fp(irun,iS, ialg) , tpr(irun,iS, ialg), isTPCB{irun,iS, ialg}]= evaluateTPFP(fcisets, x1,x2, y, B_skel);
       
        if pag(y, x2) ==2 ||  pag(y, x1)==2 % if x1<-*y or x2<-*y no effect, no set
            dec(irun, iS, ialg) = 2;
            effects(irun,iS, ialg) = 0; 
        elseif pag(y, x2) ==3  || pag(y, x1) ==3 % else if x1->y or x2->y
            if ~isempty(fcisets) % causal effect, set
                dec(irun, iS, ialg) = 1;
                effects(irun,iS, ialg) = calculate_causal_effect(covmat, x1, x2, y, fcisets);
            else  % causal effect, no set % 
                dec(irun, iS, ialg) = 0;
                effects(irun,iS, ialg) = 0;
            end
        elseif pag(y, x2) ==0  && pag(y, x1) ==0 % no effect, set?
            if ~isempty(fcisets) % no causal effect, set
                dec(irun, iS, ialg) = 3;
                effects(irun,iS, ialg) = 0;
            else  % causal effect, no set % 
                dec(irun, iS, ialg) = 2;
                effects(irun,iS, ialg) = 0;
            end     
        end
        printedgesmcg(gtpag([x1 x2 y], [x1 x2 y]));

        printedgesmcg(pag([x1 x2 y], [x1 x2 y]));
        fprintf('Dec FCI: %d, Effect: %.2f\n', dec(irun, iS, ialg), effects(irun, iS, ialg))
    
    end
    squeeze(nanmean(tpr))
    irun=irun+1;

end

toc(t)
save(savefile);

%%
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

xlabels = {'100', '1000', '10000', 'oracle'};  % These match the 4 bars per tile

for i = 1:nAlgs
    nexttile(t1);
    hold on;
    
    % Prepare data
    data_i = [dec(:, :, i) gtdec];
    tpr_i = [tpr(:, :, i) gtdec];
    data_i = [sum(data_i==1 &tpr_i>0); sum(data_i==1 &tpr_i==0);sum(data_i>1); sum(data_i==0);]';  % 4x4 matrix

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
    for k = 1:4  % for each group of stacked bars (100, 1000, 10000, oracle)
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
