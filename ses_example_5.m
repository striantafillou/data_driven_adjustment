clear; clc;
addpath(genpath(pwd));
rmpath('trash');

nobs=7; nhid=1;nvar =nobs+nhid;
x1 = nobs-2; x2 = nobs-1; y= nobs;
K = nvar-2;
thresdep = 0.01; thresind = 0.1;

B_skel = zeros(nobs+nhid);
% 1->5, 1->6, 1->7
B_skel(1, [5  6 7]) =1;
% 2->5, 4->6
B_skel(2, 5)=1; B_skel(4, 6)=1;
% 3->6, 3->7
B_skel(3, [6 7]) =1;
% 5->6, 5->7
B_skel(5, [6 7]) =1;
% 6->7
B_skel(6, 7)=1;  

B_skel = B_skel';
k = [8, 1, 2 , 3, 4 ,5, 6, 7];


gtpag = Tetrad_wrapper('graphbg', 'fci', B_skel, nobs, nhid, 'continuous', 0.05, false, false);
pagsets =  pcalgAdjustmentSets(gtpag, [x1 x2], y, 'pag', 'all');

outB = R1BuildRunTests(B_skel, x1, x2, y, nobs, 'dsep', true);
buildsets = R1BuildGetZs(outB, thresdep, thresind, true);


outx1 = R1R2(B_skel, nobs, x1, y, 1:nobs-3, nobs-3, 'dsep');
outx2 = R1R2(B_skel, nobs, x2, y, [1:nobs-3 x1],  nobs-3, 'dsep');
zscombine = R1Combine(x1, x2, y, outx1, outx2, nobs, thresdep, thresind, B_skel, 'dsep', false);
printsets(zscombine)

zscombine2 = R1Combine(x1, x2, y, outx1, outx2, nobs, thresdep, thresind, B_skel, 'dsep', true);

printsets(zscombine2)
% whichZx1 = find(outx1.pval_dep<thresdep & outx1.pval_ind>thresind);
% for iZ = whichZx1'
%     fprintf("Set W:%d, Z:%s\n", outx1.R1_w(iZ), num2str(outx1.R1_Z{iZ}))
% end
% 
% whichZx2 = find(outx2.pval_dep<thresdep & outx2.pval_ind>thresind);
% for iZ = whichZx2'
%     fprintf("Set W:%d, Z:%s\n", outx2.R1_w(iZ), num2str(outx2.R1_Z{iZ}))
% end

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


% graph stuff

nobs=7; nhid=1;nvar =nobs+nhid;
x1 = nobs-2; x2 = nobs-1; y= nobs;
maxK = nobs-2;

B_skel = zeros(nobs+nhid);
% 1->5, 1->6, 1->7
B_skel(1, [5  6 7]) =1;
% 2->5, 4->6
B_skel(2, 5)=1; B_skel(4, 6)=1;
% 3->6, 3->7
B_skel(3, [6 7]) =1;
% 5->6, 5->7
B_skel(5, [6 7]) =1;
% 6->7
B_skel(6, 7)=1;  

B_skel = B_skel';
k = [8, 1, 2 , 3, 4 ,5, 6, 7];

% algorithms
algs ={'Build-single','Build-mixed', 'Combine', 'Combine+R2', 'FCI'};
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
para_gen = struct('indegree', 3, 'prob0', 0.5, 'prob_conf', 0.5, ... 
               'datatype', 'Gauss', 'parminmax' ...
               , [0.1, 1.5], 'errminmax', [0.1, 1], 'states', [], 'admissible', 0);

savefile = sprintf('Results/example_5_parminmax_%.3g_%.3g_errminmax_%.3g_%.3g.mat', ...
   para_gen.parminmax(1),para_gen.parminmax(2), para_gen.errminmax(1), para_gen.errminmax(2));
t =tic;

for irun =1:runs
    fprintf('----------Run %d----------\n', irun) 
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

    gtpag = Tetrad_wrapper('graphbg', 'fci', B_skel, nobs, nhid, 'continuous', 0.05, false, false);
    gtpagsets =  pcalgAdjustmentSets(gtpag, [x1 x2], y, 'pag', 'minimal');delete('rOut.txt')
    if gtpag(y, x2) ==3 ||  gtpag(y, x1)==3 % if x1->y or x2->y
        if ~isempty(gtpagsets) % causal effect, set
            gtdec(irun) = 1;
        else % causal effect, no set
            gtdec(irun) = 0;
        end 
    else 
        gtdec(irun) = 2; % no effect
    end
    gteffect(irun) = Bp(y, x1)+Bp(y, x2);

    for iS =1:len_samp
        ns = samples(iS);
        data = D(:, 1:ns)';    covmat = cov(data);
   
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
        fprintf('Build   ')
        printsets(buildsets);

    
        % run Build + R2
        ialg =2;
        buildsets2 = R1BuildGetZs(outB, commonthres, commonthres, true);
        %buildsets2 = R1BuildGetZs(outB, thresdep, thresind);
        [tp(irun,iS, ialg), fp(irun,iS, ialg) , tpr(irun,iS, ialg), isTPCB{irun,iS, ialg}]= evaluateTPFP(buildsets2, x1,x2, y, B_skel);
        effects(irun,iS,ialg) = calculate_causal_effect(covmat, x1, x2, y, buildsets2);
        if ~isempty(buildsets2)
             dec(irun, iS, ialg) = 1;
        end
        fprintf('Build+R2 ')
        printsets(buildsets2);


        ialg =3;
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

        % Combine+R2
        ialg =4;
        t0=tic;
        combinesets2 = R1Combine(x1, x2, y, outx1, outx2, nobs, commonthres, commonthres, data, test, true);
        times(irun, iS,ialg) = toc(t0);
        [tp(irun,iS, ialg), fp(irun,iS, ialg) , tpr(irun,iS, ialg), isTPCB{irun,iS, ialg}]= evaluateTPFP(combinesets2, x1,x2, y, B_skel);
        effects(irun,iS,ialg) = calculate_causal_effect(covmat, x1, x2, y, combinesets2);
        if ~isempty(combinesets2)
             dec(irun, iS, ialg) = 1;
        end
        fprintf('Combine +R2 ')
        printsets(combinesets2);



        ialg =5;
        t0 = tic;
        pag = Tetrad_wrapper('databg', 'fci', data, nobs, nhid, 'continuous', 0.05, false, false);      
        fcisets =  pcalgAdjustmentSets(pag, [x1 x2], y, 'pag', 'all'); delete('rOut.txt')
        times(irun, iS,ialg) = toc(t0);

        if pag(y, x2) ==3 ||  pag(y, x1)==3 % if x1->y or x2->y
            if ~isempty(fcisets) % causal effect, set
                dec(irun, iS, ialg) = 1;
            else % causal effect, no set
                dec(irun, iS, ialg) = 0;
            end 
        else 
            dec(irun, iS, ialg) = 2; % no effect
        end
        fprintf('FCIsets ')
        printsets(fcisets);    
        times(irun, iS, ialg) = toc(t0);
        [tp(irun,iS, ialg), fp(irun,iS, ialg) , tpr(irun,iS, ialg), isTPCB{irun,iS, ialg}]= evaluateTPFP(fcisets, x1,x2, y, B_skel);
        effects(irun,iS, ialg) = calculate_causal_effect(covmat, x1, x2, y, fcisets);
    
    end
end

toc(t)
save(savefile);

%%
[folder, base, ~] = fileparts(savefile);


close all
methodLabels = algs;
sampleSizes = {'n = 100', 'n = 1000', 'n = 10000'};
pdfFile = fullfile(folder, [base '_combined.pdf']);

fig = figure('Position', [100, 100, 1400, 1200]);
t = tiledlayout(3, nAlgs, 'Padding', 'compact', 'TileSpacing', 'compact');
title(t, 'Combined Results', 'FontSize', 16, 'FontWeight', 'bold');

% --- 1. Decisions (Row 1: tiles 1–5) ---
for i = 1:nAlgs
    nexttile(t, i); % i = 1..5
    hold on;
    data_i = dec(:, :, i);
    data_i = [sum(data_i==0); sum(data_i==1); sum(data_i==2)]';
    bar(data_i, 'stacked');
    xlabel(algs{i});
    if i == 1
        ylabel('Count');
    end
    if i == 3
        legend({'maybe', 'yes', 'no'}, 'Location', 'northeast', 'FontSize', 8);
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