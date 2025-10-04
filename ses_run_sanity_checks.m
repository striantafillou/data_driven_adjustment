clear; clc;
addpath(genpath(pwd))
rmpath(genpath('trash'))

% This code applies R1build and R1combine with m-separations and tests if
% all sets found satisfy the adjustment criterion.
addpath(genpath(pwd));
runs =100;

genSkel = cell(runs,1);
genOrder = cell(runs,1);
adjsets = cell(runs, 1);
simOut = cell(runs, 1);
nobs =8; nhid=4;

nvar = nobs + nhid;
x1 =  nobs-2; % index of first treatment variable in D 
x2 = nobs-1; % index of second treatment variable in D
y = nobs; % index of y variable in D
test ='dsep';commonthres =0.05;
flag=true;
i=0;
nGraphs =0;
while nGraphs<100   
    i=i+1;
    fprintf('------------ run %d, nGraphs %d --------------- \n', i,nGraphs) 
    % ------------------------------------------------------------------------
    % generate Skeleton

   randseed = rand(1);
   para_gen = struct('indegree', 3 , 'prob0', 0.5, 'prob_conf', 0.5, ... 
               'datatype', 'Gauss', 'parminmax' ...
               , [0.5, 1.5], 'errminmax', [0.1, 1], 'states', [], 'admissible', 0);
    [B_skel, p] = genSkeleton_xy2(nobs, nhid, para_gen.indegree, para_gen.prob0, para_gen.prob_conf,  para_gen.admissible);

    k = [nobs+1:nvar,p]; % to permute B_skel to lower triangular B_skel_tri
    
   
    fprintf('model generated\n');
    % find gt Adjsets 
    gtpag = Tetrad_wrapper('graphbg', 'fci', B_skel, nobs, nhid, 'continuous', 0.05, false, false);
    pagsets =  pcalgAdjustmentSets(gtpag, [x1 x2], y, 'pag', 'all');
    
    outB = R1BuildRunTests(B_skel, x1, x2, y, nobs, test);
    buildsets = R1BuildGetZs(outB, commonthres, commonthres);
    if any(~ismember(buildsets, pagsets))
        fprint('Something is wrong-build\n');
        return;
    end
 
    outx1 = R1(B_skel, nobs, x1, y, 1:nobs-3, nobs-3, test);
    outx2 = R1(B_skel, nobs, x2, y, [1:nobs-3 x1],  nobs-3, test);
    combinesets= R1Combine(x1, x2, y, outx1, outx2, nobs, commonthres, commonthres, B_skel, test);
    if any(~ismember(combinesets, pagsets))
        fprint('Something is wrong-combine\n');
        return;
    end
    if ~isempty(buildsets)|~isempty(combinesets)
        nGraphs = nGraphs+1;
         genSkel{nGraphs} = B_skel; 
    genOrder{nGraphs} = k;
    end

end
