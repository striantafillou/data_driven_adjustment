function [dag, ordering] = randomdag_x1x2y(nobs, nhid,  maxParents, probeffect)
% function DAG = randomdag(nobs, nhid,  maxParents, probeffect)
% Generates a random dag over nobs+nhid+2treatment+outcome.
% variables where each variable has at most maxParents parents. (the number
% of parents for each node is drawn from uniformly from 1 to maxParents.
%
% Author: striant@csd.uoc.gr
% =======================================================================
% Inputs
% =======================================================================
% nVars                    = number of variables 
% maxParents               = nVars x 1 matrix with maximum number of
%                               parents per variable
% =======================================================================
% Outputs
% =======================================================================
% dag                      = adjacency matrix
% =======================================================================
nvars = nhid+nobs;
x1 = nvars-2; x2 = nvars-1; y=nvars;
dag = zeros(nvars);
obsord = randperm(nobs-3)+nhid;
ordering = [1:nhid obsord x1 x2 y];

for iVar = 1:nvars
    curVar = ordering(nvars+1-iVar);
    nParents = randsample(min([maxParents+1, nvars-iVar+1]), 1)-1;
    if nParents ==0
        continue;
    end
    parents = randsample(nvars-iVar, nParents)';
    dag(ordering(parents), curVar) =1;
end

if rand<probeffect
    dag(x1, y)=1;
else
    dag(x1, y)=0;
end


if rand<probeffect
    dag(x2, y)=1;
else 
    dag(x2, y)=0;
end

end

