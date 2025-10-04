function [output] = testR2(data, x, y, W, Zs, test)
% Test sets returned by R1 to see if R2 also holds.
% INPUT
% data ... connectionmatrix (first come n-2 observed covariates, then
% variables x,y, then the hidden variables), or data on the same variables
% nobs ... number of observed variables
% W  ... maximal size of conditioning set in independence test
% test ... "fisher" for fisher's z, dsep for dseparation.
%
% OUTPUT
% a strucutre
%  x = nobs-1;
%  y = nobs; % outcome
%  W = 1:nobs-2; % covariates
fprintf('Entering R2 with X=%d, Y=%d\n', x, y)

nZs = size(Zs,1);
pvals = nan(nZs,1);
for iT = 1:nZs

    curW = W(iT);
    curZ = Zs{iT};
    % x || y| z
    pvals(iT,1) = getpvalue(data, x, y, curZ, test);
     % x || w| z
    pvals(iT, 2) = getpvalue(data, x, curW, curZ, test);
end


end

%-------------------------------------------------------------------------------
function pvalue = getpvalue(data, x, y, cond, test)

switch test
    case 'dsep'
        pvalue=dseparated(data, x, y, cond);
    case 'fisher'
        pvalue=fisherd(x, y,cond, data);
end
end