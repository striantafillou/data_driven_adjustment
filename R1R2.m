function [output] = R1R2(data, nobs, x, y, W, maxK, test)
% Find the causal effect by using R1 

% INPUT
% data ... connectionmatrix (first come n-2 observed covariates, then
% variables x,y, then the hidden variables), or data on the same variables
% nobs ... number of observed variables
% x, y, W: x, y, covariates
% maxK  ... maximal size of conditioning set in independence test
% test ... "fisher" for fisher's z, dsep for dseparation.
%
% OUTPUT
% a strucutre
%  x = nobs-1;
%  y = nobs; % outcome
%  W = 1:nobs-2; % covariates
fprintf('Entering R1 with X=%d, Y=%d\n', x, y)

% counter for each rule
cnt_R1 = 0;

% save Z and w, and p-values, and decision for given p-values
n_max_1 = getMaxNumberOfCondSets(length(W),maxK);
% in R1 can have subsets of nobs-2 variables in conditioning set Z
% if K=nobs-2, n_max_1 = 2^(nobs-2)
Z_R1_bin = false(n_max_1, nobs);
Z_R1 = cell(n_max_1,1);
w_R1= zeros(1, n_max_1);
[pval_wyz, pval_wyzx, pval_xyz, pval_xwz] = deal(zeros(n_max_1, 1));


% go through conditioning sets with increasing cardinality
for cardZ = 0:maxK
    if cardZ ==maxK
        continue;
    end
    %  fprintf('cardinality %d\n', cardZ)

    for iW = 1:length(W)
        w = W(iW);
        if w == nobs-2|| w == nobs-1 % W's cannot be X's
            %      fprintf('Skipping w=%d', w);
            continue;
        end
        %fprintf('\t testing W =%d,', w);
        % test R2 and R3
        allZs = getZsOfSizeCardZ(setdiff(W,w),cardZ);

        for i=1:size(allZs,1)
            Z = allZs{i};
            cnt_R1 = cnt_R1 + 1;

            % fprintf('\t z = [%s] \n', num2str(Z))

            % condition 1 R1: w not indep y given Z
            pval_wyz(cnt_R1) = getpvalue(data, w, y, Z, test);

          
            % condition 2 of R1: w indep y given Z and x
            pval_wyzx(cnt_R1) = getpvalue(data, w, y, [Z x], test);
    
            % condition 1 of R2: w indep y given Z and x
            pval_xyz(cnt_R1) = getpvalue(data, x, y, Z, test);


            % condition 2i of R2: w indep y given Z and x
            pval_xwz(cnt_R1) = getpvalue(data, w, x, Z, test);
          
            % if (cond1 && cond2 && stop_allowed) % R1 holds
            %   output = 1;
            %   return
            % end

            w_R1(cnt_R1) = w;
            Z_R1{cnt_R1} = Z;
            Z_R1_bin(cnt_R1, Z)= true;

        end % for i

    end % for w

end % for cardZ

% if (stop_allowed)
%     % non of the rules applied, so we make decision D3 (and that's all we
%     % want to know when "stop_allowed = 1")
%     output = 3;
%     return
% else
% return which indep. tests did hold and not hold
output = struct;

output.R1_w = w_R1(1:cnt_R1);
output.R1_Z = Z_R1(1:cnt_R1);
output.R1_Z_bin = Z_R1_bin(1:cnt_R1, :);
[output.pval_wyz, output.pval_wyzx, output.pval_xyz, output.pval_xwz] = ...
    deal(pval_wyz(1:cnt_R1), pval_wyzx(1:cnt_R1), pval_xyz(1:cnt_R1), pval_xwz(1:cnt_R1));
output.K = maxK;
end



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% -----------------------------------------------------------------------------
function n_max = getMaxNumberOfCondSets(n,K)

% when having n covariates that could be in conditioning set and using
% conditioning sets of up to size K, n_max is number of many conditioning
% sets I get when going through all of them

if (K > n)
    K = n;
end

n_max = 1; % empty conditioning set

for cardZ=1:K % size of conditioning set
    n_max = n_max + nchoosek(n,cardZ);
end

end
% -----------------------------------------------------------------------------
function allZs = getZsOfSizeCardZ(W,cardZ)

if (cardZ==0)
    allZs = cell(1);
else
    allZs = nchoosek(W,cardZ);
    allZs = mat2cell(allZs, ones(size(allZs,1),1));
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