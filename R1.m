function [output] = R1(data, nobs, x, y, W, maxK, test)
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
% 
% if ~exist('maxK')
%     maxK = length(W);
% end

% if ~exist('stop_allowed')
%   stop_allowed = 0;
% end


% counter for each rule
cnt_R1 = 0;

% save Z and w, and p-values, and decision for given p-values
n_max_1 = getMaxNumberOfCondSets(length(W),maxK);
% in R1 can have subsets of nobs-2 variables in conditioning set Z
% if K=nobs-2, n_max_1 = 2^(nobs-2)
Z_R1_bin = false(n_max_1, nobs);
Z_R1 = cell(n_max_1,1);
w_R1= zeros(1, n_max_1);
[pval_dep, pval_ind] = deal(zeros(n_max_1, 1));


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
            % fprintf('\t z = [%s] \n', num2str(Z))

            % condition 1 R1: w not indep y given Z
            %pval1 = dseparated(B, w, y, Z');
            %pval1=  fisherd(w, y, Z, data);
            pval1 = getpvalue(data, w, y, Z, test);

            % if (~cond1 && stop_allowed)
            %   % R1 cannot hold, continue
            %   continue
            % end

            % condition 2 of R1: w indep y given Z and x
            % cond2 = dseparated(B, w, y, [Z, x]');
            %pval2 =  fisherd(w, y, [Z x'], data);
            pval2 =  getpvalue(data, w, y, [Z x'], test);

            cnt_R1 = cnt_R1 + 1;
            %cond_R1(cnt_R1,1:2) = [cond1 cond2];

            % if (cond1 && cond2 && stop_allowed) % R1 holds
            %   output = 1;
            %   return
            % end

            w_R1(cnt_R1) = w;
            Z_R1{cnt_R1} = Z;
            Z_R1_bin(cnt_R1, Z)= true;

            pval_dep(cnt_R1) = pval1;
            pval_ind(cnt_R1) = pval2;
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
output.pval_dep = pval_dep(1:cnt_R1);
output.pval_ind = pval_ind(1:cnt_R1);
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