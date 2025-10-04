function isMinimal = testMinimality(Z, x, y, T, data, thresdep, thresind, test)
% Inputs:
% Z - Candidate adjustment set (vector of indices or variables)
% X - Set of exposures (e.g., {X1, X2})
% Y - Outcome (scalar or variable)
% T - Full adjustment set (superset of Z)
%
% Output:
% isMinimal - Boolean indicating if Z is a minimal adjustment set

% Initialize the result
isMinimal = true;
%fprintf('------------------Testing minimality of set %s---------------\n', num2str(Z))

if isempty(Z)
    pvals1 =  arrayfun(@(t) get_pvalue(7, t, [Z 5], data, test), setdiff(T, Z));
    pvals2 = arrayfun(@(t) get_pvalue(5, t, Z, data, test), setdiff(T, Z));
    if ~(all(pvals1>thresind) || all(pvals2>thresind))
       isMinimal= false;
      % fprintf('\t NOT minimal: Either %d dep %s given %s\n', y, num2str(setdiff(T, Z)), num2str([Z,x]))
       %           fprintf('\t \t or %d dep %s given %s\n', x, num2str(setdiff(T, Z)), num2str(Z))
       return;
    end
end
% Check each Z_i in Z
for i = 1:length(Z)
    Z_i = Z(i);
    Z_rest = setdiff(Z, Z_i);

    % Condition 1: X_i is not independent of Z_i given the rest of Z
   pval = get_pvalue(x, Z_i, Z_rest,data, test);
  % fprintf('\t testing condition 1: Independent(%d, %d |%s), pvalue =%.3f\n', x, Z_i, num2str(Z_rest), pval)
  % [isind, pval] =is_independent(x, Z_i, Z_rest,data, thresdep, test)
    if pval>thresind
      % fprintf('\t \t NOT minimal: %d ind %d given %s\n', x, Z_i, num2str(Z_rest))
        isMinimal = false;
        return; % Z is not minimal if this condition fails
    end

    % Condition 2: Y is not independent of Z_i given Z \ Z_i ∪ X
    pval =get_pvalue(y, Z_i, [Z_rest, x],data, test);
  % fprintf('\t testing condition 2: Independent(%d, %d |%s), pvalue =%.3f\n', y, Z_i, num2str([Z_rest x]), pval)
    if pval>thresind
      %  fprintf('\t \t NOT minimal: %d  ind %d given %s\n', y, Z_i, num2str([Z_rest x]))
        isMinimal = false;
        return; % Z is not minimal if this condition fails
    end
    if isempty(setdiff(T, Z))
        continue;
    else % else test Condition 3
      %  fprintf('Testing condition 3 for T= %s, Z=%s\n', num2str(T), num2str(Z))
       pvals1 = arrayfun(@(t) get_pvalue(y, t, [Z 5], data, test), setdiff(T, Z));
       pvals2 = arrayfun(@(t) get_pvalue(x, t, Z, data, test), setdiff(T, Z));

       if ~(all(pvals1>thresind) || all(pvals2>thresind))
           isMinimal= false;
       %    fprintf('NOT minimal: Either %d dep %s given %s\n', y, num2str(setdiff(T, Z)), num2str([Z,x]))
        %             fprintf('\t  or %d dep %s given %s\n', x, num2str(setdiff(T, Z)), num2str(Z))
           return;
       end
    end % end if isempty
end
end
            


function [isind, pvalue]  = is_independent(x, y, cond, data, thresdep, test)
isind=true;
switch test
    case 'dsep'
        pvalue=dseparated(data, x, y, cond);
    case 'fisher'
        pvalue=fisherd(x, y, cond, data);
end
if pvalue<thresdep;isind=false; end
end
