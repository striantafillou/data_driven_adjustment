function out = R1Combine_dsep(B, x1, x2, y, outx1, outx2, thresdep, thresind, nobs)
    zs = [];
    whichZ1 =find(outx1.pval_dep<thresdep & outx1.pval_ind>thresind);
    whichZ2 =find(outx2.pval_dep<thresdep & outx2.pval_ind>thresind);
    W1s = outx1.R1_w(whichZ1);
    W2s = outx2.R1_w(whichZ2);

    

    if isempty(whichZ1)||isempty(whichZ2)
        fprintf('Rule not applicable\n')
    else % if R1 is applicable
        T1mins = findMinimalSetsOptimized(outx1.R1_Z_bin(whichZ1, :));
        T1mins = unique(T1mins,'rows');
        T2mins =  findMinimalSetsOptimized(outx2.R1_Z_bin(whichZ2, :));
        T2mins = unique(T2mins,'rows');

        r1ccnt=0; % initialize findMinimal(outx1.R1_Z_bin(whichZ1, :)); counter

        nTs1 = size(T1mins,1);
        nTs2 = size(T2mins,1);
        maxCnt = nTs1*nTs2;
        zs = false(maxCnt, nobs);


        for iT1=1:nTs1
            curT1 = find(T1mins(iT1, :));
          %  fprintf('Testing set T1: [%s]\t', num2str(curT1))
            % empty sets are minimal by default, all others we must
            % check
            if isempty(curT1)
                curZ1 = curT1;
            else curZ1 = findMinimalDsep(x1, y, curT1, B);
            end
            for iT2=1:nTs2
            curT2 = find(T2mins(iT2, :));
            % empty sets are minimal by default, all others we must
            % check
            if isempty(curT2)
                curZ2 = curT2;
            else 
                curZ2 = findMinimalDsep(x2, y, curT2, B);
            end
            r1ccnt = r1ccnt+1;
            % remove the X's
            curZ1 = setdiff(curZ1, [x1 x2]);
            curZ2 = setdiff(curZ2, [x1 x2]);
            zs(r1ccnt, curZ1)=true;
            zs(r1ccnt, curZ2)=true;
            end
        end
        zs = zs(1:r1ccnt, :);
        out.zs = unique(zs, 'rows');
    end
end


function set = findMinimalDsep(x, y, t, B)

found=false;
set= t;
if testMinimalityDsep(t, x, y, t, B)
    found=true;
    set = t;
    return;
else 
    subsets = allSubsets(t);
    ind = 0;
    while ~found && ind <size(subsets, 1)-1
        ind=ind+1;
        if ~any(subsets(ind,:))
            curset =[];
        else
        curset = t(~~subsets(ind,:));
        end
        fprintf('Testing minimality of set %s\n', num2str(curset))
        if testMinimalityDsep(curset, x, y, curset, data) %test if this is correct
            found=true;
            set = curset;
            return;
        end
    end
end

end

function isMinimal = testMinimalityDsep(Z, X, Y, T, data)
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

    % Check each Z_i in Z
    for i = 1:length(Z)
        Z_i = Z(i);
        Z_rest = setdiff(Z, Z_i);

        % Condition 1: X_i is not independent of Z_i given the rest of Z
        for j = 1:length(X)
            if is_independent(X(j), Z_i, Z_rest,data)
                isMinimal = false;
                return; % Z is not minimal if this condition fails
            end
        end

        % Condition 2: Y is not independent of Z_i given Z \ Z_i ∪ X
        if is_independent(Y, Z_i, [Z_rest, X],data)
            isMinimal = false;
            return; % Z is not minimal if this condition fails
        end
    end

    % Condition 3: Either Y ⊥ T | Z ∪ X or X ⊥ T | Z
    if isempty(setdiff(T,Z))
        return;
    elseif ~(is_independent(Y, setdiff(T, Z), [Z, X], B) || is_independent(X, setdiff(T, Z), Z, B))
        isMinimal = false;
    end
end

function isind  = is_independent(x, y, cond,B)
    isind=true;
    p = dseparated(B, x, y, cond);
    if p<0.05;isind=false; end
end
