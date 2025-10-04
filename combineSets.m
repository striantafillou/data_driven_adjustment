function [zs, r1ccnt] = combineSets(T1s, T2s, x1, x2, y, nobs, data, thresdep, thresind,test)
% if everything is ok, put it in R1Combine
% Find minimal sets
zs =[];
T1min = T1s;
%T1min= findMinimalSetsOptimized(setsT1);
T2min = T2s;
%T2min =findMinimalSetsOptimized(setsT2);
T1min = unique(T1min, 'rows');
T2min = unique(T2min, 'rows');


nTs1 = size(T1min,1);
nTs2 = size(T2min,1);

minimalT1s = zeros(size(T1min));
minimalT2s = zeros(size(T2min));
hasMinimalT1 = true(nTs1, 1);
hasMinimalT2 = true(nTs2, 1);


for iT1=1:nTs1
    curT1 = find(T1min(iT1, :));
     %fprintf('Looking for minimal subset of set [%s ]for (%d, %d)\n', num2str(curT1), x1, y)
    % empty sets are minimal by default, all others we must
    % check
    curZ1 = findMinimal(x1, y, curT1, data, thresdep, thresind, test);
    if isnan(curZ1); hasMinimalT1(iT1)= false;end
    if hasMinimalT1(iT1)
       %fprintf('\t found minimal subset [%s]--------------\n', num2str(curZ1))
        minimalT1s(iT1, curZ1)=true;
    else
      %  fprintf('\t NO minimal subset--------------\n')
    end
end

for iT2=1:nTs2
    curT2 = find(T2min(iT2, :));
    %fprintf('Looking for minimal subset of set [%s] for (%d, %d)\n', num2str(curT2), x2, y)
    % empty sets are minimal by default, all others we must
    % check
    if isempty(curT2)
        curZ2 = curT2;
    else
        curZ2 = findMinimal(x2, y, curT2, data, thresdep, thresind, test);
    end
    if isnan(curZ2); hasMinimalT2(iT2)=false;end
    if hasMinimalT2(iT2)
       % fprintf('\t found minimal subset [%s]\n', num2str(curZ2))
        minimalT2s(iT2, curZ2)=true;

    else
       % fprintf('\t NO minimal subset --------------\n')
    end   
end

if all(hasMinimalT1==false)||all(hasMinimalT2==false)
    fprintf('no minimal');
    return;
end
minimalT1s = unique(minimalT1s(hasMinimalT1, :), 'rows');
minimalT2s = unique(minimalT2s(hasMinimalT2, :), 'rows');


r1ccnt = 0;
maxCnt = nTs1*nTs2;
zs = false(maxCnt, nobs);

for iT1 = 1:size(minimalT1s,1)
     minimalT1s(iT1, [x1 x2])=0;
    for iT2= 1:size(minimalT2s,1)
        r1ccnt = r1ccnt+1;
        minimalT2s(iT2, [x1 x2])=0;
        zs(r1ccnt, :) = ~~(minimalT1s(iT1, :)+minimalT2s(iT2, :));
    end
end
zs = unique(zs(1:r1ccnt, :), 'rows');
end



function isind  = is_independent(x, y, cond, data, thresdep, test)
isind=true;
switch test
    case 'dsep'
        pvalue=dseparated(data, x, y, cond);
    case 'fisher'
        pvalue=fisherd(x, y,cond, data);
end
if pvalue<thresdep;isind=false; end
end
