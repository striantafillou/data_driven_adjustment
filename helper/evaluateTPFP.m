function [TPs, FPs, TPR, isTP] = evaluateTPFP(zs,x1,x2, y, B)

if isempty(zs)
    [isTP, TPR]= deal(nan);
    [TPs, FPs]= deal(0);
    return;
else
    B(y,[x1 x2]) = 0; % cut out edge and search for Z d-separating x and y
    TPs = false(size(zs, 1),1);
    for iZ = 1:size(zs, 1)
       z = find(zs(iZ, :));
       isTP(iZ)= dseparated(B, x1, y, [z x2]) && dseparated(B, x2, y, [z x1]);
    end
end

TPs = sum(isTP);
FPs = sum(~isTP);
TPR = TPs./(TPs+FPs);
end