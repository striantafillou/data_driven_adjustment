function [zscombine] = R1Combineold(x1, x2, y, outx1, outx2, nobs, thresdep, thresind, data, test, full)
zscombine = [];
whichT1 =find(outx1.pval_dep<thresdep & outx1.pval_ind>thresind);
whichT2 =find(outx2.pval_dep<thresdep & outx2.pval_ind>thresind);


if isempty(whichT1)||isempty(whichT2)
    fprintf('Rule not applicable\n')
    flag = true;
    out.zs =[];
    return;
end
% if R1 is applicable

T1s = outx1.R1_Z_bin(whichT1, :);
T2s = outx2.R1_Z_bin(whichT2, :);

T1s = findMinimalSetsOptimized(T1s);
T2s = findMinimalSetsOptimized(T2s);



if full
    pvalsR2x1 = testR2(x1, y,  outx1.R1_w(whichT1), outx1.R1_Z(whichT1), test);
    pvalsR2x2 = testR2(x2, y,  outx1.R2_w(whichT1), outx1.R2_Z{whichT1}, test);
    whichR2x1 = pvalsR2x1(:, 1)<thresdep & pvalsR2x1(:, 2)<threshdep;
    whichR2x2= pvalsR2x2(:, 1)<thresdep & pvalsR2x2(:, 2)<threshdep;
    T1s = outx1.R1_Z_bin(whichT1(whichR2x1, :));
    T2s = outx2.R1_Z_bin(whichT2(whichR2x2, :));
end



zscombine = combineSets(T1s, T2s, x1, x2, y, nobs,  data, thresdep, thresind, test);
zscombine = unique(zscombine, 'rows');
end

% 
% zscombine = [];
% whichT1 =find(outx1.pval_dep<thresdep & outx1.pval_ind>thresind);
% whichT2 =find(outx2.pval_dep<thresdep & outx2.pval_ind>thresind);
% 
% 
% if isempty(whichT1)||isempty(whichT2)
%     fprintf('Rule not applicable\n')
%     flag = true;
%     out.zs =[];
%     return;
% end
% % if R1 is applicable
% 
% T1s = outx1.R1_Z_bin(whichT1, :);
% T2s = outx2.R1_Z_bin(whichT2, :);
% W1s = outx1.R1_w(whichT1);
% W2s = outx2.R1_w(whichT2);
% 
% % sort by W
% [W1s, sortInds1] = sort(W1s);
% [W2s, sortInds2] =  sort(W2s);
% T1s = T1s(sortInds1, :);
% T2s = T2s(sortInds2, :);
% [uniqueW1s, ~, W1_groups] = unique(W1s);
% countsW1s = accumarray(W1_groups, 1);
% 
% [uniqueW2s, ~, W2_groups] = unique(W2s);
% countsW2s = accumarray(W2_groups, 1);
% 
% w1counter = 0;
% for iW1 = 1:length(uniqueW1s)
%     curW1 = uniqueW1s(iW1);
%  %   fprintf('Checking W1: %d\t', curW1);
%     curT1s = T1s(w1counter+1 : w1counter + countsW1s(iW1), :);
%     w1counter = w1counter + countsW1s(iW1);
%     w2counter = 0;
%     for iW2 = 1:length(uniqueW2s)
%         curW2 = uniqueW2s(iW2);
%        % fprintf('and W2: %d\n', curW2);
%         curT2s = T2s(w2counter+1 : w2counter + countsW2s(iW2), :);
%         w2counter = w2counter + countsW2s(iW2);
% 
%         if curW1 == curW2
%             continue;
%         end
% 
%         curZs = combineSets(curT1s, curT2s, x1, x2, y, nobs,  data, thresdep, test);
%         zscombine=[zscombine;curZs];
%     end
% end
% zscombine = unique(zscombine, 'rows');