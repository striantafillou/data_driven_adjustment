function adjSet = findGtAdjustmentSet(B_skel, x1, x2, y, nobs)
adjSetsDsep = pcalgAdjustmentSets(B_skel', [x1 x2], y, 'dag', 'minimal');
delete("rOut.txt");
if ~isempty(adjSetsDsep)
    adjSet =  adjSetsDsep(~any(adjSetsDsep(:, nobs+1:end), 2), 1:nobs);
    adjSet = unique(adjSet, 'rows');
else
    adjSet =[];
end
end

