function [minimalSets, isMinimal] = findMinimalSetsOptimized(binarySets)
    % This function finds all minimal sets from a binary array representation.
    % Input:
    %   binarySets - a matrix where each row represents a set in binary form
    % Output:
    %   minimalSets - a matrix containing only the minimal sets

    numSets = size(binarySets, 1); % Number of sets
    isMinimal = true(1, numSets); % Initialize all sets as minimal

    % Check each set against all others
    for i = 1:numSets
        for j = 1:numSets
            if i ~= j && all(binarySets(j, :) <= binarySets(i, :)) && any(binarySets(j, :) < binarySets(i, :))
                % If set i is a superset of set j, it is not minimal
                isMinimal(i) = false;
                break;
            end
        end
    end

    % Extract minimal sets
    minimalSets = binarySets(isMinimal, :);
    minimalSets = unique(minimalSets, 'rows');
end
