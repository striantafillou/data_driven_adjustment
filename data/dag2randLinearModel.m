function [nodes, order] = dag2randLinearModel(graph, order, varargin)
% function [nodes, domainCounts] = dag2randBN(graph, type,  varargin)
% Converts a DAG into a BN with random parameters. Author:
% striant@csd.uoc.gr
% =======================================================================
% Inputs
% =======================================================================
% graph                   = The DAG of the BN type                    
% type                    = type of variables, 'discrete' or 'gaussian' 
% minNumStates            = minimum number of states (domain counts) for
%                           discrete variables (default 2)
% maxNumStates            = maximum number of states (domain counts) for
%                           discrete variables (default 5) variable, (empty
%                           matrix for continuous variables)
% miMinValue/miMaxValue   = min/max value for the mean of each gaussian
%                           gaussian variable (default 0/0)
% sMinValue/sMaxValue     = min/max value for the std of each gaussian
%                           gaussian variable (default 1/1)
% betaMinValue/
% betaMaxValue            = min/max value for the correlation
%                           coefficient of a gaussian variable with each
%                           parent (default 0.2/0.9)
% headers                 = 1 x numNodes cell of node names (default x1:xn)
% 
% =======================================================================
% Outputs
% =======================================================================
% nodes                   = nVars x 1 cell, cell iVar contains a struct with
%                           domains:
%    .name                = the name of variable iVar
%    .parents             = the parents of variable iVar
%    .cpt                 = conditional probability table 
%                           P(iVar|Parents(iVar))
% domainCounts            = nVars x 1 array with the number of possible
%                           values for each variable
% =======================================================================
numNodes = size(graph,1);
nodes = cell(numNodes,1);
Bp = zeros(size(dag));

%topologically ordering the graph
% order = toposort(digraph(graph));
% [~, order] = sortrows([(1:numNodes)' levels'], 2);
% order =order';
% 

%order = graphtopoorder(sparse(graph));

[miMinValue, miMaxValue, sMinValue, sMaxValue, betaMinValue, betaMaxValue, headers] = process_options(varargin,...
    'miMinValue', -5, 'miMaxValue', 5,  'sMinValue', 0.1, 'sMaxValue',1, 'betaMinValue', 0.1, 'betaMaxValue', 1.5, 'headers', ...
    arrayfun(@(x)sprintf('x%i',x),1:numNodes,'uniformOutput',false));


    for i=1:numNodes
        clear tempNode options cOptions
        tempNode.name = headers{i};
        tempNode.parents = find(graph(:,i))';
        numParents = length(tempNode.parents);
        signs = (-1).^floor(rand(1, numParents).*2);
        tempNode.beta =[betaMinValue + (betaMaxValue-betaMinValue).*rand(1,numParents)].*signs;
        

    
        tempNode.mi = (miMaxValue - miMinValue)*rand()+miMinValue;
        tempNode.s = (sMaxValue - sMinValue)*rand()+sMinValue;

        nodes{i} = tempNode; 
    end


end
