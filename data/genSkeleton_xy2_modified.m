function [B_skel, p] = genSkeleton_xy2_modified(nobs, nhid, indegree, prob0, prob_conf)

n_total = nobs + nhid;
B_skel = zeros(n_total, n_total);

% --- Step 1: Index labels ---
obs_ids = nhid + (1:nobs-3);            % observed variable indices
x1_id = nhid+nobs-2;               % treatment 1
x2_id = nhid+nobs-1;               % treatment 2
y_id  = nhid+nobs;                 % outcome

% Random causal order of observed variables
obs_ids = obs_ids(randperm(length(obs_ids)));

% --- Step 2: Generate DAG among hidden + covariates ---
gen_nodes = [1:nhid, obs_ids]; % hidden first, then shuffled covariates
for i = 2:length(gen_nodes)
    max_par = min(indegree, i - 1);
    num_par = randi([0, max_par]);
    par = randperm(i - 1, num_par);
    B_skel(gen_nodes(i), gen_nodes(par)) = 1;
   % fprintf('Adding edges [%s]->[%d]\n', num2str(gen_nodes(par)), gen_nodes(i));
end

% --- Step 3: Add parents to x1 and x2 from gen_nodes ---
x1_parents = randperm(length(gen_nodes), randi([1, min(indegree, length(gen_nodes))]));
x2_parents = randperm(length(gen_nodes), randi([1, min(indegree, length(gen_nodes))]));
B_skel(x1_id, gen_nodes(x1_parents)) = 1;
B_skel(x2_id, gen_nodes(x2_parents)) = 1;

% --- Step 4: Add parents to y from gen_nodes---
y_candidates = setdiff(gen_nodes, y_id);
num_y_par = randi([0, min(indegree, length(y_candidates))]);
B_skel(y_id, y_candidates(randperm(length(y_candidates), num_y_par))) = 1;
%fprintf('Adding  %d edges  to [%d]\n',num_y_par, y_id)

% --- Step 5: Add edges x1 → y and x2 → y with prob. 1 - prob0 ---
if rand() > prob0
    B_skel(y_id, x1_id) = 1;
end
if rand() > prob0
    B_skel(y_id, x2_id) = 1;
end

% % --- Step 6: Possibly add confounder between x1 and y ---
% if nhid > 0 && rand() < prob_conf
%     B_skel([x1_id y_id], 1) = 1; % Use first hidden variable
% else  
%     B_skel(y_id, 1:nhid) = 0;
% end

% --- Step 7: Final reorder — observed first, hidden last ---
obs_final = [obs_ids, x1_id, x2_id, y_id];
final_order = [obs_final, 1:nhid];
B_skel = B_skel(final_order, final_order);
[~, p] = ismember([1:nhid, obs_ids, x1_id, x2_id, y_id], final_order);


% --- Step 8: Acyclicity check (lower triangular form) ---
B_check = B_skel(p, p); % reorder in causal order
if ~all(all(triu(B_check) == 0))
    error('Generated graph is not acyclic (not lower triangular).');
    keyboard;
end

end

function q = iperm(p)
q = zeros(size(p));
for i = 1:length(p)
    q(p(i)) = i;
end
end
