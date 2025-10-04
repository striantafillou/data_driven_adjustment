%%
clear; clc;close all;
addpath(genpath('/Users/striant/Dropbox/MATLAB/causal_graphs'))
addpath(genpath(pwd));
rmpath('trash');
warning('off', 'MATLAB:nearlySingularMatrix');
warning('off', 'MATLAB:singularMatrix');

% number of samples, runs
runs =200;
samples =[100 1000 10000];
len_samp = length(samples);


% data simulation stuff
maxParents=3; 
probeffect =1;



% graph parameters
nobs=[7 10 13]; nhid=5;nvars =nobs+nhid;
x1 = nobs-2; x2 = nobs-1; y= nobs;
maxK = nobs-3;
algs ={'R1 Build','R1 Combine', 'FCI+GAC'};
i=0;
for nvar = nvars;

    savefile = sprintf('Results/randomdags_nvars_%d_indegree_%d_probeffect_%d.mat', nvar, maxParents, probeffect);
    load(savefile, 'times')
    i=i+1;
    alltimes{i} =times;
end
% Assume alltimes is a 1x3 cell array (covariate settings: 5, 7, 10)
% Each cell: [200 x 3 x 3] => (iterations x sample sizes x methods)

% Parameters
covariates = [5, 7, 10];
num_cov = numel(covariates);
num_methods = 3;
sample_index = 2;  % choose which sample size to use (e.g., 1, 2, or 3)
method_labels = algs;

% Preallocate
mean_times = zeros(num_methods, num_cov);
std_times = zeros(num_methods, num_cov);

% Collect stats for each method and covariate setting
for c = 1:num_cov
    data = alltimes{c};  % [200 x 3 x 3]
    for m = 1:num_methods
        values = data(:, sample_index, m);  % 200 values
        mean_times(m, c) = mean(values);
        std_times(m, c) = std(values);
    end
end

% Plot
figure; hold on;

colors = lines(num_methods);  % distinct colors for each method

for m = 1:num_methods
    x = covariates;
    y = mean_times(m, :);
    e = std_times(m, :);

    % Shaded area for std
    fill([x, fliplr(x)], [y + e, fliplr(y - e)], ...
        colors(m, :), 'FaceAlpha', 0.2, 'EdgeColor', 'none','HandleVisibility', 'off');

    % Mean line
    plot(x, y, '-o', 'Color', colors(m, :), ...
         'DisplayName', method_labels{m}, 'LineWidth', 2);
end
xticks([5 7 10]);

xlabel('Number of Covariates');
ylabel('Running Time (s)');
title(sprintf('Running Times vs Covariates (Sample Size: %d)', samples(sample_index)));
legend('Location', 'northwest');

set(gca, 'FontSize', 12);
grid on;
exportgraphics(gcf, ['Results/times_by_num_covariates_ss_', num2str(samples(sample_index)), '.pdf'], 'ContentType', 'vector');





%%
fig4 = figure;
hold on;

x = samples;  % Convert to numeric

colors = lines(nAlgs); % Distinct colors for each algorithm

for alg = 1:nAlgs
    % Extract data for this algorithm: [nRuns x 3]
    data = squeeze(times(:, :, alg));
    
    % Mean and std over runs: [1 x 3]
    mu = mean(data, 1, 'omitnan');
    sigma = std(data, 0, 1, 'omitnan');
    
    % Shaded area (mean ± std)
    x_fill = [x, fliplr(x)];
    y_fill = [mu + sigma, fliplr(mu - sigma)];
    fill(x_fill, y_fill, colors(alg, :), ...
        'FaceAlpha', 0.2, 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');  % <-- This hides it from the legend
    
    % Line plot of the mean
    plot(x, mu, '-o', 'Color', colors(alg, :), ...
        'LineWidth', 1.5, 'DisplayName', methodLabels{alg});
end

% Labels and styling
xlabel('Sample size');
ylabel('Time');
title('Algorithm Time vs Sample Size');
legend('Location', 'best');
ylim([-2, 2]);
grid on;
set(gca, 'FontSize', 12);
box on;

% Save as PDF
exportgraphics(fig4, fullfile(folder, [base '_times_by_sample_size.pdf']), 'ContentType', 'vector');
