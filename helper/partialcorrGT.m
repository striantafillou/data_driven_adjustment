function pc = partialcorrGT(x, y, Z, Sigma)

vars = unique([x y Z]);  % ensure all involved variables are included
Sigma_sub = Sigma(vars, vars);  % extract submatrix

% Inverse (precision matrix) of the sub-covariance matrix
Omega = inv(Sigma_sub);

% Find positions of x and y in the submatrix
x_pos = find(vars == x);
y_pos = find(vars == y);

% Compute partial correlation using precision matrix
pc = -Omega(x_pos, y_pos) / sqrt(Omega(x_pos, x_pos) * Omega(y_pos, y_pos));


disp(['Partial correlation between x and y given a: ', num2str(pc)]);
end