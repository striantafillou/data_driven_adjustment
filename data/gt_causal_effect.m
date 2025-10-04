function beta = causal_effect(covmat, x1, x2, y, z)
    % covtrue: full covariance matrix of variables [Z, x1, x2, y]
    % numZ: number of adjustment variables in Z

    % Extract submatrices
    Sigma_ZZ = covmat(z, z);
    Sigma_XZ = covmat([x1 x2], z);
    Sigma_XY = covmat([x1 x2], y);
    Sigma_YZ = covmat(y, z);
    Sigma_XX = covmat([x1 x2], [x1 x2]);

    % Conditional covariances
    inv_Sigma_ZZ = inv(Sigma_ZZ);
    Sigma_X_given_Z = Sigma_XX - Sigma_XZ * inv_Sigma_ZZ * Sigma_XZ';
    Sigma_XY_given_Z = Sigma_XY - Sigma_XZ * inv_Sigma_ZZ * Sigma_YZ';

    % Causal effect (beta) sum of coefficients
    beta = sum(inv(Sigma_X_given_Z) * Sigma_XY_given_Z);
end