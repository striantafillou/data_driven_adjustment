function beta = calculate_causal_effect(covmat, x1, x2, y, zs)
    % covtrue: full covariance matrix of variables [Z, x1, x2, y]
    % numZ: number of adjustment variables in Z

    if isempty(zs)
       beta = nan;return;
    end
    nZ = size(zs, 1);
    betas = nan(nZ, 1);
    % Extract submatrices
    Sigma_XY = covmat([x1 x2], y);
    Sigma_XX = covmat([x1 x2], [x1 x2]);

    for iZ =1:nZ
        z = find(zs(iZ, :));

        Sigma_ZZ = covmat(z, z);
        Sigma_XZ = covmat([x1 x2], z);
        Sigma_YZ = covmat(y, z);
    
        % Conditional covariances
        inv_Sigma_ZZ = inv(Sigma_ZZ);
        Sigma_X_given_Z = Sigma_XX - Sigma_XZ * inv_Sigma_ZZ * Sigma_XZ';
        Sigma_XY_given_Z = Sigma_XY - Sigma_XZ * inv_Sigma_ZZ * Sigma_YZ';
    
        % Causal effect (beta) sum of coefficients
        betas(iZ) = sum(inv(Sigma_X_given_Z) * Sigma_XY_given_Z);
    end
    beta = mean(betas);
end