function bool=isBackdoorSet(B, x1, x2, y, z)
  % test by d-separation z is a backdoor set for x, y.
  % INPUT
  % B ... connection matrix (skeleton, entries all 0 or 1), causal order:
  %       first nobs-2 covariates, then x1 x2 and y, and finally the latent vars
  % nobs ... number of observed variables
  % OUTPUT
  % bool ... 1 if Z is a backdoor set; 0 otherwise
  % Z ... an admissible set, if one exists; NaN otherwise

  B(y,[x1 x2]) = 0; % cut out edge and search for Z d-separating x and y
  
  bool = dseparated(B, x1, y, [z x2]) && dseparated(B, x2, y, [z x1]);
end