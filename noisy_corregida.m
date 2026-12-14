function [theta] = noisy_corregida(X, y, lambda)
    n = size(X, 2);
    theta = (X' * X + lambda * eye(n)) \ (X' * y);
end
