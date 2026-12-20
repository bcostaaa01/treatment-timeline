function [U, lambda] = fourierBasis(A)
%FOURIERBASIS Graph Fourier basis of a symmetric weighted graph.
%   Eigenvectors of the symmetric normalised Laplacian L = I - D^(-1/2) A D^(-1/2),
%   sorted by eigenvalue (graph frequency), smallest first. Column k of U is
%   the pattern u_(k-1). Each column's sign is fixed so its largest entry is
%   positive, because an eigenvector is only defined up to sign.

n = size(A, 1);
dInvSqrt = 1 ./ sqrt(sum(A, 2));
L = eye(n) - (dInvSqrt .* A) .* dInvSqrt';
L = (L + L') / 2;
[U, E] = eig(L);
[lambda, order] = sort(diag(E));
U = U(:, order);
[~, iMax] = max(abs(U), [], 1);
signs = sign(U(sub2ind(size(U), iMax, 1:n)));
U = U .* signs;
end
