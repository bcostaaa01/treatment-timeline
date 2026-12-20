function A = geometricConnectivity(xyz, gamma)
%GEOMETRICCONNECTIVITY Connection strength from distance alone.
%   A(i,j) = (d(i,j) / d0)^(-gamma), d0 = mean pairwise distance, zero diagonal.
%   Close regions are strongly connected, distant ones weakly. This is a
%   stand-in for a measured connectome (no tractography), the same rule the
%   MathWorks example "Graph Signal Processing and Brain Signal Analysis" uses
%   with gamma = 2.

if nargin < 2
    gamma = 2;
end
n = size(xyz, 1);
sq = sum(xyz.^2, 2);
D = sqrt(max(sq + sq' - 2 * (xyz * xyz'), 0));
offDiag = ~eye(n);
d0 = mean(D(offDiag));
A = zeros(n);
A(offDiag) = (D(offDiag) / d0).^(-gamma);
A = (A + A') / 2;
end
