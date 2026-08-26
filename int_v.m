function I = int_v(X, Hv)
%INT_V Integrate over the velocity direction with the SBP quadrature.
%   I = INT_V(X,Hv) returns the column vector I(i) = sum_j X(i,j)*Hv(j,j),
%   i.e. the discrete integral of X over v for each spatial node.
%
%   Inputs
%   ------
%   X  : matrix, rows = spatial nodes, columns = velocity nodes.
%   Hv : diagonal matrix, SBP norm in v (quadrature weights).
%
%   Output
%   ------
%   I  : column vector of discrete integrals over v.

    I = sum(X*Hv, 2);
end
