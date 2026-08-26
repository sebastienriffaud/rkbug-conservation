function I = int_x(X, Hx)
%INT_X Integrate over the spatial direction with the SBP quadrature.
%   I = INT_X(X,Hx) returns the row vector I(j) = sum_i Hx(i,i)*X(i,j),
%   i.e. the discrete integral of X over x for each velocity node.
%
%   Inputs
%   ------
%   X  : matrix, rows = spatial nodes, columns = velocity nodes.
%   Hx : diagonal matrix, SBP norm in x (quadrature weights).
%
%   Output
%   ------
%   I  : row vector of discrete integrals over x.

    I = sum(Hx*X, 1);
end
