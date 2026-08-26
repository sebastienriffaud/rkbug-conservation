function [N, J] = invariants(X, Hx, W)
%INVARIANTS Total mass and momentum of a distribution function.
%   [N,J] = INVARIANTS(X,Hx,W) returns the discrete total mass and momentum
%
%       N = int int f dv dx,      J = int int v f dv dx,
%
%   evaluated with the SBP quadrature rules.
%
%   Inputs
%   ------
%   X  : matrix or 3D array
%       Distribution function (rows = space, columns = velocity). If X is a
%       3D array, its slices X(:,:,k) are treated as successive snapshots.
%
%   Hx : diagonal matrix, SBP norm in x.
%
%   W  : matrix (nv x 2), conservative directions, W = Hv*[1, v].
%
%   Outputs
%   -------
%   N, J : row vectors with one entry per snapshot.

    arguments
        X  double
        Hx double
        W  double
    end

    Nt = size(X,3);
    N  = zeros(1,Nt);
    J  = zeros(1,Nt);

    for k = 1:Nt
        M     = sum(Hx*(X(:,:,k)*W), 1);
        N(k)  = M(1);
        J(k)  = M(2);
    end
end
