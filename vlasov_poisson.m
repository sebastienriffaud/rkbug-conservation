function F = vlasov_poisson(X, Dxp, Dxm, Dvp, Dvm, Hv, v, kx, idx)
%VLASOV_POISSON Semi-discrete right-hand side of the 1D1V Vlasov--Poisson equations.
%   F = VLASOV_POISSON(...) evaluates the right-hand side of
%
%       df/dt = -( v df/dx - E df/dv ),
%
%   where the electric field E is obtained from the Poisson equation (see
%   POISSON_FIELD). Both transport terms are discretized with second-order
%   upwind SBP operators:
%
%       v  df/dx  ~  max(v,0) .* (Dxm*X) + min(v,0) .* (Dxp*X),
%      -E  df/dv  ~  max(-E,0).* (X*Dvm') + min(-E,0).* (X*Dvp').
%
%   Inputs
%   ------
%   X             : matrix, rows = spatial nodes, columns = velocity nodes.
%   Dxp, Dxm      : upwind derivative operators in x (periodic).
%   Dvp, Dvm      : upwind derivative operators in v (SBP(2,1)).
%   Hv            : diagonal matrix, SBP norm in v.
%   v             : row vector of velocity nodes.
%   kx            : column vector of FFT wavenumbers in x.
%   idx           : logical vector selecting the nonzero Fourier modes.
%
%   Output
%   ------
%   F             : matrix, value of the right-hand side at X.

    % Homogeneous artificial boundary conditions in velocity.
    X(:,[1 end]) = 0;

    E = poisson_field(X, Hv, kx, idx);

    Dx = max(v,0).*(Dxm*X) + min(v,0).*(Dxp*X);
    Dv = max(-E,0).*(X*Dvm') + min(-E,0).*(X*Dvp');

    F = -(Dx + Dv);
end
