function [Dp, Dm, H] = sbp_upwind_operators(n, h, type)
%SBP_UPWIND_OPERATORS Second-order upwind summation-by-parts operators.
%   [Dp,Dm,H] = SBP_UPWIND_OPERATORS(n,h,type) returns a pair of upwind
%   finite-difference matrices together with the diagonal matrix H defining
%   the associated SBP norm (and the quadrature rule used for integration).
%
%   Inputs
%   ------
%   n : positive integer
%       Number of grid points.
%
%   h : positive scalar
%       Grid spacing.
%
%   type : string
%       "periodic" : periodic second-order upwind operators,
%
%           D+ = (-3 f_i + 4 f_{i+1} - f_{i+2})/(2h),   D- = -(D+)',
%
%           with H = h*I and the SBP property H*D+ + (H*D-)' = 0.
%
%       "sbp21"    : non-periodic SBP(2,1) upwind operators,
%
%           D+ = H^{-1}(Q+ + B/2),  D- = H^{-1}(Q- + B/2),  Q- = -(Q+)',
%
%           with B = diag(-1,0,...,0,1) and the SBP property
%           H*D+ + (H*D-)' = B. These operators are second-order accurate
%           in the interior and first-order accurate at the boundary.
%
%   Outputs
%   -------
%   Dp, Dm : sparse matrices
%       Forward- and backward-biased upwind derivative operators.
%
%   H : sparse diagonal matrix
%       SBP norm. Its diagonal holds the quadrature weights.
%
%   Reference
%   ---------
%   K. Mattsson, Diagonal-norm upwind SBP operators, J. Comput. Phys. 335
%   (2017) 283-310.

    arguments
        n    (1,1) double {mustBeInteger, mustBePositive}
        h    (1,1) double {mustBePositive}
        type (1,1) string
    end

    switch lower(type)
        case "periodic"
            if n < 3
                error('sbp_upwind_operators:GridTooSmall', 'The periodic second-order stencil requires n >= 3.');
            end

            e  = ones(n,1);
            Dp = spdiags([-3*e, 4*e, -e], [0, 1, 2], n, n);

            Dp(n-1,1) = -1;
            Dp(n,1)   =  4;
            Dp(n,2)   = -1;

            Dp = Dp/(2*h);
            Dm = -Dp';
            H  = h*speye(n);

        case "sbp21"
            if n < 4
                error('sbp_upwind_operators:GridTooSmall', 'The SBP(2,1) boundary closure requires n >= 4.');
            end

            e  = ones(n,1);
            Qp = spdiags([-6*e, 8*e, -2*e], [0, 1, 2], n, n);

            Qp(1,1)     = -1;  Qp(1,2)   =  5;
            Qp(2,1)     = -1;  Qp(2,2)   = -5;
            Qp(n-1,n-1) = -5;  Qp(n-1,n) =  5;
            Qp(n,n-1)   = -1;  Qp(n,n)   = -1;

            Qp = Qp/4;
            Qm = -Qp';

            Hdiag        = h*ones(n,1);
            Hdiag(1)     = h/4;
            Hdiag(2)     = 5*h/4;
            Hdiag(n-1)   = 5*h/4;
            Hdiag(n)     = h/4;
            H = spdiags(Hdiag, 0, n, n);

            B  = spdiags([-1; zeros(n-2,1); 1], 0, n, n);
            Dp = H\(Qp + 0.5*B);
            Dm = H\(Qm + 0.5*B);

        otherwise
            error('sbp_upwind_operators:UnknownType', 'Unknown operator type "%s".', type);
    end
end
