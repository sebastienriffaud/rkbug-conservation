function E = poisson_field(X, Hv, kx, idx)
%POISSON_FIELD Electric field obtained from the Poisson equation by FFT.
%   E = POISSON_FIELD(X,Hv,kx,idx) solves
%
%       -d2phi/dx2 = 1 - rho,   E = -dphi/dx,   rho = int f dv,
%
%   with periodic boundary conditions in x, using the fast Fourier
%   transform. In Fourier space the two operations combine into
%
%       Ehat(k) = -1i * (1 - rho)hat(k) / k,
%
%   so that the potential is never formed explicitly.
%
%   Inputs
%   ------
%   X   : matrix, rows = spatial nodes, columns = velocity nodes.
%   Hv  : diagonal matrix, SBP norm in v.
%   kx  : column vector, FFT wavenumbers in x.
%   idx : logical column vector selecting the nonzero Fourier modes (for
%         an even number of points, the Nyquist mode is also excluded).
%
%   Output
%   ------
%   E   : column vector, electric field at the spatial nodes.

    rho = int_v(X, Hv);

    rhs = 1 - rho;
    rhs = rhs - mean(rhs);  % enforce a zero-mean right-hand side

    rhs_hat      = fft(rhs);
    E_hat        = zeros(size(rhs_hat));
    E_hat(idx)   = -1i*rhs_hat(idx)./kx(idx);
    E            = real(ifft(E_hat));
end
