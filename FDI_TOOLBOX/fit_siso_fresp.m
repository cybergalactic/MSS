function [Num,Den,Fresp_hat,stable] = fit_siso_fresp( ...
    Omega,Fresp,Weight,ord_num,ord_den,method,iter)
% FIT_SISO_FRESP Fit a real continuous-time transfer function P(s)/Q(s).
% Omega is a vector of frequencies (rad/s) and Fresp contains H(j*Omega).
% Weight contains nonnegative least-squares weights, or [] for unit weights.
% ord_num and ord_den specify the orders of P and Q. Q is monic.
%
% Method 1: Levy equation error, minimizing sum(Weight .* abs(P-H.*Q).^2).
% Method 2: Iterative Levy, reweighting by 1/abs(Q_previous)^2.
%           As in the original routine, the first fit uses unit weights.
% Method 3: Gauss-Newton output error with stable poles and backtracking.
% iter is the number of fits for method 2 or maximum updates for method 3.
%
% Num and Den are row vectors in descending powers of s. Fresp_hat has
% the shape of Omega. stable is true if all poles have negative real parts.
%
% Original function by Tristan Perez, 2007-08-04.
% 2026-12-31: Implemented the three fits using MATLAB/Octave matrix operations.

s = 1i * Omega(:);
H = Fresp(:);
if numel(s) ~= numel(H) || isempty(s)
    error('Omega and Fresp must have the same nonzero length.')
end
if isempty(Weight) || method == 2
    Weight = ones(size(s));
end
if numel(Weight) ~= numel(s) || ~isreal(Weight) || ...
        any(~isfinite(Weight(:)) | Weight(:) < 0) || ~any(Weight(:))
    error('Specify one nonnegative finite weight per sample with at least one positive weight.')
end
w = sqrt(Weight(:));

% Each row represents P(s) - H(s)*Q(s), with the leading term of Q
% moved to the right-hand side. Stack real and imaginary parts for real fits.
P = s.^(ord_num:-1:0);
Q = s.^(ord_den-1:-1:0);
A = [P, -H.*Q];
y = H .* s.^ord_den;
n = ord_num + 1;
x = realLS(A,y,w);
Num = x(1:n).';
Den = [1 x(n+1:end).'];

switch method
    case 1
        % The initial fit is the Levy solution.
    case 2
        for k = 2:iter
            scale = abs(polyval(Den,s));
            x = realLS(A,y,1 ./ max(scale,eps(max(scale))));
            Num = x(1:n).';
            Den = [1 x(n+1:end).'];
        end
    case 3
        [Den,ok] = stableDen(Den);
        if ~ok
            error('Cannot obtain a stable initial fit. Try a lower model order.')
        end
        D = polyval(Den,s);
        Num = realLS(P./D,H,w).';
        for k = 1:iter
            T = polyval(Num,s) ./ D;
            residual = H - T;
            cost = norm(w .* residual);
            % Derivatives of P/Q with respect to numerator and denominator.
            J = [P, -T.*Q] ./ D;
            step = realLS(J,residual,w).';
            for alpha = 2.^(0:-1:-12)
                b = Num + alpha * step(1:n);
                [a,ok] = stableDen(Den + [0 alpha * step(n+1:end)]);
                if ~ok
                    trial = Inf;
                    continue
                end
                d = polyval(a,s);
                trial = norm(w .* (H - polyval(b,s)./d));
                if trial < cost
                    Num = b;
                    Den = a;
                    D = d;
                    break
                end
            end
            if ~(trial < cost) || cost - trial <= 1e-10 * cost
                break
            end
        end
    otherwise
        error('Method must be 1, 2 or 3.')
end

Fresp_hat = reshape(polyval(Num,s)./polyval(Den,s),size(Omega));
stable = all(real(roots(Den)) < 0);
end

function x = realLS(A,y,w)
A = w .* A;
y = w .* y;
x = [real(A); imag(A)] \ [real(y); imag(y)];
end

function [a,ok] = stableDen(a)
% Mirror unstable poles and move imaginary-axis poles just inside the LHP.
p = roots(a);
% Recheck after reconstruction because clustered poles are sensitive
% to rounding of high-order polynomial coefficients.
ok = all(real(p) < 0);
for k = 1:8
    if ok
        return
    end
    p = -max(abs(real(p)),sqrt(eps)) + 1i*imag(p);
    a = real(poly(p));
    p = roots(a);
    ok = all(real(p) < 0);
end
end
