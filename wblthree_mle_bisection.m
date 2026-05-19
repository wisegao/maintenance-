function [lambda, k, mu, info] = wblthree_mle_bisection(x, k_low, k_up, tol)
% wblthree_mle_bisection
% Maximum likelihood estimation of the three-parameter Weibull distribution
% based on the bisection method.
%
% Inputs:
%   x      - Sample data
%   k_low  - Lower bound of the shape parameter k, default is 1
%   k_up   - Upper bound of the shape parameter k, default is 10
%   tol    - Tolerance of the bisection method, default is 1e-6
%
% Outputs:
%   lambda - Scale parameter
%   k      - Shape parameter
%   mu     - Location parameter
%   info   - Computational information and residuals for verification
%
% Three-parameter Weibull PDF:
%   f(x) = (k/lambda) * ((x-mu)/lambda)^(k-1)
%          * exp(-((x-mu)/lambda)^k)
%
% Constraints:
%   lambda > 0
%   k > 0
%   mu < min(x)

info = struct(); 
x = x(:);
x = x(isfinite(x));
n = length(x);
min_x = min(x);

mu_ub = min_x;
mu_lb = min(min_x-1,0);

info.mu_lb = mu_lb;
info.mu_ub = mu_ub;
info.k_low = k_low;
info.k_up  = k_up;
info.tol   = tol;

f_mle = @(kk) compute_f_mle_strict(kk, x, n, mu_lb, mu_ub);

scan_num = 200;
k_scan = linspace(k_low, k_up, scan_num);
f_scan = nan(size(k_scan));

for i = 1:scan_num
    f_scan(i) = safe_eval(f_mle, k_scan(i));
end

info.k_scan = k_scan;
info.f_scan = f_scan;

root_bracket = [];

f_low = safe_eval(f_mle, k_low);
f_up  = safe_eval(f_mle, k_up);

info.f_low = f_low;
info.f_up  = f_up;

if isfinite(f_low) && abs(f_low) < tol
    k = k_low;
    info.usedBisection = true;
    info.iterations = 0;

elseif isfinite(f_up) && abs(f_up) < tol
    k = k_up;
    info.usedBisection = true;
    info.iterations = 0;

else
    % Prefer using the endpoint interval if a sign change exists.
    if isfinite(f_low) && isfinite(f_up) && f_low * f_up < 0
        root_bracket = [k_low, k_up];
    else
        % If there is no sign change at the endpoints,
        % search for an internal interval with a sign change.
        for i = 1:(scan_num - 1)
            f1 = f_scan(i);
            f2 = f_scan(i + 1);

            if isfinite(f1) && isfinite(f2)
                if abs(f1) < tol
                    root_bracket = [k_scan(i), k_scan(i)];
                    break;
                elseif f1 * f2 < 0
                    root_bracket = [k_scan(i), k_scan(i + 1)];
                    break;
                end
            end
        end
    end

    if ~isempty(root_bracket)

        if root_bracket(1) == root_bracket(2)
            k = root_bracket(1);
            info.usedBisection = true;
            info.iterations = 0;
        else
            a = root_bracket(1);
            b = root_bracket(2);

            fa = safe_eval(f_mle, a);
            fb = safe_eval(f_mle, b);

            if ~isfinite(fa) || ~isfinite(fb) || fa * fb > 0
                error('Invalid initial interval for the bisection method. Please check the search interval of k.');
            end

            iter = 0;
            maxIter = 1000;

            while (b - a) > tol && iter < maxIter
                iter = iter + 1;

                mid = (a + b) / 2;
                fm = safe_eval(f_mle, mid);

                if ~isfinite(fm)
                    error('A non-finite value appeared in f_mle(k) during the bisection process.');
                end

                if abs(fm) < tol
                    a = mid;
                    b = mid;
                    break;
                end

                if fa * fm < 0
                    b = mid;
                    fb = fm;
                else
                    a = mid;
                    fa = fm;
                end
            end

            k = (a + b) / 2;

            info.usedBisection = true;
            info.iterations = iter;
        end

    else
        warning('No sign-changing interval of f_mle(k)=0 was found in [%g, %g]. Searching for the point that minimizes |f_mle(k)|.', ...
                k_low, k_up);

        valid = isfinite(f_scan);

        if any(valid)
            [~, idx_local] = min(abs(f_scan(valid)));
            valid_idx = find(valid);
            idx = valid_idx(idx_local);
            k0 = k_scan(idx);
        else
            k0 = (k_low + k_up) / 2;
        end

        try
            obj = @(kk) abs(safe_eval(f_mle, kk));
            options = optimset('TolX', tol);
            k = fminbnd(obj, k_low, k_up, options);
        catch
            k = k0;
        end

        info.usedBisection = false;
        info.iterations = NaN;
    end
end

[mu, lambda] = solve_mu_lambda_strict(k, x, n, mu_lb, mu_ub);

xi = x - mu;

info.lambda = lambda;
info.k = k;
info.mu = mu;

info.logL = weibull3_loglike_internal(x, lambda, k, mu);

info.lambda_check = (mean(xi.^k))^(1 / k);
info.lambda_error = abs(info.lambda_check - lambda);

info.res_mu = residual_eq46(mu, k, x, n);

info.res_k = compute_f_mle_strict(k, x, n, mu_lb, mu_ub);

info.res_mu_norm = abs(info.res_mu) / n;
info.res_k_norm  = abs(info.res_k) / n;

end


function f = compute_f_mle_strict(k, x, n, mu_lb, mu_ub)

    if k <= 0 || ~isfinite(k)
        f = NaN;
        return;
    end

    [mu, lambda] = solve_mu_lambda_strict(k, x, n, mu_lb, mu_ub);

    xi = x - mu;

    if lambda <= 0 || any(xi <= 0)
        f = NaN;
        return;
    end

    z = xi ./ lambda;

    f = n / k + sum(log(xi)) - n * log(lambda) - ...
        sum((z.^k) .* log(z));

end


function [mu, lambda] = solve_mu_lambda_strict(k, x, n, mu_lb, mu_ub)

    if k <= 0 || ~isfinite(k)
        error('k must be a positive finite value.');
    end

    res_mu = @(mm) residual_eq46(mm, k, x, n);

    scan_num = 400;
    mu_grid = linspace(mu_lb, mu_ub, scan_num);
    r_grid = nan(size(mu_grid));

    for i = 1:scan_num
        r_grid(i) = safe_eval(res_mu, mu_grid(i));
    end

    candidates = [];

    for i = 1:(scan_num - 1)
        r1 = r_grid(i);
        r2 = r_grid(i + 1);

        if isfinite(r1) && isfinite(r2)
            if r1 == 0
                candidates(end + 1, 1) = mu_grid(i);
            elseif r1 * r2 < 0
                try
                    root = fzero(res_mu, [mu_grid(i), mu_grid(i + 1)]);
                    candidates(end + 1, 1) = root;
                catch
                    % If fzero fails, ignore this interval.
                end
            end
        end
    end

    try
        obj = @(mm) abs(safe_eval(res_mu, mm));
        options = optimset('TolX', 1e-10);
        mu_min = fminbnd(obj, mu_lb, mu_ub, options);
        candidates(end + 1, 1) = mu_min;
    catch
        % Ignore.
    end

    if isempty(candidates)
        error('Failed to solve the location parameter mu. Please check the search interval of mu.');
    end

    candidates = unique(candidates);
    logL_vals = -Inf(size(candidates));

    for i = 1:length(candidates)
        mu_i = candidates(i);
        xi_i = x - mu_i;

        if mu_i < min(x) && all(xi_i > 0)
            lambda_i = (mean(xi_i.^k))^(1 / k);

            if isfinite(lambda_i) && lambda_i > 0
                logL_vals(i) = weibull3_loglike_internal(x, lambda_i, k, mu_i);
            end
        end
    end

    [bestLogL, idx] = max(logL_vals);

    if ~isfinite(bestLogL)
        error('All candidate values of mu are invalid. Please check the data or the search interval.');
    end

    mu = candidates(idx);

    xi = x - mu;

    if any(xi <= 0)
        error('The estimated mu does not satisfy mu < min(x).');
    end

    lambda = (mean(xi.^k))^(1 / k);

end


function r = residual_eq46(mu, k, x, n)

    xi = x - mu;

    if any(xi <= 0) || k <= 0
        r = Inf;
        return;
    end

    denominator = sum(xi.^k);

    if denominator <= 0 || ~isfinite(denominator)
        r = Inf;
        return;
    end

    r = (1 - k) * sum(1 ./ xi) + ...
        k * n * sum(xi.^(k - 1)) / denominator;

end


function lnL = weibull3_loglike_internal(x, lambda, k, mu)

    x = x(:);
    xi = x - mu;

    if lambda <= 0 || k <= 0 || any(xi <= 0)
        lnL = -Inf;
        return;
    end

    n = length(x);

    lnL = n * log(k) - n * k * log(lambda) + ...
          (k - 1) * sum(log(xi)) - ...
          sum((xi ./ lambda).^k);

end


function y = safe_eval(fun, val)

    try
        y = fun(val);
        if isempty(y) || ~isscalar(y)
            y = NaN;
        end
        if ~isfinite(y)
            y = NaN;
        end
    catch
        y = NaN;
    end

end