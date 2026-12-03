function main()
    alpha = 0.4;
    T = 40;
    U0 = 3;
    kappa = 2;
    lambda = -1;
    rho = -2;
    tau_list = 2.^(-7:-1:-11);
    Nt_list = round(T ./ tau_list);

    nonlinear_case = 1;

    error_list = zeros(length(Nt_list),1);

    for k = 1:length(Nt_list)
        Nt = Nt_list(k);
        tau = tau_list(k);
        [t, U] = solver(alpha, T, lambda, kappa, rho, Nt, U0);
        u_exact = exact_solution(t, alpha, nonlinear_case);
        error_list(k) = max(abs(U-u_exact)) / max(abs(u_exact));
    end

    [order_list, ~] = convergence_order(tau_list, error_list);

    order_str = strings(length(tau_list),1);

    for k = 2:length(tau_list)
        order_str(k) = sprintf('%.4f', order_list(k-1));
    end

    result = table(tau_list(:), error_list, order_str, 'VariableNames', {'Tau','MaxRelativeError','Order'});
    fprintf('\nMaximum relative errors and convergence orders:\n');
    disp(result);
end



function omega = fractional_weights_fft(alpha, Nt)

    M = 2^nextpow2(2*(Nt+1));
    R = exp(-6/M);

    theta = 2*pi*(0:M-1)'/M;
    z = R*exp(1i*theta);

    delta = 3/2 - 2*z + 0.5*z.^2;

    F = delta.^alpha;

    coeff = fft(F)/M;

    k = (0:Nt)';
    omega = real(coeff(1:Nt+1)./(R.^k));
end




function [t, U] = solver(alpha, T, lambda, kappa, rho, Nt, U0)
    tau = T / Nt;
    t = (0:Nt)' * tau;

    omega = fractional_weights_fft(alpha, Nt);
    b = cumsum(omega);
    omega0 = omega(1);

    U = zeros(Nt+1, 1);
    U(1) = U0;

    tau_alpha = tau^alpha;
    U(2) = (omega0+tau_alpha*(rho+kappa)) * U0 / (omega0 - tau_alpha*(lambda - kappa));

    for n = 2:Nt
        hitstory_term = 0;
        for j = 1:n-1
            hitstory_term = hitstory_term + omega(n-j+1) * U(j+1);
        end
        U(n+1) = (-hitstory_term + b(n)*U(1) + tau^alpha*(rho+kappa)*(2*U(n)-U(n-1))) / (omega0-tau^alpha*(lambda-kappa));
    end
end

function omega = fractional_weights(alpha, Nt)
    d0 = 3/2;
    d1 = -2;
    d2 = 1/2;

    omega = zeros(Nt+1, 1);
    omega(1) = d0^alpha;

    for n = 1:Nt
        s = (((alpha + 1) - n) * d1) * omega(n);
        if n >= 2
            s = s + ((2*(alpha + 1) - n) * d2) * omega(n-1);
        end
        omega(n+1) = s / (n * d0);
    end
end

function E = mlf(alpha, x)
    x = x(:);
    E = ones(size(x));
    for k = 1:numel(x)
        if x(k) > 0
            xx = x(k);
            E(k) = sin(pi*alpha)/(pi*alpha) * xx * integral(@(y) exp(-y.^(1/alpha)) ./ (y.^2 + 2*cos(pi*alpha)*xx*y + xx^2), 0, Inf, 'AbsTol', 1e-13);
      end
   end
end

function u = exact_solution(t, alpha, nonlinear_case)
    if nonlinear_case == 1
        u = 3*mlf(alpha, 3*t.^alpha);
    end
end

function [p, result] = convergence_order(tau_list, error_list)
    tau_list = tau_list(:);
    error_list = error_list(:);

    % Calculate convergence orders
    p = log(error_list(1:end-1) ./ error_list(2:end)) ./ ...
        log(tau_list(1:end-1) ./ tau_list(2:end));

    % The first time step has no convergence order
    order_str = strings(length(tau_list), 1);
    order_str(1) = "—";
    order_str(2:end) = compose('%.4f', p);

    % Construct table in a format similar to the paper
    result = table( ...
        tau_list, ...
        error_list, ...
        order_str, ...
        'VariableNames', ...
        {'Tau', 'MaxRelativeError', 'Order'});

end