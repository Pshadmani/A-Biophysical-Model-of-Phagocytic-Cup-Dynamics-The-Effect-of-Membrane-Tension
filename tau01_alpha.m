clear; clc;

% Define B_1 values to test
tau01_values = [linspace(0, 0.005, 50), linspace(0.005, 0.1, 20)];  % adjust range and resolution as needed
% tau01_values = [tau01_values linspace(0.005, 0.05, 50)];  % adjust range and resolution as needed

alpha_values = zeros(size(tau01_values));  % to store the exponent α for each B_1

for idx = 1:length(tau01_values)
    tau01 = tau01_values(idx);
    idx
    % Parameters
    DT = 3e-5;
    DR = 0.01;
    T_MAX = 30;
    D = 1;
    pL = 500;
    p0 = 50;
    E = 15;
    B = 20;
    R = 0.95;
    L = 100;
    kBT = 4e-21;
    sigma = 1e-19;
    tau00 = 1.35e-17;  

    Ds = 1;
    tau = 0.5;
    beta = 0.5;
    R_cell = 10;
    
    num_steps = round(T_MAX / DT);
    num_latt_pts = round(L / DR);
    p = zeros(2, num_latt_pts);
    a = zeros(num_steps, 1);
    p_plus = zeros(num_steps, 1);
    tau0 = zeros(num_steps, 1);
    S = zeros(2, num_latt_pts);
    t = 0:DT:T_MAX;
    S_plus = zeros(num_steps, 1);
    p(1, :) = p0;
    a(1) = 0;
    tau0(1) = tau00;

    for i = 2:num_steps
        p_plus(i) = fzero(@(p_plus) p_plus/pL - log(p_plus/pL) - E + (2*B)/(pL*R^2) + sigma * a(i-1)^2 / (pL*R_cell^2*kBT) + 2*tau0(i-1)/(pL*kBT) - 1, [1e-10 pL]);
    
        a_latt_pts = round(a(i-1) / DR) + 1;
        p(2, 1:a_latt_pts-1) = pL;
        p(2, a_latt_pts) = p_plus(i);

        for j = a_latt_pts+1:num_latt_pts-1
            p(2,j) = p(1,j) + (D*DT)*((p(1,j+1)-p(1,j))/(DR*DR*j) + ...
                (p(1,j-1)-2*p(1,j)+p(1,j+1))/(DR^2));
        end
        p(2,end) = p(1,end) + (D*DT)/(DR^2)*(p(1,end-1)-p(1,end));

        for j = 1:num_latt_pts
            S(2,j) = S(1,j) - S(1,j)*DT/tau;
        end
        for j = 1:a_latt_pts
            S(2,j) = S(2,j) + beta*pL*DT;
        end
        for j = 2:num_latt_pts-1
            S(2,j) = S(2,j) + (Ds*DT)*((S(1,j+1)-S(1,j))/(DR*DR*j) + ...
                (S(1,j-1)-2*S(1,j)+S(1,j+1))/(DR^2));
        end
        S(2,1) = S(2,1) + (Ds*DT)/(DR^2)*(S(1,2)-S(1,1)) + (Ds*DT)*S(1,2)/(DR*DR*j);
        S(2,end) = S(2,end) + (Ds*DT)/(DR^2)*(S(1,end-1)-S(1,end)) - (Ds*DT)*S(1,end-1)/(DR*DR*j);
        S_plus(i) = S(2,a_latt_pts);

        p_dash_plus = (p(2,a_latt_pts+1)-p(2,a_latt_pts))/DR;
        a_dot = D*p_dash_plus / (pL - p_plus(i));
        a(i) = a(i-1) + a_dot * DT;
        tau0(i) = tau00/(1 + S_plus(i) * tau01);

        if a(i) > pi * R
            break;
        end

        p(1,:) = p(2,:);
        S(1,:) = S(2,:);
    end

    a = a(:);
    t_vec = t(1:length(a))';

    % Fit a(t) = A * t^alpha
    initial_guess = [0.1, 0.1];
    model = @(params, t) params(1) * t.^params(2);
    params_fit = lsqcurvefit(model, initial_guess, t_vec, a);

    alpha_values(idx) = params_fit(2);  % Save fitted exponent
end

% Plot alpha vs B_1
clf;
fs = 30; lw = 8;

plot(tau01_values, alpha_values, 'LineWidth', lw);
xlabel('C_{c1}');
ylabel('\alpha (power-law exponent)');
set(gca, 'FontSize', fs, 'LineWidth', lw);
