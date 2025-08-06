function [t_end,start] = run_simulation(E, sigma, pL, p0, R, B, D, tau0, T_MAX, R_cell, Ds, tau, beta)
fprintf('Running simulation with parameters:\n');
fprintf('E = %.2f, sigma = %.2e, pL = %.2f, p0 = %.2f, R = %.2f, B = %.2f, D = %.2f, tau0 = %2f, T_MAX = %.2f, R_cell = %.2f, Ds = %.2f, tau = %.2f, beta = %.2f\n', ...
    E, sigma, pL, p0, R, B, D, tau0, T_MAX, R_cell, Ds, tau, beta);
start = 0;
%Define parameters
DT = 0.002;                                %time step [s]
DR = 0.1;                                  %lattice step [um]
L = 80;                                   %membrane length [um]
% B0 = B;
% B_1 = 0.001;
tau00 = tau0;
tau01 = 0.005;
%signalling molecules parameters
                                   %degredation rate [1/s]
kBT = 4e-21;
err_count = 0;
t_end = 0;
%Declare variables
num_steps = round(T_MAX/DT);                %number of time steps [-]
num_latt_pts = round(L/DR);                 %number of lattice points [-]

p = zeros(2,num_latt_pts);                  %receptor density [/um]
S = zeros(2,num_latt_pts);                  %Signalling molecule density [/um]
a = zeros(num_steps,1);                     %cup size [um]
% R_cell = 10;

%Initial conditions
for i = 1:num_latt_pts
    p(1,i) = p0;
end
a(1) = 0;

%Main loop over time
for i = 2:num_steps
    if (i ==3)
        start = 1;
    end
    % calculate p at edge of cup [/um]
    % p_plus = fzero(@(p_plus) p_plus/pL - log(p_plus/pL) - E + (2*B)/(pL*R^2) + sigma * a(i-1) / (pL*R_cell^2) - 1 , [1e-10 pL]);
    p_plus = fzero(@(p_plus) p_plus/pL - log(p_plus/pL) - E + (4*B)/(pL*R^2) + sigma * a(i-1)^2 / (pL*R_cell^2*kBT)+ 2*tau0/(pL*kBT) - 1, [1e-50 pL]);
    %find cup size in lattice steps
    a_latt_pts = round(a(i-1)/DR + 1);

    %set p to pL within cup
    for j = 1:a_latt_pts-1
        p(2,j) = pL;
    end
    %impose p_plus boundary condition
    p(2,a_latt_pts) = p_plus;
    %diffuse p outside cup
    for j = a_latt_pts+1:num_latt_pts-1
        p(2,j) = p(1,j) + (D*DT)*((p(1,j+1)-p(1,j))/DR/(DR * j)+ (p(1,j-1)-2*p(1,j)+p(1,j+1))/(DR^2));
    end
    %impose no flux condition at r=L
    p(2,num_latt_pts) = p(1,num_latt_pts) + (D*DT)/(DR^2) * (p(1,num_latt_pts-1)-p(1,num_latt_pts));

    % % S production within the cup
    % for j = 2:a_latt_pts-1
    %     S(i,j) = S(i-1,j) + (Ds*DT)*((S(i-1,j+1)-S(i-1,j))/DR/(DR * j)+ (S(i-1,j-1)-2*S(i-1,j)+S(i-1,j+1))/(DR^2)) + beta * pL * DT - 1/tau * DT * S(i-1,j);
    % end
    % % S outside the cup
    % if (a_latt_pts > 2)
    %     for j = a_latt_pts:num_latt_pts-1
    %         S(i,j) = S(i-1,j) + (Ds*DT)*((S(i-1,j+1)-S(i-1,j))/DR/(DR * j)+ (S(i-1,j-1)-2*S(i-1,j)+S(i-1,j+1))/(DR^2)) - 1/tau * DT * S(i-1,j);
    %     end
    %
    %     c1 = abs(a(i-1)/DR - round(a(i-1)/DR));
    %     c2 = sign(a(i-1)/DR - round(a(i-1)/DR));
    %     S_plus = S(i, a_latt_pts) * (1-c1) + S(i, a_latt_pts + c2) * c1;
    % end
    for j = 1:num_latt_pts
        S(2,j) = S(1,j) - S(1,j)*DT/tau;
    end

    for j = 1:a_latt_pts-1
        S(2,j) = S(2,j) + beta*pL*DT;
    end

    for j = 2:num_latt_pts-1
        S(2,j) = S(2,j) + (Ds*DT)*((S(1,j+1)-S(1,j))/(DR*DR*j) + ...
            (S(1,j-1)-2*S(1,j)+S(1,j+1))/(DR^2));
    end

    S(2,1) = S(2,1) + (Ds*DT)/(DR^2)*(S(1,2)-S(1,1)) + (Ds*DT)*S(1,2)/(DR*DR*j);
    S(2,end) = S(2,end) + (Ds*DT)/(DR^2)*(S(1,end-1)-S(1,end)) - (Ds*DT)*S(1,end-1)/(DR*DR*j);

    S_plus = S(2,a_latt_pts);
    %impose no flux condition at r=L
    S(2,num_latt_pts) = S(1,num_latt_pts) + (Ds*DT)/(DR^2) * (S(1,num_latt_pts-1)-S(1,num_latt_pts)) - 1/tau * S(1,num_latt_pts) * DT;
    %impose no flux condition at r=0
    S(2,1) = S(1,1) + (Ds*DT)/(DR^2) * (S(1,2)-S(1,1));

    %update cup size
    p_dash_plus = (p(2,a_latt_pts+1)-p(2,a_latt_pts))/DR;
    a_dot = D*p_dash_plus / (pL-p_plus);
    % 
    % if (a_dot < 0)
    %     a_dot = 0;
    %     err_count = err_count + 1;
    % end
    % if (err_count > 500)
    %     if (a(i-1) > 0.1 * pi)
    %         disp([num2str(a(i-1)),',    stalled']);
    %         t_end = DT * i / 60;
    %     end
    %     return;
    % end

    a(i) = a(i-1) + a_dot * DT;
    
    % tau0 = tau00/(1 + S_plus * tau01);

    % B = B0/(1 + S_plus * B_1);

    if (a(i) > pi * R)
        t_end = DT * i / 60;
        disp([num2str(a(i-1)),',    completed in: ', num2str(t_end)]);
        return;
    end
    % if (S_plus > S0 && v0 == 0)
    %     v0 = v;
    % end
    p(1,:) = p(2,:);
    S(1,:) = S(2,:);
end
t_end = T_MAX/60;
% p(1,end)
end
