clear; clc;

% Define parameters
DT = 0.004;
DR = 0.1;
T_MAX = 500*60;
D = 1;
pL = 500;
p0 = 50;
E = 15;
B = 20;
R = 2;
L = 100;
tau0 = 1.35e-17;
kBT = 4e-21;

% Declare variables
num_steps = round(T_MAX / DT);              % number of time steps [-]
num_latt_pts = round(L / DR);               % number of lattice points [-]

sigma_values = linspace(0, 1.6e-19, 10);
sigma_values = [sigma_values, linspace(1.61e-19, 2.17e-19, 50)];
engulfment_times = zeros(length(sigma_values),1); % total engulfment time
R_cell = 10;

% Loop over sigma values
for sigma_idx = 1:length(sigma_values)
    disp(sigma_values(sigma_idx));
    sigma = sigma_values(sigma_idx);       % current sigma value
    
    % Initial conditions
    p = zeros(2, num_latt_pts);    % receptor density [/um]
    a = zeros(num_steps, 1);               % cup size [um]
    p_plus = zeros(num_steps, 1);          % receptor density at cup edge

    for i = 1:num_latt_pts
        p(1, i) = p0;
    end

    a(1) = 0;

    % Main simulation loop
    for i = 2:num_steps
        % % Calculate p at edge of cup [/um]
        % p_plus(i) = fzero(@(p_plus) p_plus/pL - log(p_plus/pL) - E + ...
        %                   (2*B)/(pL*R^2) + 2 * sigma * a(i-1) / R_cell^2 - 1, [1e-23 pL]);
        % Calculate p at edge of cup [/um]
        p_plus(i) = fzero(@(p_plus) p_plus/pL - log(p_plus/pL) - E + ...
            (2*B)/(pL*R^2) + sigma * a(i-1)^2 / (pL*R_cell^2*kBT) ...
            + 2*tau0/(pL*kBT) - 1, [1e-10 pL]);
        % Find cup size in lattice steps
        a_latt_pts = round(a(i-1) / DR + 1);

        % Set p to pL within cup
        for j = 1:a_latt_pts-1
            p(2, j) = pL;
        end
        % Impose p_plus boundary condition
        p(2, a_latt_pts) = p_plus(i);
        % Diffuse p outside cup
        for j = a_latt_pts+1:num_latt_pts-1
            p(2, j) = p(1, j) + ...
                (D * DT) * ((p(1, j+1) - p(1, j)) / DR / (DR * j) + ...
                (p(1, j-1) - 2 * p(1, j) + p(1, j+1)) / (DR^2));
        end
        % Impose no flux condition at r=L
        p(2, num_latt_pts) = p(1, num_latt_pts) + ...
                             (D * DT) / (DR^2) * (p(1, num_latt_pts-1) - p(1, num_latt_pts));

        % Update cup size
        p_dash_plus = (p(2, a_latt_pts+1) - p(2, a_latt_pts)) / DR;
        a_dot = D * p_dash_plus / (pL - p_plus(i));
        a(i) = a(i-1) + a_dot * DT;

        % Break if engulfment is complete
        if a(i) > pi * R
            engulfment_times(sigma_idx) = (i-1) * DT/60;
            break;
        end
        p(1,:) = p(2,:);
    end
    if (engulfment_times(sigma_idx) == 0)
        engulfment_times(sigma_idx) = T_MAX/60;
    end
    disp(engulfment_times(sigma_idx));
end

% Plot total engulfment time vs sigma
clf;
plot(sigma_values(1:20)*1e15, engulfment_times(1:20), 'LineWidth', 8);
xlabel('Tension modulus, C_t(fN/m)', 'Interpreter', 'tex');
ylabel('Total engulfment time (min)', 'Interpreter', 'tex');
% title('Engulfment Time vs Tension Modulus');
set(gca, 'FontSize', 55, 'LineWidth', 6);
xlim([0, 0.00025])
% grid on;