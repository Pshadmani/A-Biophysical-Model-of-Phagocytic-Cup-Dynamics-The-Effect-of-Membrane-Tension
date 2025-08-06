clear; clc;

%Define parameters
DT = 3e-5;               %time step [s]
DR = 0.01;                  %lattice step [um]
T_MAX = 60;             %simulation time [s]
D = 1;                      %diffusion constant [um^2/s]
pL = 500;                   %bound receptor density [/um]
p0 = 50;                    %initial receptor density [/um]
E = 15;                     %ligand-receptor binding energy [-]
B = 20;                     %bending modulus [-]
R = 1.0;                    %target radius [um]
L = 100;                    %membrane length [um]
kBT = 4e-21;
sigma = 1e-19;              %membrane tension constant [uN/um]
R_cell = 10;

%signalling molecules parameters
Ds=1;                       %Molecule diffusion rate [um^2/s]
tau=0.5;                    %half life [s]
beta=0.5;                   %Degredation rate [1/s]

num_steps = round(T_MAX/DT);
num_latt_pts = round(L/DR);
r = linspace(DR,R,num_latt_pts);
t = 0:DT:num_steps*DT;

% Sigma range
% tau01_vals = [linspace(0.005, 0.005, 70), linspace(0.015, 0.04, 20)];  %range of sigma values
tau0  = 1.35e-17;
tau00 = 1.35e-17;
tau01_vals = [0, 0.0005, 0.001];
    % , 0.005, 0.01];
% tau01_vals = [tau01_vals, linspace(0.0001, 0.002, 25)];
% tau01_vals = 0.001;
engulfment_times = zeros(size(tau01_vals));           %to store stall times
% Indices for three selected B1 values
% sample_idxs = [1, round(numel(tau01_vals)/2), numel(tau01_vals)];
sample_idxs = [1,2,3,4];
a_time_evolution = zeros(numel(sample_idxs), length(t));

for k = 1:numel(tau01_vals)
    tau01 = tau01_vals(k);
    disp(tau01)

    %Declare variables
    num_steps = round(T_MAX / DT);               % number of time steps
    num_latt_pts = round(L / DR);                % number of lattice points
    r = linspace(DR, R, num_latt_pts);           % radial coordinate
    p = zeros(2, num_latt_pts);          % receptor density [/um]
    a = zeros(num_steps, 1);                     % cup size [um]
    S = zeros(2,num_latt_pts);           %Signalling molecule density [1/um^2]
    t = 0:DT:num_steps * DT;                     % time vector
    S_plus = zeros(num_steps, 1);
    % Initial conditions
    p(1, :) = p0;
    a(1) = 0;

    % Main simulation loop
    for i = 2:num_steps
        % Calculate p at edge of cup [/um]
        p_plus(i) = fzero(@(p_plus) p_plus/pL - log(p_plus/pL) - E + ...
            (2*B)/(pL*R^2) + sigma * a(i-1)^2 / (pL*R_cell^2*kBT) ...
            + 2*tau0/(pL*kBT) - 1, [1e-10 pL]);

        % Find cup size in lattice steps
        a_latt_pts = round(a(i-1) / DR + 1);

        % Set p to pL within cup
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

        for j = 1:a_latt_pts-1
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
        tau0 = tau00/(1 + S_plus(i) * tau01);

        if a(i) > pi * R
            engulfment_times(k) = i * DT;
            break;
        end
        p(1,:) = p(2,:);
        S(1,:) = S(2,:);
    end
    % Save a(t) if this is one of the selected B1 indices
    sample_idx = find(sample_idxs == k);
    if ~isempty(sample_idx)
        a_time_evolution(sample_idx, 1:size(a,1)) = a;
    end
end

%Plot results
clf;
fs = 24; lw = 6;
% subplot(1,2,1);
plot(sort(tau01_vals), engulfment_times/60, '-', 'LineWidth', lw);
set(gca, 'FontSize', fs, 'LineWidth', lw);
xlabel('\tau_{0,1} ({\muN}/{\mum})');
ylabel('Total engulfment Time (min)');
 
% subplot(1,2,2);
for i = 100:size(a_time_evolution,2)
    if (a_time_evolution(1,i) == 0)
        elnum = i-1;
        break;
    end
end
plot(t(1:elnum)/60, a_time_evolution(1,1:elnum), 'LineWidth', lw); 
hold on;
for i = 100:size(a_time_evolution,2)
    if (a_time_evolution(2,i) == 0)
        elnum = i-1;
        break;
    end
end
plot(t(1:elnum)/60, a_time_evolution(2,1:elnum), 'LineWidth', lw);

for i = 100:size(a_time_evolution,2)
    if (a_time_evolution(3,i) == 0)
        elnum = i-1;
        break;
    end
end
plot(t(1:elnum)/60, a_time_evolution(3,1:elnum), 'LineWidth', lw);

for i = 100:size(a_time_evolution,2)
    if (a_time_evolution(4,i) == 0)
        elnum = i-1;
        break;
    end
end
plot(t(1:elnum)/60, a_time_evolution(4,1:elnum), 'LineWidth', lw);

legend(['\tau_{0,1} = ' num2str(tau01_vals(sample_idxs(1))), '\mum^2'], ...
       ['\tau_{0,1} = ' num2str(tau01_vals(sample_idxs(2))), '\mum^2'], ...
       ['\tau_{0,1} = ' num2str(tau01_vals(sample_idxs(3))), '\mum^2'], ...
       ['\tau_{0,1} = ' num2str(tau01_vals(sample_idxs(4))), '\mum^2'], 'Location', 'southeast');
xlabel('Time (min)');
ylabel('Cup Size a(t) (\mum)');
