clc;clear;close all;
simulation_number = 150;

%Define default parameters
T_MAX = 15*60*1;                            %simulation time [s]
D = 1;                                      %diffusion constant [um^2/s]
pL = 500;                                   %bound receptor density [1/um^2]
p0 = 50;                                    %initial receptor density [1/um^2]
E = 15;                                     %ligand-receptor binding energy [-]
B = 10;                                     %bending modulus [-]
R = 2;                                      %bead size [um]
sigma = 1e-19;                              %membrane tension constant [uN/um]
tau0 = 1.35e-17;
R_cell = 10;

Ds=1;                                       %molecule diffusion rate [um^2/s]
tau=0.5;                                    %half life [s]
beta=0.5;

% Define parameter ranges
E_vals = linspace(14.93, 16, simulation_number);
sigma_vals = linspace(0, 1e-17, simulation_number);
% 497.16
pL_vals = [linspace(497.2, 500, 50), linspace(500, 700, 50), linspace(700, 7000, 50)];
% p0_vals = [linspace(45.8971, 46.9067, 2), linspace(46.9067, 48, (simulation_number - 2)/2), linspace(48, 100, (simulation_number - 2)/2)];
p0_vals = [linspace(46, 100, simulation_number)];
R_vals = [linspace(0.34837, 0.5, simulation_number), linspace(0.5, 8, simulation_number), linspace(8, 10, simulation_number)];
R_cell_vals = linspace(1.04, 2, simulation_number);
B_vals = linspace(25, 48.7075, simulation_number);
D_vals = linspace(0.001, 1, simulation_number);
tau0_vals = linspace(1.28e-17, 1.3577e-17, simulation_number);
Ds_vals = linspace(0.01, 0.6, simulation_number);
tau_vals = linspace(0.01, 0.5, simulation_number);
beta_vals = linspace(0.01, 0.5, simulation_number);

% Preallocate results
engulf_time_E = zeros(size(E_vals));
engulf_time_sigma = zeros(size(sigma_vals));
engulf_time_pL = zeros(size(pL_vals));
engulf_time_p0 = zeros(size(p0_vals));
engulf_time_R = zeros(size(R_vals));
engulf_time_B = zeros(size(B_vals));
engulf_time_D = zeros(size(D_vals));
engulf_time_tau0 = zeros(size(tau0_vals));
engulf_time_rcell = zeros(size(R_cell_vals));
engulf_time_ds = zeros(size(Ds_vals));
engulf_time_tau = zeros(size(tau_vals));
engulf_time_beta = zeros(size(beta_vals));

started_E = zeros(size(E_vals));
started_sigma = zeros(size(sigma_vals));
started_pL = zeros(size(pL_vals));
started_p0 = zeros(size(p0_vals));
started_R = zeros(size(R_vals));
started_B = zeros(size(B_vals));
started_D = zeros(size(D_vals));
started_tau0 = zeros(size(tau0_vals));
started_rcell = zeros(size(R_cell_vals));
started_ds = zeros(size(Ds_vals));
started_tau = zeros(size(tau_vals));
started_beta = zeros(size(beta_vals));

for i = 1:simulation_number
    % [engulf_time_E(i), started_E(i)] = run_simulation(E_vals(i), sigma, pL, p0, R, B, D, tau0, 10*60, R_cell, Ds, tau, beta);
    % [engulf_time_sigma(i), started_sigma(i)] = run_simulation(E, sigma_vals(i), pL, p0, R, B, D, tau0, T_MAX, R_cell, Ds, tau, beta);
    [engulf_time_pL(i), started_pL(i)] = run_simulation(E, sigma, pL_vals(i), p0, R, B, D, tau0, 220*60, R_cell, Ds, tau, beta);
    % [engulf_time_p0(i), started_p0(i)] = run_simulation(E, sigma, pL, p0_vals(i), R, B, D, tau0, 27*60, R_cell, Ds, tau, beta);
    % engulf_time_R(3*(i-1)+1) = run_simulation(E, sigma, pL, p0, R_vals(3*(i-1)+1), B, D, tau0, T_MAX*4, R_cell, Ds, tau, beta);
    % engulf_time_R(3*(i-1)+2) = run_simulation(E, sigma, pL, p0, R_vals(3*(i-1)+2), B, D, tau0, T_MAX*4, R_cell, Ds, tau, beta);
    % engulf_time_R(3*(i-1)+3) = run_simulation(E, sigma, pL, p0, R_vals(3*(i-1)+3), B, D, tau0, T_MAX*4, R_cell, Ds, tau, beta);
    % [engulf_time_B(i), started_B(i)] = run_simulation(E, sigma, pL, p0, R, B_vals(i), D, tau0, 25*60, R_cell, Ds, tau, beta);
    % [engulf_time_D(i), started_D(i)] = run_simulation(E, sigma, pL, p0, R, B, D_vals(i), tau0, 40*60, R_cell, Ds, tau, beta);
    % [engulf_time_tau0(i), started_tau0(i)] = run_simulation(E, sigma, pL, p0, R, B, D, tau0_vals(i), 10*60, R_cell, Ds, tau, beta);
    % [engulf_time_rcell(i), started_rcell(i)] = run_simulation(E, sigma, pL, p0, R, B, D, tau0, T_MAX, R_cell_vals(i), Ds, tau, beta);
    % [engulf_time_ds(i), started_ds(i)] = run_simulation(E, sigma, pL, p0, R, B, D, tau0, 300*60, R_cell, Ds_vals(i), tau, beta);
    % [engulf_time_tau(i), started_tau(i)] = run_simulation(E, sigma, pL, p0, R, B, D, tau0, T_MAX, R_cell, Ds, tau_vals(i), beta);
    % [engulf_time_beta(i), started_beta(i)] = run_simulation(E, sigma, pL, p0, R, B, D, tau0, 300*60, R_cell, Ds, tau, beta_vals(i));
end

fs = 20; lw = 6; lw2 = 3;
% % Plot
% % subplot(3,3,1);
% figure;
% plot(E_vals, engulf_time_E, 'LineWidth', lw);
% hold on;
% plot(E_vals, started_E, 'LineWidth', lw);
% xlabel('C_b (receptor-ligand bond strength)'); ylabel('Engulfment Time (min)');
% set(gca, 'FontSize', fs, 'LineWidth', lw2);
% 
% % subplot(3,3,2);
% figure;
% plot(sigma_vals, engulf_time_sigma, 'LineWidth', lw);
% hold on;
% plot(sigma_vals, started_sigma, 'LineWidth', lw);
% xlabel('C_t (Tension Modulus)'); ylabel('Engulfment Time (min)');
% set(gca, 'FontSize', fs, 'LineWidth', lw2);
% 
% 
% % subplot(3,3,3);
% figure;
% plot(tau0_vals, engulf_time_tau0, 'LineWidth', lw);
% xlabel('\tau_0 (Initial membrane tension)'); ylabel('Engulfment Time (min)');
% hold on;
% plot(tau0_vals, started_tau0, 'LineWidth', lw);
% set(gca, 'FontSize', fs, 'LineWidth', lw2);
% 
% subplot(3,3,4);
figure;
plot(pL_vals, engulf_time_pL, 'LineWidth', lw);
xlabel('\rho_L (Ligand Density)'); ylabel('Engulfment Time (min)');
hold on;
% plot(pL_vals, started_pL, 'LineWidth', lw);
set(gca, 'FontSize', fs, 'LineWidth', lw2);

% % subplot(3,3,5);
% figure;
% plot(p0_vals, engulf_time_p0, 'LineWidth', lw);
% xlabel('\rho_0 (Initial Receptor Density)'); ylabel('Engulfment Time (min)');
% hold on;
% plot(p0_vals, started_p0, 'LineWidth', lw);
% set(gca, 'FontSize', fs, 'LineWidth', lw2);
% 
% % subplot(3,3,6);
% figure;
% plot(R_vals, engulf_time_R, 'LineWidth', lw);
% xlabel('R_{target} (Target Diameter)'); ylabel('Engulfment Time (min)');
% hold on;
% plot(R_vals, started_R, 'LineWidth', lw);
% set(gca, 'FontSize', fs, 'LineWidth', lw2);
% 
% % subplot(3,3,7);
% figure;
% plot(B_vals, engulf_time_B, 'LineWidth', lw);
% xlabel('C_c (Bending Modulus)'); ylabel('Engulfment Time (min)');
% hold on;
% plot(B_vals, started_B, 'LineWidth', lw);
% set(gca, 'FontSize', fs, 'LineWidth', lw2);
% 
% % subplot(3,3,8);
% figure;
% plot(D_vals, engulf_time_D, 'LineWidth', lw);
% xlabel('D (Diffusion constant)'); ylabel('Engulfment Time (min)');
% hold on;
% plot(D_vals, started_D, 'LineWidth', lw);
% set(gca, 'FontSize', fs, 'LineWidth', lw2);
% 
% % subplot(3,3,9);
% figure;
% plot(R_cell_vals, engulf_time_rcell, 'LineWidth', lw);
% xlabel('R_{cell}'); ylabel('Engulfment Time (min)');
% hold on;
% plot(R_cell_vals, started_rcell, 'LineWidth', lw);
% set(gca, 'FontSize', fs, 'LineWidth', lw2);

% figure;
% plot(Ds_vals, engulf_time_ds, 'LineWidth', lw);
% xlabel('D_{S} (SM Diffusion constant)'); ylabel('Engulfment Time (min)');
% hold on;
% plot(Ds_vals, started_ds, 'LineWidth', lw);
% set(gca, 'FontSize', fs, 'LineWidth', lw2);
% 
% figure;
% plot(tau_vals, engulf_time_tau, 'LineWidth', lw);
% xlabel('\tau lifetime (1/s)'); ylabel('Engulfment Time (min)');
% hold on;
% plot(tau_vals, started_tau, 'LineWidth', lw);
% set(gca, 'FontSize', fs, 'LineWidth', lw2);
% 
% figure;
% plot(beta_vals, engulf_time_beta, 'LineWidth', lw);
% xlabel('\beta production rate SM'); ylabel('Engulfment Time (min)');
% hold on;
% plot(beta_vals, started_beta, 'LineWidth', lw);
% set(gca, 'FontSize', fs, 'LineWidth', lw2);