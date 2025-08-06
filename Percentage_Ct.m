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

num_steps = round(T_MAX/DT);
num_latt_pts = round(L/DR);
R_cell = 10;
t = 0:DT:num_steps*DT;
% Store results
all_a = {};
all_labels = {};
all_colors = lines(6);
tension_values = [0, 2.16e-19];
tension_values = [tension_values, linspace(2.17e-19,1e-17,20)];

% Loop over tensions
for s = 1:length(tension_values)
    sigma = tension_values(s);
    disp(['Running for tension: ', num2str(sigma)]);

    % Reinitialize everything
    p = zeros(2,num_latt_pts);
    a = zeros(num_steps,1);
    p_plus = zeros(num_steps,1);

    % Initial receptor distribution
    p(1,:) = p0;
    a(1) = 0;

    % Time loop
    for i = 2:num_steps
        p_plus(i) = fzero(@(p_plus) p_plus/pL - log(p_plus/pL) - E + (2*B)/(pL*R^2) + sigma * a(i-1)^2 / (pL*R_cell^2*kBT) + 2*tau0/(pL*kBT) - 1, [1e-10 pL]);

        a_latt_pts = round(a(i-1)/DR + 1);
        p(2,1:a_latt_pts-1) = pL;
        p(2,a_latt_pts) = p_plus(i);

        for j = a_latt_pts+1:num_latt_pts-1
            p(2,j) = p(1,j) + (D*DT)*((p(1,j+1)-p(1,j))/(DR*DR*j) + ...
                (p(1,j-1)-2*p(1,j)+p(1,j+1))/(DR^2));
        end
        p(2,end) = p(1,end) + (D*DT)/(DR^2)*(p(1,end-1)-p(1,end));

        p_dash_plus = (p(2,a_latt_pts+1)-p(2,a_latt_pts))/DR;
        a_dot = D*p_dash_plus/ (pL - p_plus(i));
        a(i) = a(i-1) + a_dot * DT;

        if a(i) > pi * R
            break;
        end

        p(1,:) = p(2,:);
    end

    % Save result
    all_a{s} = a(1:i);
    if sigma == 0
        all_labels{s} = 'No tension';
    else
        all_labels{s} = ['C_t = ', num2str(sigma), '\mu N/\mu m'];
    end
end

% Initialize
percent_engulf = zeros(1, length(all_a));

% Compute % engulfment for each sigma
for k = 1:length(all_a)
    a_k = all_a{k};
    percent_engulf(k) = 100 * a_k(end) / pi / R;
end
% Plot % Engulfment vs. Tension (sigma)
% figure;
clf;
plot(tension_values*1e15, percent_engulf, '-', 'LineWidth', 8);
xlabel('C_t (fN/m)', 'FontSize', 30);
ylabel('Final percentage engulfed (%)', 'FontSize', 30);
% title('% Engulfment vs. Membrane Tension', 'FontSize', 20);
set(gca, 'FontSize', 55, 'LineWidth', 6);

% Add dotted vertical line at threshold sigma
thresholdsigma = 1e20*kBT;
% Add xline without label
xline(thresholdsigma, '--black', 'LineWidth', 2);

% Add vertical text label shifted to the right of the line
x_offset = 0.1 * thresholdsigma;  % adjust this value to shift right
y_pos = max(percent_engulf) * 0.95;  % choose vertical position

% text(thresholdsigma + x_offset, y_pos, ...
%     sprintf('C_t_{max} = 4.9\times10^{-16} \muN/\mum'), ...
%     'FontSize', 30, 'Rotation', 90, ... % keep label vertical
%     'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
ylim([0 105])
xlim([0 0.5])