clear; clc;

% Parameters
DT = 0.004;
DR = 0.1;
T_MAX = 200*60;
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
r = linspace(DR,R,num_latt_pts);
R_cell = 10;
t = 0:DT:num_steps*DT;

% Store results
all_a = {};
all_labels = {};
all_colors = lines(6);
tension_values = [0, 1e-19, 1e-18, 1e-17, 1e-16];
    % , 2e-16, 5e-16];  % Including 0 for no tension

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
        p_plus(i) = fzero(@(p_plus) p_plus/pL - log(p_plus/pL) - E + ...
            (2*B)/(pL*R^2) + sigma * a(i-1)^2 / (pL*R_cell^2*kBT) ...
            + 2*tau0/(pL*kBT) - 1, [1e-10 pL]);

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
        all_labels{s} = ['C_t = ', sprintf('%.4f', sigma*1e15), ' fN/m'];
    end
end

% Plot
clf;
fs = 45; lw = 6;
hold on;

min_len = Inf;
min_val = Inf;
full_a = all_a{1}(end);
for k = 1:length(all_a)
    a_k = all_a{k};
    t_k = t(1:numel(a_k));
    plot(t_k/60, a_k, 'LineWidth', lw+2, 'Color', all_colors(k,:));
    if max(a_k) < pi * R
        % yline(max(a_k), '--k', 'LineWidth', 2, 'HandleVisibility', 'off');
        text(T_MAX*0.4/60, max(a_k) + 0.1, ['Engulfment stalled at ', sprintf('%.1f', a_k(end)/(pi * R) * 100) ,'%'], 'FontSize', fs-4, 'Color', 'k');
        % min_val = max(a_k);
        % min_len = t_k(end);
    end
end

set(gca, 'FontSize', 55, 'LineWidth', 6);
xlabel('Time (min)');
ylabel('Cup size (\mum)');
% title('Cup Growth under Various Membrane Tensions');
legend(all_labels, 'Location', 'southeast', 'FontSize', 35);
box on;
xlim([0 T_MAX/60])