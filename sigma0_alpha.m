clear; clc;

% Define sigma1 and sigma0 values
sigma1_values = linspace(0, 0.5, 20);  % C_{c1}
sigma0_set = [1e-15, 5e-15, 1e-14];  % Different σ₀ values

% Preallocate for storing α values
alpha_all = zeros(length(sigma0_set), length(sigma1_values));

% Loop over sigma0 values
for s_idx = 1:length(sigma0_set)
    sigma0 = sigma0_set(s_idx);

    for idx = 1:length(sigma1_values)
        sigma1 = sigma1_values(idx);
        disp(sigma1)
        disp(sigma0)
        %Define parameters
        DT = 0.00004;                  %time step [s]
        DR = 0.01;                   %lattice step [um]
        T_MAX = 50;                %simulation time [s]
        D = 1;                   %diffusion constant [um^2/s]
        pL = 500;                   %bound receptor density [/um]
        p0 = 50;                    %initial receptor density [/um]
        E = 20;                     %ligand-receptor binding energy [-]
        B = 20;                     %bending modulus [-]
        R = 1.0;                    %target radius [um]
        kBT = 4e-21;
        tau0 = 1e-17;

        % % Parameters
        % DT = 2.5e-5;
        % DR = 0.01;
        % T_MAX = 10;
        % D = 0.27;
        % pL = 500;
        % p0 = 50;
        % E = 20;
        % R = 1.0;
        % L = 5;
        % B = 20;
        % Ds = 1;
        % tau0 = 1e-17;
        % kBT = 4e-21;
        %signalling molecules parameters
        Ds=1;                        %Molecule diffusion rate [um^2/s]
        tau=0.4;                     %half life [s]
        beta=0.3;                    %Degredation rate [1/s]
        R_cell = 50 / pi;
        L = 25;                      %membrane length [um]

        num_steps = round(T_MAX / DT);
        num_latt_pts = round(L / DR);
        p = zeros(2, num_latt_pts);
        a = zeros(num_steps, 1);
        p_plus = zeros(num_steps, 1);
        sigma = zeros(num_steps, 1);
        S = zeros(2, num_latt_pts);
        t = 0:DT:T_MAX;
        S_plus = zeros(num_steps, 1);
        p(1, :) = p0;
        a(1) = 0;
        sigma(1) = sigma0;

        for i = 2:num_steps
            p_plus(i) = fzero(@(p_plus) p_plus/pL - log(p_plus/pL) - E + (2*B)/(pL*R^2) + sigma(i-1) * a(i-1) / (pL*R_cell^2*kBT) + 2*tau0/(pL*kBT) - 1, [1e-10 pL]);
        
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
        
            S(2,1) = S(1,1) + (Ds*DT)/(DR^2)*(S(1,2)-S(1,1)) + (Ds*DT)*S(1,2)/(DR*DR*j);
            S(2,end) = S(1,end) + (Ds*DT)/(DR^2)*(S(1,end-1)-S(1,end)) - (Ds*DT)*S(1,end-1)/(DR*DR*j);
         
            % for j = 1:num_latt_pts
            %     S(2,j) = S(1,j) - S(1,j)*DT/tau;
            % end
            % for j = 1:a_latt_pts
            %     S(2,j) = S(2,j) + beta*pL*DT;
            % end
            % for j = 2:num_latt_pts-1
            %     S(2,j) = S(2,j) + (Ds*DT)*((S(1,j+1)-S(1,j))/(DR*DR*j) + ...
            %         (S(1,j-1)-2*S(1,j)+S(1,j+1))/(DR^2));
            % end
            % S(2,1) = S(2,1) + (Ds*DT)/(DR^2)*(S(1,2)-S(1,1)) + (Ds*DT)*S(1,2)/(DR*DR*j);
            % S(2,end) = S(2,end) + (Ds*DT)/(DR^2)*(S(1,end-1)-S(Z,end)) - (Ds*DT)*S(1,end-1)/(DR*DR*j);
            S_plus(i) = S(2,a_latt_pts);

            p_dash_plus = (p(2,a_latt_pts+1)-p(2,a_latt_pts))/DR;
            a_dot = D*p_dash_plus / (pL - p_plus(i));
            a(i) = a(i-1) + a_dot * DT;
            sigma(i) = sigma0/(1 + S_plus(i) * sigma1);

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

        alpha_all(s_idx, idx) = params_fit(2);  % Save fitted exponent
    end
end

% Plotting
clf;
fs = 30; lw = 3;
colors = lines(length(sigma0_set));
hold on;
for s_idx = 1:length(sigma0_set)
    plot(sigma1_values, alpha_all(s_idx, :), 'LineWidth', lw, 'Color', colors(s_idx,:));
end
xlabel('C_{c1}');
ylabel('\alpha (power-law exponent)');
legend(arrayfun(@(s0) sprintf('\\sigma_0 = %.0e', s0), sigma0_set, 'UniformOutput', false), ...
       'Location', 'best');
set(gca, 'FontSize', fs, 'LineWidth', lw);
hold off;