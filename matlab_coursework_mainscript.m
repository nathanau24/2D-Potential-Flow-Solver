clear; clc; close all

% User Inputs
    airfoil = input('Enter NACA 4-digit airfoil (e.g. 2412): ', 's');
    U_inf = input('Enter freestream velocity (m/s): ');
    AoA = input('Enter angle of attack (degrees): ');
    N = input('Enter number of panels: ');

% Clarify user input if N is odd
    while mod(N,2) == 1
        N = input('Enter number an even number of panels: ');
    end

% Generate Airfoil
    [x, z] = panelgen(airfoil, N);

% Generate matrices A and B 
    % Initialise A and B Matrix
    A = zeros(N+1, N+1);  
    B = zeros(N+1, 1);
    
    % Compute Panel Midpoints
    xmid = zeros(1, N); % Initialise Row Vector
    zmid = zeros(1, N);
    for i = 1:N
        xmid(i) = (x(i) + x(i+1)) / 2;
        zmid(i) = (z(i) + z(i+1)) / 2;
    end
    
    % Calculate A and B Matrix
    for i = 1:N  
        %Calculate beta_i
        beta_i = atan((z(i+1) - z(i))/( x(i+1) - x(i)));
    
        for j = 1:N+1
            % Compute influence coefficients using cdoublet function
            [u, v] = cdoublet([xmid(i), zmid(i)], [x(j), z(j)], [x(j+1), z(j+1)]);
    
            % Fill A Matrix
            A(i, j) = v * cos(beta_i) - u * sin(beta_i);
        end
        %Fill B Matrix
        B(i) = -U_inf * sin(deg2rad(AoA) - beta_i);  
    end
    
    % Apply Kutta condition
    A(N+1, 1) = 1;
    A(N+1, N+1) = 1;
    A(N+1, N) = -1;
    B(N+1) = 0;

% Calculate & Display Lift Coefficient
    % Solve for Panel Strengths µ
    mu = A \ B; % Using backslash operator instead of inv() for a more numerically stable operation

    CL = -2 * mu(end) / U_inf;      % Calculate Lift Coefficient
    fprintf('Lift Coefficient: %.4f\n', CL);         % Display Lift Coefficient

% Plotting Velocity Field Vectors and Streamlines Around the Airfoil
    % Define Grid for Streamlines
    [X, Z] = meshgrid(linspace(-0.2, 1.2,250), linspace(-0.7, 0.7, 250));
    U = U_inf * cosd(AoA) * ones(size(X));
    V = U_inf * sind(AoA) * ones(size(Z));
    
    % Exclude Points Inside the Airfoil
    inside_airfoil = inpolygon(X, Z, x, z);  % Check if points are inside airfoil
    U(inside_airfoil) = NaN; %Remove points inside airfoil
    V(inside_airfoil) = NaN;
    
    % Compute U and V
    for i = 1:N+1
        p1 = [x(i), z(i)];
        p2 = [x(i+1), z(i+1)];
    
        for m = 1:numel(X)
            if ~inside_airfoil(m)  % Only compute for points outside the airfoil
                p = [X(m), Z(m)];
                [u, v] = cdoublet(p, p1, p2);
                U(m) = U(m) + mu(i) * u;
                V(m) = V(m) + mu(i) * v;
            end
        end
    end
    
    % Plot Streamlines using streamslice 
    figure; hold on; axis equal;
    flow= streamslice(linspace(-0.2, 1.2,250), linspace(-0.7, 0.7, 250), U, V); % Plot streamlines
    set(flow, 'Color', 'b','LineWidth', 1); 
    x(N+2) = NaN; % Remove wake panel just before plotting
    z(N+2) = NaN;
    plot(x, z, 'r', 'LineWidth', 2); % Plot airfoil outline
    title(sprintf('Streamlines Around a NACA %s at \\alpha = %.1f^\\circ, U_\\infty = %.1f m/s, N = %d', airfoil, AoA, U_inf, N));
    xlabel('x-coordinate'); ylabel('z-coordinate'); 
    saveas(gcf, sprintf('Streamline_Around_NACA%s_AoA_%.1f_deg_Uinf_%.1fms_N_%d.png', airfoil, AoA, U_inf, N));  % Save plot programmatically
    hold off
    
    % Plot Velocity Vector Using quiver
    figure; hold on; axis equal;
    x_crit = linspace(-0.2, 1.2, 50);  % Reduce grid density compared to streamlines
    z_crit = linspace(-0.7, 0.7, 50);
    [xgrid, zgrid] = meshgrid(x_crit, z_crit);

    Uq = interp2(X, Z, U, xgrid, zgrid); % Interpolate velocity data to fit reduced grid density
    Vq = interp2(X, Z, V, xgrid, zgrid);

    flow = quiver(xgrid, zgrid, Uq, Vq, 'b'); % Plot velocity vectors
    set(flow, 'LineWidth', 1, 'MaxHeadSize', 0.5);
    plot(x, z, 'r', 'LineWidth', 2); % Airfoil outline
    title(sprintf('Velocity Vector Around a NACA %s at \\alpha = %.1f^\\circ, U_\\infty = %.1f m/s, N = %d', airfoil, AoA, U_inf, N));
    xlabel('x-coordinate'); ylabel('z-coordinate');
    saveas(gcf, sprintf('Velocity_Vector_Around_NACA%s_AoA_%.1f_deg_Uinf_%.1fms_N_%d.png', airfoil, AoA, U_inf, N));  % Save plot programmatically
    hold off

% Additional code for airfoil '2412'
if strcmp(airfoil, '2412') % Condition for running code
    AoA_range = 0:0.25:10; % Angles of attack from 0° to 10°
    N_values = [100, 200, 500]; % Different panel counts
    CL_results = zeros(length(N_values), length(AoA_range)); % Initialise CL results array

    % Loop over N-values and AoAs
    for k = 1:length(N_values)
        N = N_values(k);
        for j = 1:length(AoA_range)
            AoA = AoA_range(j);

            % Generate Airfoil
            [x, z] = panelgen(airfoil, N_values(k));
            
            % Initialise A and B Matrix
            A = zeros(N+1, N+1);  
            B = zeros(N+1, 1);
            
            % Compute panel midpoints
            xmid = zeros(1, N);
            zmid = zeros(1, N);
            for i = 1:N
                xmid(i) = (x(i) + x(i+1)) / 2;
                zmid(i) = (z(i) + z(i+1)) / 2;
            end
            
            for i = 1:N  
                beta_i = atan((z(i+1) - z(i))/( x(i+1) - x(i)));
                for l = 1:N+1
                    % Compute influence coefficients using cdoublet function
                    [u, v] = cdoublet([xmid(i), zmid(i)], [x(l), z(l)], [x(l+1), z(l+1)]);
            
                    % Fill coefficient matrix
                    A(i, l) = v * cos(beta_i) - u * sin(beta_i);
                end
                B(i) = -U_inf * sin(deg2rad(AoA) - beta_i);  
            end
            
            % Apply Kutta condition
            A(N+1, 1) = 1;
            A(N+1, N+1) = 1;
            A(N+1, N) = -1;
            B(N+1) = 0;
            
            % Solve for panel strengths µ
            mu = A \ B;

            % Store CL value in the matrix
            CL_results(k, j) = -2 * mu(end) / U_inf;
        end
    end

    % Read XFOIL data
    xfoil_data = readmatrix('XFOIL_2412.txt');
    AoA_xfoil = xfoil_data(70:108,1); % First column: AoA
    CL_xfoil = xfoil_data(70:108,2); % Second column: CL

    % Plot CL vs. AoA for different N-values and XFOIL data
    figure; hold on;
        % Plot CL_results with unique markers and dashed lines
        plot(AoA_range, CL_results(1,:), 'b:o', 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'b');
        plot(AoA_range, CL_results(2,:), 'r-.s', 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'r');
        plot(AoA_range, CL_results(3,:), 'g--d', 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'g');
        
        % Plot XFOIL data with dotted lines
        plot(AoA_xfoil, CL_xfoil, 'k-', 'LineWidth', 1.5); % XFOIL data in dotted black
        
        legend('N = 100', 'N = 200', 'N = 500', 'XFOIL Data', 'Location', 'Best');
        title('CL vs. AoA for NACA 2412');
        xlabel('\alpha (degrees)'); ylabel('C_L');
        
        % Save the figure programmatically
        saveas(gcf, 'CL_vs_AoA_NACA2412.png'); 
        hold off;

    % Generate and Save Flow Visualization for N = 500, AoA = 10
    N = 500;
    AoA = 10;

    % Define Grid for Velocity Field
    [X, Z] = meshgrid(linspace(-0.2, 1.2,100), linspace(-0.7, 0.7, 100));
    U = U_inf * cosd(AoA) * ones(size(X));
    V = U_inf * sind(AoA) * ones(size(Z));
    
    % Exclude Points Inside the Airfoil
    inside_airfoil = inpolygon(X, Z, x, z);  % Check if points are inside airfoil using inpolygon
    U(inside_airfoil) = NaN;
    V(inside_airfoil) = NaN;
    
    for i = 1:N+1
        p1 = [x(i), z(i)];
        p2 = [x(i+1), z(i+1)];
    
        for m = 1:numel(X)
            if ~inside_airfoil(m)  % Only compute for points outside the airfoil
                p = [X(m), Z(m)];
                [u, v] = cdoublet(p, p1, p2);
                U(m) = U(m) + mu(i) * u;
                V(m) = V(m) + mu(i) * v;
            end
        end
    end
    
    % Plot Streamlines using streamslice
    figure; hold on; axis equal;
    flow = streamslice(linspace(-0.2, 1.2,100), linspace(-0.7, 0.7, 100), U, V); % Plot streamlines
    set(flow, 'Color', 'b','LineWidth', 1); 
    x(N+2) = NaN; % Remove wake panel just before plotting
    z(N+2) = NaN;
    plot(x, z, 'r', 'LineWidth', 2); % Airfoil outline
    title(sprintf('Streamlines Around a NACA %s at \\alpha = %.1f^\\circ, U_\\infty = %.1f m/s, N = %d', airfoil, AoA, U_inf, N));
    xlabel('x-coordinate'); ylabel('z-coordinate');
    saveas(gcf, sprintf('Streamline_Around_NACA%s_AoA_%.1f_deg_Uinf_%.1fms_N_%d.png', airfoil, AoA, U_inf, N));  % Save plot programmatically
    hold off

    % Plot Velocity Vector Using Quiver
    figure; hold on; axis equal;
    x_crit = linspace(-0.2, 1.2, 50);  % Reduce grid density
    z_crit = linspace(-0.7, 0.7, 50);
    [xgrid, zgrid] = meshgrid(x_crit, z_crit);
    
    Uq = interp2(X, Z, U, xgrid, zgrid); % Interpolate velocity data
    Vq = interp2(X, Z, V, xgrid, zgrid);
    
    flow = quiver(xgrid, zgrid, Uq, Vq, 'b'); 
    set(flow, 'LineWidth', 1, 'MaxHeadSize', 0.5); 
    plot(x, z, 'r', 'LineWidth', 2); % Airfoil outline
    title(sprintf('Velocity Vector Around a NACA %s at \\alpha = %.1f^\\circ, U_\\infty = %.1f m/s, N = %d', airfoil, AoA, U_inf, N));
    xlabel('x-coordinate'); ylabel('z-coordinate');
    saveas(gcf, sprintf('Velocity_Vector_Around_NACA%s_AoA_%.1f_deg_Uinf_%.1fms_N_%d.png', airfoil, AoA, U_inf, N));  % Save plot programmatically
    hold off
end