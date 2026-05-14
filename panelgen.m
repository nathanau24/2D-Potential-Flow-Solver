function [x, z] = panelgen(airfoil, N)
    % Extract NACA 4-series parameters
    m = str2double(airfoil(1)) / 100; % Maximum camber (originally in percent of chord)
    p = str2double(airfoil(2)) / 10;  % Position of maximum camber (originally in tenths of chord)
    t = str2double(airfoil(3:4)) / 100; % Maximum thickness (originally in percent of chord)

    % Compute x-coordinates using cosine distribution
    i = 1:N+1;
    x = 1 - 0.5 * (1 - cos(2*pi*(i-1)/N));

    % Initialize arrays
    yc = zeros(1, N+1);
    dycdx = zeros(1, N+1);
    
    % Compute yc and dycdx in a single loop
    for i = 1:N+1
        if p > 0
            if x(i) <= p
                yc(i) = (m / p^2) * (2 * p * x(i) - x(i)^2);
                dycdx(i) = (2 * m / p^2) * (p - x(i));
            else
                yc(i) = (m / (1 - p)^2) * ((1 - 2 * p) + 2 * p * x(i) - x(i)^2);
                dycdx(i) = (2 * m / (1 - p)^2) * (p - x(i));
            end
        end
    end

    % Thickness distribution Calculation 
    yt = 5 * t * (0.2969 * sqrt(x) - 0.126 * x - 0.3516 * x.^2 + 0.2843 * x.^3 - 0.1015 * x.^4);

    % Calculate theta
    theta = atan(dycdx);

    % Calculate upper and lower surface coordinates
    x_U = x - yt .* sin(theta);
    z_U = yc + yt .* cos(theta);
    x_L = x + yt .* sin(theta);
    z_L = yc - yt .* cos(theta);

    % Combine upper and lower surface coordinates and flip lower surface to order airfoil correctly and add wake panel at the end
    x = [x_U(1:N/2), fliplr(x_L(1:N/2+1)), 1000];  % (1000, 0) is the wake panel
    z = [z_U(1:N/2), fliplr(z_L(1:N/2+1)), 0];

end
